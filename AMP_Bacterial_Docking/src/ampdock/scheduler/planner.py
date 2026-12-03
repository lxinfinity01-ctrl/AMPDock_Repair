"""Review-first Cartesian task planner. Dry runs never execute external programs."""
import json
from pathlib import Path
from ..docking.engines.base import get_engine
from ..sequence_qc.service import candidates
from ..structures.cif import inspect_cif
from ..utils.core import audit, database, digest, now, records, settings, snapshot, uid, write_new
from ..utils.environment import inspect
from .state import StateStore

PLAN_FIELDS=["task_id","candidate_id","target_id","engine_id","config_hash","replicate_id","input_hash","workflow","plan_status","reason_codes","explanation","site_mode","candidate_sequence_length","candidate_route","approved_structure","approved_sha256"]

def plan(root,config=None,source_tasks=None):
    config=config or settings(root); seqs=candidates(root,config)
    with database(root) as con:
        targets=records(con,"targets"); approved={r["target_id"]:r for r in records(con,"approvals")}
    output=[]; needs=[]
    if not seqs: needs.append({"scope":"project","reason_codes":"NO_CANDIDATES","explanation":"Import candidate sequences before planning"})
    if not targets: needs.append({"scope":"project","reason_codes":"NO_TARGETS","explanation":"Supply the actual target names; no targets have been invented"})
    for candidate in seqs:
        for target in targets:
            reasons=[]; role="UNDETERMINED"; approval=approved.get(target["target_id"]); klass=target.get("target_class","")
            if candidate["qc_status"]=="INVALID": reasons.append("INVALID_SEQUENCE")
            if candidate["unusual_chars"] or candidate["route_status"]=="MODIFIED": reasons.append("MODIFIED_OR_AMBIGUOUS_SEQUENCE")
            if not candidate["identity_verified"]: reasons.append("IDENTITY_UNVERIFIED")
            if candidate["source_type"]=="extracted" and not candidate["identity_verified"]: reasons.append("EXTRACTION_UNREVIEWED")
            if candidate["route_status"] in {"UNREVIEWED","NEEDS_REVIEW"}: reasons.append("MOLECULE_TYPE_NEEDS_REVIEW")
            if candidate["sequence_length"]>=config["protein_hint_min_length"]:
                role="PROTEIN_PROTEIN"; reasons.append("LONG_SEQUENCE_REQUIRES_CANDIDATE_STRUCTURE")
                if candidate["route_status"]!="PROTEIN_LIKE": reasons.append("LONG_SEQUENCE_NOT_A_SHORT_PEPTIDE_INPUT")
            elif candidate["route_status"]=="PEPTIDE_CANDIDATE": role="PEPTIDE_PROTEIN"
            elif candidate["route_status"]=="PROTEIN_LIKE": role="PROTEIN_PROTEIN"; reasons.append("CANDIDATE_STRUCTURE_REQUIRED")
            if klass=="LIPID": role="NEEDS_SPECIAL_WORKFLOW"; reasons.append("LIPID_OUTSIDE_STANDARD_PIPELINE")
            elif klass=="RNA_PROTEIN_COMPLEX": role="RNA_COMPATIBLE_COMPLEX"; reasons.append("RNA_COMPONENTS_MUST_BE_RETAINED")
            elif klass=="PROTEIN_COMPLEX": reasons.append("BIOLOGICAL_ASSEMBLY_REVIEW_REQUIRED")
            elif klass not in {"PROTEIN","PROTEIN_COMPLEX"}: reasons.append("TARGET_CLASS_UNCONFIRMED")
            if target.get("validation_status")=="INVALID": reasons.append("INVALID_TARGET_MANIFEST")
            if not target.get("organism"): reasons.append("TARGET_ORGANISM_UNKNOWN")
            if not target.get("target_sequence") and not target.get("accession"): reasons.append("TARGET_REFERENCE_IDENTITY_MISSING")
            if not approval: reasons.append("STRUCTURE_NOT_APPROVED")
            else:
                try:
                    content=Path(approval["path"]).read_bytes()
                    if digest(content)!=approval["sha256"]: raise ValueError("approved structure checksum changed")
                    inspected=inspect_cif(content.decode("utf-8"))
                    if not set(approval["chain_ids"].split(","))<={r["chain_id"] for r in inspected["chains"]}: raise ValueError("approved chains missing")
                except (OSError,ValueError) as error: reasons.append("APPROVED_STRUCTURE_INTEGRITY_FAILED")
            site_mode="GLOBAL_SITE_UNKNOWN" if target.get("site_evidence_level","UNKNOWN") in {"UNKNOWN","FUNCTIONAL_POCKET_ONLY"} else "SITE_EVIDENCE_REQUIRES_VALIDATION"
            if site_mode=="GLOBAL_SITE_UNKNOWN": reasons.append("NO_VALIDATED_BINDING_SITE")
            engine_id="unconfigured"; engine=get_engine(engine_id)
            availability=engine.check_installation()
            if availability["status"]!="AVAILABLE": reasons.append("ENGINE_UNAVAILABLE")
            reasons=sorted(set(reasons)); input_hash=digest({"candidate":candidate,"target":{k:v for k,v in target.items() if k!="imported_at"},"approval":approval})
            config_hash=digest({"settings":config,"input_hash":input_hash,"adapter_version":"unintegrated-P0-P3"})
            for replicate in range(1,config["replicates"]+1):
                task_id="TASK_"+digest([candidate["candidate_id"],target["target_id"],engine_id,config_hash,replicate])[:24]
                status="REVIEW" if any(r!="ENGINE_UNAVAILABLE" for r in reasons) else "WAITING"
                row={"task_id":task_id,"candidate_id":candidate["candidate_id"],"target_id":target["target_id"],"engine_id":engine_id,"config_hash":config_hash,"replicate_id":replicate,"input_hash":input_hash,"workflow":role,"plan_status":status,"reason_codes":";".join(reasons),"explanation":"Paused: "+"; ".join(reasons)+". Length is a routing hint; no trimming or docking performed.","site_mode":site_mode,"candidate_sequence_length":candidate["sequence_length"],"candidate_route":candidate["route_status"],"approved_structure":approval["path"] if approval else "","approved_sha256":approval["sha256"] if approval else ""}
                output.append(row)
    if source_tasks is not None:
        allowed={r["task_id"] for r in source_tasks}; output=[r for r in output if r["task_id"] in allowed]
        missing=allowed-{r["task_id"] for r in output}
        for tid in sorted(missing): needs.append({"scope":"task","task_id":tid,"reason_codes":"STALE_TASK_REQUIRES_REPLAN","explanation":"Inputs/settings changed; create a fresh plan and review it before any retry"})
    for row in output: needs.append({"scope":"task",**row})
    run_id=uid("dryrun"); store=StateStore(root); destination=store.create_attempts(run_id,output)
    for attempt in store.status(run_id):
        task=next(r for r in output if r["task_id"]==attempt["task_id"])
        store.transition(attempt["attempt_id"],"REVIEW","Dry run: "+task["reason_codes"])
    view=snapshot(root,"reports",{"run_plan.csv":(output,PLAN_FIELDS),"needs_review.csv":(needs,["scope"]+PLAN_FIELDS),"task_status.csv":(store.status(run_id),["attempt_id","task_id","run_id","status","started_at","ended_at","exit_code","error","elapsed_seconds","resources"])},{"run_id":run_id,"dry_run":True,"settings_sha256":digest(config)})
    write_new(destination/"run_plan.csv",(view/"run_plan.csv").read_text(encoding="utf-8"))
    write_new(destination/"resource_snapshot.json",json.dumps(inspect(root),ensure_ascii=False,indent=2))
    audit(root,"dry_run",{"run_id":run_id,"tasks":len(output),"engine_executions":0,"snapshot":str(view)})
    return {"run_id":run_id,"tasks":len(output),"review_items":len(needs),"engine_executions":0,"snapshot":str(view)}
