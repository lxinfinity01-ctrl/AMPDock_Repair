"""Structure screening and explicit human approval; no implicit receptor selection."""
import json
from pathlib import Path
from .cif import align, inspect_cif
from ..utils.core import audit, database, digest, now, read_csv, records, save, snapshot, write_new

def qc_structures(root,source):
    source=Path(source)
    files=sorted(source.glob("*.cif")) if source.is_dir() else [source]
    with database(root) as con: targets={r["target_id"]:r for r in records(con,"targets")}
    candidate_file=Path(root)/"results/structure_candidates.csv"
    candidate_rows=read_csv(candidate_file) if candidate_file.exists() else []
    output=[]; reports=[]
    for file in files:
        try:
            raw=file.read_bytes(); report=inspect_cif(raw.decode("utf-8")); reports.append({"path":str(file.resolve()),"sha256":digest(raw),**report})
            matches=[r for r in candidate_rows if r["pdb_id"].upper()==report["pdb_id"].upper()]
            for chain in report["chains"] or [{"chain_id":"","sequence":"","polymer_type":"","missing_positions":[]}]:
                applicable=[r for r in matches if r["chain_id"]==chain["chain_id"]] or [{"target_id":"","risk_flags":"TARGET_NOT_LINKED"}]
                for candidate in applicable:
                    target=targets.get(candidate["target_id"],{}); flags=list(report["flags"])+candidate.get("risk_flags","").split(";")
                    reference=target.get("target_sequence","") or candidate.get("reference_sequence","")
                    alignment=align(reference,chain["sequence"])
                    if alignment.get("alignment_status")=="ALIGNED" and (alignment["identity"]<1 or alignment["coverage"]<1): flags.append("SEQUENCE_DIFFERENCE_REQUIRES_REVIEW")
                    if target.get("accession") and not reference: flags.append("ACCESSION_ONLY_NO_REFERENCE_SEQUENCE")
                    if not chain["polymer_type"].startswith("polypeptide"): flags.append("NON_PROTEIN_CHAIN")
                    output.append({**candidate,"target_id":candidate["target_id"],"pdb_id":report["pdb_id"],"chain_id":chain["chain_id"],"auth_chain_ids":chain.get("auth_chain_ids",""),"path":str(file.resolve()),"sha256":digest(raw),"polymer_type":chain["polymer_type"],"sequence":chain["sequence"],"sequence_length":chain.get("sequence_length",0),"observed_residues":chain.get("observed_residues",0),"coordinate_coverage":chain.get("coordinate_coverage",""),**alignment,"methods":";".join(report["methods"]),"resolution":report["resolution"],"missing_positions":json.dumps(chain["missing_positions"]),"unobserved_residues":json.dumps(report["unobserved_residues"]),"ligands":";".join(report["ligands"]),"assemblies":json.dumps(report["assemblies"]),"assembly_components":json.dumps(report["assembly_components"]),"citations":json.dumps(report["citations"],ensure_ascii=False),"retention_recommendation":"Preserve all components; review biological assembly, RNA and cofactors before preparation","risk_flags":";".join(sorted(set(f for f in flags if f))),"review_status":report["status"],"user_selection":""})
        except Exception as error:
            output.append({"path":str(file.resolve()),"review_status":"FAIL","risk_flags":"CORRUPT_OR_UNSUPPORTED_MMCIF","error":str(error)})
    if not files: output.append({"review_status":"WAITING","risk_flags":"NO_MMCIF_FILES","error":"No .cif inputs"})
    fields=list(dict.fromkeys(k for row in output for k in row))
    destination=snapshot(root,"structure_qc",{"structure_qc.csv":(output,fields),"structure_review_queue.csv":(output,fields)})
    write_new(destination/"structure_details.json",json.dumps(reports,ensure_ascii=False,indent=2))
    audit(root,"structure_qc",{"snapshot":str(destination),"files":len(files)})
    return {"files":len(files),"review_rows":len(output),"snapshot":str(destination)}

def approve(root,target_id,file,chains,reviewer,reason):
    if not reviewer.strip() or not reason.strip(): raise ValueError("Explicit reviewer and evidence/reason required")
    selected=[v.strip() for v in chains.split(",") if v.strip()]
    if not selected or len(set(selected))!=len(selected): raise ValueError("Provide unique label_asym_id chain IDs")
    raw=Path(file).read_bytes(); report=inspect_cif(raw.decode("utf-8")); labels={c["chain_id"] for c in report["chains"]}
    if not set(selected)<=labels: raise ValueError("Selected chain IDs do not exist in this structure")
    if not any(c["chain_id"] in selected and c["polymer_type"].startswith("polypeptide") for c in report["chains"]): raise ValueError("Selected components contain no protein chain")
    with database(root) as con:
        targets={r["target_id"]:r for r in records(con,"targets")}
        if target_id not in targets: raise ValueError("Unknown target ID")
        target=targets[target_id]
        if target.get("validation_status")=="INVALID": raise ValueError("Correct invalid target manifest before approval")
        if target.get("target_class")=="RNA_PROTEIN_COMPLEX":
            rna={c["chain_id"] for c in report["chains"] if "ribonucleotide" in c["polymer_type"]}
            if not rna or not rna<=set(selected): raise ValueError("RNA complex approval must retain RNA chains")
        dest=Path(root)/"data/structures/approved"/(digest([target_id,selected,digest(raw)])[:24]+".cif")
        if not dest.exists(): write_new(dest,raw)
        elif digest(dest.read_bytes())!=digest(raw): raise ValueError("Existing approved file checksum mismatch")
        data={"target_id":target_id,"pdb_id":report["pdb_id"],"chain_ids":",".join(selected),"path":str(dest.resolve()),"sha256":digest(raw),"target_sha256":digest({k:target.get(k) for k in ["target_name","organism","strain","accession","target_sequence","target_class"]}),"reviewer":reviewer,"reason":reason,"approved_at":now(),"flags":report["flags"]}
        save(con,"approvals",target_id,data,True); audit(root,"approve_structure",data,con)
    return data
