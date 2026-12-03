"""Non-destructive QC, duplicate relationships, and audited human annotations."""
import json
from pathlib import Path
from ..ingest.parsers import clean
from ..utils.core import audit, atomic_view, database, digest, now, records, save, settings, snapshot, uid, write_new
QC_FIELDS=["candidate_id","original_id","sequence_raw","sequence_normalized","source_file","source_location","source_type","extraction_confidence","source_reference","claimed_type","identity_annotation","source_sha256","archive_path","imported_at","parse_status","sequence_length","unusual_chars","route_status","length_hint","qc_status","qc_notes","identity_verified","id_conflict"]
STANDARD=set("ACDEFGHIKLMNPQRSTVWY")
ROUTES={"UNREVIEWED","PEPTIDE_CANDIDATE","PROTEIN_LIKE","MODIFIED","NEEDS_REVIEW"}

def distance(a,b):
    if len(a)<len(b): a,b=b,a
    row=list(range(len(b)+1))
    for i,aa in enumerate(a,1):
        next_row=[i]
        for j,bb in enumerate(b,1): next_row.append(min(next_row[-1]+1,row[j]+1,row[j-1]+(aa!=bb)))
        row=next_row
    return row[-1]

def evaluate(candidate, config, annotation=None):
    annotation=annotation or {}; row={**candidate,**annotation}
    seq=clean(row["sequence_raw"]); unusual="".join(sorted(set(seq)-STANDARD)); notes=[]
    hint="SHORT_LENGTH_HINT" if len(seq)<=config["peptide_hint_max_length"] else "PROTEIN_LENGTH_HINT" if len(seq)>=config["protein_hint_min_length"] else "INTERMEDIATE_LENGTH"
    route="UNREVIEWED"
    if not seq: notes.append("EMPTY_SEQUENCE")
    if unusual: notes.append("NONSTANDARD_OR_MODIFIED_RESIDUES")
    if row["source_type"]=="extracted": notes.append("EXTRACTION_NEEDS_REVIEW")
    if row.get("claimed_type","").lower()=="antimicrobial protein": route="PROTEIN_LIKE"
    elif row.get("claimed_type","").lower()=="amp" and hint=="SHORT_LENGTH_HINT": route="PEPTIDE_CANDIDATE"
    if unusual: route="MODIFIED"
    if not seq or (hint!="SHORT_LENGTH_HINT" and route=="UNREVIEWED") or row["source_type"]=="extracted": route="NEEDS_REVIEW"
    if annotation.get("route_override"):
        route=annotation["route_override"]; notes.append("AUDITED_MANUAL_ROUTE_OVERRIDE")
    row.update(sequence_normalized=seq,sequence_length=len(seq),unusual_chars=unusual,route_status=route,length_hint=hint,qc_status="INVALID" if not seq else "REVIEW" if unusual else "VALID",qc_notes=";".join(notes),identity_verified=bool(annotation.get("identity_verified",False)))
    return row

def candidates(root, config=None):
    config=config or settings(root)
    with database(root) as con:
        annotations={r["candidate_id"]:r for r in records(con,"annotations")}
        return [evaluate(r,config,annotations.get(r["candidate_id"])) for r in records(con,"candidates")]

def qc(root, config=None):
    config=config or settings(root); rows=candidates(root,config); duplicates=[]; canonical={}; ids={}
    for row in rows:
        seq=row["sequence_normalized"]; cid=row["candidate_id"]
        if row["original_id"]: ids.setdefault(row["original_id"],[]).append(cid)
        if seq:
            representative=canonical.setdefault(seq,cid)
            duplicates.append({"candidate_id":cid,"representative_id":representative,"relationship":"EXACT_DUPLICATE" if representative!=cid else "CANONICAL","identity":1,"method":"normalized_sequence_equality"})
    unique=list(canonical)
    for i,a in enumerate(unique):
        for b in unique[i+1:]:
            if min(len(a),len(b))/max(len(a),len(b))<config["near_duplicate_min_length_ratio"]: continue
            similarity=1-distance(a,b)/max(len(a),len(b))
            if similarity>=config["near_duplicate_identity"]:
                duplicates.append({"candidate_id":canonical[b],"representative_id":canonical[a],"relationship":"NEAR_DUPLICATE_REVIEW","identity":round(similarity,6),"method":"1-normalized_Levenshtein_distance"})
    conflicts={cid for group in ids.values() if len(group)>1 for cid in group}
    for row in rows:
        row["id_conflict"]=row["candidate_id"] in conflicts
        if row["id_conflict"]: row["qc_notes"]+=";ORIGINAL_ID_CONFLICT"
    fasta="".join(">"+cid+"\n"+seq+"\n" for seq,cid in canonical.items())
    fields=list(dict.fromkeys(QC_FIELDS+[k for row in rows for k in row]))
    destination=snapshot(root,"sequence_qc",{"candidate_registry.csv":(rows,fields),"sequence_qc.csv":(rows,fields),"duplicate_map.csv":(duplicates,["candidate_id","representative_id","relationship","identity","method"])}, {"config":config,"config_sha256":digest(config)})
    write_new(destination/"sequences_normalized.fasta",fasta)
    atomic_view(Path(root)/"data/processed/sequences/sequences_normalized.fasta",fasta)
    for name in ["sequence_qc.csv","duplicate_map.csv"]: atomic_view(Path(root)/"data/processed/sequences"/name,(destination/name).read_text(encoding="utf-8"))
    audit(root,"sequence_qc",{"snapshot":str(destination),"candidates":len(rows)})
    return {"candidates":len(rows),"unique_sequences":len(canonical),"duplicate_relationships":len(duplicates)-len(canonical),"snapshot":str(destination)}

def annotate(root,candidate_id,annotation,reviewer,reason,verified=False,route=None):
    if not reviewer.strip() or not reason.strip(): raise ValueError("Reviewer and reason required")
    if route and route not in ROUTES: raise ValueError("Unknown route override")
    with database(root) as con:
        original=con.execute("SELECT data FROM candidates WHERE candidate_id=?",(candidate_id,)).fetchone()
        if not original: raise ValueError("Unknown candidate ID")
        data={"candidate_id":candidate_id,"identity_annotation":annotation,"identity_verified":verified,"route_override":route or "","reviewer":reviewer,"review_reason":reason,"reviewed_at":now()}
        save(con,"annotations",candidate_id,data,True); audit(root,"annotate_candidate",data,con)
    return data
