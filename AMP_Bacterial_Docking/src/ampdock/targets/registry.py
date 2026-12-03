"""Name-first target registry; receptor selection is a separate audited operation."""
from pathlib import Path
from ..ingest.parsers import decode, clean
from ..utils.core import TARGET_FIELDS, audit, atomic_view, csv_text, database, digest, now, read_csv, records, save, snapshot, uid, write_new
CLASSES={"PROTEIN","PROTEIN_COMPLEX","RNA_PROTEIN_COMPLEX","LIPID","OTHER"}
EVIDENCE={"EXPERIMENTAL_COMPLEX","DIRECT_EVIDENCE","HOMOLOG_EVIDENCE","FUNCTIONAL_POCKET_ONLY","UNKNOWN"}
MISSING=["organism","strain","gene_name","accession","target_sequence","target_class","subcellular_location","known_site_evidence","notes"]

def validate(root, manifest):
    source=Path(manifest).resolve(); raw=source.read_bytes(); text,encoding=decode(raw)
    import csv,io
    reader=csv.DictReader(io.StringIO(text,newline=""))
    if "target_name" not in (reader.fieldnames or []): raise ValueError("target_name column required")
    rows=[]; issues=[]; seen=set(); stamp=now()
    for n,original in enumerate(reader,2):
        if not any((v or "").strip() for v in original.values() if isinstance(v,str)): continue
        row={key:(original.get(key) or "").strip() for key in TARGET_FIELDS}
        row["target_sequence"]=clean(row["target_sequence"])
        row["target_class"]=row["target_class"].upper()
        row["site_evidence_level"]=(row["site_evidence_level"] or "UNKNOWN").upper()
        key=[row[k].casefold() for k in ["target_name","organism","strain","gene_name","accession"]]
        tid=row["target_id"] or "T_"+digest(key)[:24]; row["target_id"]=tid
        if tid in seen: raise ValueError("Duplicate target_id in manifest: "+tid)
        seen.add(tid); errors=[]
        if not row["target_name"]: errors.append("MISSING_TARGET_NAME")
        if row["target_class"] and row["target_class"] not in CLASSES: errors.append("INVALID_TARGET_CLASS")
        if row["site_evidence_level"] not in EVIDENCE: errors.append("INVALID_SITE_EVIDENCE_LEVEL")
        if set(row["target_sequence"])-set("ACDEFGHIKLMNPQRSTVWYBXZJUO"): errors.append("INVALID_TARGET_SEQUENCE")
        if row["selected_structure_id"] or row["chain_ids"]:
            errors.append("SELECTION_REQUIRES_AUDITED_APPROVAL_COMMAND")
        row["selected_structure_id"]=""; row["chain_ids"]=""
        row.update(source_file=str(source),source_location=f"row:{n}",source_sha256=digest(raw),imported_at=stamp,
          validation_status="INVALID" if errors else "NEEDS_REVIEW",validation_errors=";".join(errors))
        rows.append(row)
        for field in MISSING:
            if not row[field]: issues.append({"target_id":tid,"field":field,"severity":"REVIEW","message":"Missing information; identity/receptor is not confirmed"})
        for err in errors: issues.append({"target_id":tid,"field":"validation","severity":"ERROR","message":err})
    archive=Path(root)/"data/raw/archive"/(digest(raw)+".targets.csv")
    if not archive.exists(): write_new(archive,raw); archive.chmod(0o444)
    with database(root) as con:
        for row in rows:
            existing=con.execute("SELECT data FROM targets WHERE target_id=?",(row["target_id"],)).fetchone()
            if existing:
                import json
                previous=json.loads(existing[0])
                if any(previous.get(k)!=row.get(k) for k in TARGET_FIELDS if k not in {"selected_structure_id","chain_ids"}):
                    con.execute("DELETE FROM approvals WHERE target_id=?",(row["target_id"],))
                    audit(root,"invalidate_target_approval",{"target_id":row["target_id"],"reason":"target manifest changed"},con)
            save(con,"targets",row["target_id"],row,True)
        all_rows=records(con,"targets")
        destination=snapshot(root,"structure_qc",{"target_manifest.csv":(all_rows,TARGET_FIELDS+["source_file","source_location","source_sha256","validation_status","validation_errors"]),"missing_fields_report.csv":(issues,["target_id","field","severity","message"])})
        audit(root,"targets_validate",{"source":str(source),"sha256":digest(raw),"rows":len(rows),"issues":len(issues),"snapshot":str(destination)},con)
    atomic_view(Path(root)/"data/targets/target_manifest.csv",(destination/"target_manifest.csv").read_text(encoding="utf-8"))
    return {"targets":len(rows),"issues":len(issues),"snapshot":str(destination)}
