"""Append-only occurrence registry and content-addressed original archives."""
import os
from pathlib import Path
from .parsers import parse, clean
from ..utils.core import audit, database, digest, now, records, save, snapshot, uid, write_new

REGISTRY_FIELDS=["candidate_id","original_id","sequence_raw","sequence_normalized","source_file","source_location","source_type","extraction_confidence","source_reference","claimed_type","identity_annotation","source_sha256","archive_path","imported_at","parse_status"]

def ingest(root, source, recursive=False):
    source=Path(source).absolute()
    if not source.exists(): raise ValueError("Input does not exist: "+str(source))
    if source.is_dir():
        paths=sorted(source.rglob("*") if recursive else source.glob("*"))
        paths=[p for p in paths if p.is_file() or p.is_symlink()]
    else: paths=[source]
    new=0; batch=uid("import")
    with database(root) as con:
        for file in paths:
            stamp=now(); import_id=uid("file"); errors=[]; found=[]; sha=""; archive_path=""; encoding=""; status="FAIL"
            try:
                if file.is_symlink(): raise ValueError("Symbolic links are not traversed or imported")
                if any(parent.is_symlink() for parent in file.parents): raise ValueError("Input path passes through a symbolic link")
                raw=file.read_bytes(); sha=digest(raw)
                archive=Path(root)/"data/raw/archive"/sha[:2]/(sha+file.suffix.lower())
                archive_path=str(archive.relative_to(root))
                if archive.exists():
                    if digest(archive.read_bytes())!=sha: raise ValueError("Archive checksum mismatch; existing archive preserved")
                else:
                    write_new(archive,raw)
                    archive.chmod(0o444)
                found,errors,encoding=parse(raw,file.suffix)
                if not found: errors.append({"source_location":"file","message":"No sequence records recognized","severity":"ERROR"})
                status="PARTIAL" if found and any(e["severity"]=="ERROR" for e in errors) else "PARSED" if found else "FAIL"
                for row in found:
                    row.update(source_file=str(file),source_sha256=sha,archive_path=archive_path,imported_at=stamp,parse_status="PARSED",sequence_normalized=clean(row["sequence_raw"]))
                    row["candidate_id"]="C_"+digest([str(file),sha,row["source_location"],row["original_id"],row["sequence_raw"]])[:24]
                    exists=con.execute("SELECT 1 FROM candidates WHERE candidate_id=?",(row["candidate_id"],)).fetchone()
                    save(con,"candidates",row["candidate_id"],row)
                    new+=not bool(exists)
            except Exception as exc:
                errors.append({"source_location":"file","message":type(exc).__name__+": "+str(exc),"severity":"ERROR"})
            manifest={"import_id":import_id,"batch_id":batch,"source_file":str(file),"source_sha256":sha,"archive_path":archive_path,"imported_at":stamp,"parse_status":status,"encoding":encoding,"record_count":len(found)}
            save(con,"imports",import_id,manifest)
            for issue in errors:
                issue.update(error_id=uid("error"),import_id=import_id,source_file=str(file),source_sha256=sha)
                save(con,"errors",issue["error_id"],issue)
            audit(root,"import_file",manifest,con)
        from ..sequence_qc.service import evaluate
        from ..utils.core import settings
        annotations={r["candidate_id"]:r for r in records(con,"annotations")}
        config=settings(root)
        enriched=[evaluate(r,config,annotations.get(r["candidate_id"])) for r in records(con,"candidates")]
        destination=snapshot(root,"sequence_qc",{
            "candidate_registry.csv":(enriched,REGISTRY_FIELDS+["sequence_length","unusual_chars","route_status","identity_verified","length_hint","qc_status"]),
            "raw_archive_manifest.csv":(records(con,"imports"),["import_id","batch_id","source_file","source_sha256","archive_path","imported_at","parse_status","encoding","record_count"]),
            "import_errors.csv":(records(con,"errors"),["error_id","import_id","source_file","source_sha256","source_location","severity","message"]),
        },{"batch_id":batch,"new_candidates":new})
    return {"batch_id":batch,"files":len(paths),"new_candidates":new,"snapshot":str(destination)}
