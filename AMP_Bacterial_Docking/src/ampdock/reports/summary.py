"""Operational reports only; no docking ranking or biological activity claims."""
from pathlib import Path
from ..scheduler.state import StateStore
from ..utils.core import database, now, records, snapshot, write_new

def summarize(root,run_id=None):
    with database(root) as con:
        counts={name:len(records(con,name)) for name in ["candidates","targets","imports","errors","approvals"]}
    rows=StateStore(root).status(run_id)
    if run_id and not (Path(root)/"runs"/run_id).is_dir(): raise ValueError("Unknown run ID")
    failed=[r for r in rows if r["status"]=="FAIL"]
    destination=snapshot(root,"reports",{"failure_report.csv":(failed,["run_id","attempt_id","task_id","status","error","exit_code"])})
    text="# AMP docking P0–P3 operational report\n\n"
    text+="Generated: "+now()+"\n\n"
    text+="Registry: "+", ".join(k+"="+str(v) for k,v in counts.items())+".\n\n"
    text+="Task attempts: "+str(len(rows))+"; failed: "+str(len(failed))+".\n\n"
    text+="P0–P3 provides registry, structure candidates, review records and dry-run plans. No real docking engine is integrated. Dry-run REVIEW is a gate decision, never a docking PASS.\n\n"
    text+="RCSB hits are candidates pending human review. Predictions do not establish experimental binding or antimicrobial activity. Identity annotations never delete sequences.\n"
    write_new(destination/"report.md",text)
    return {"counts":counts,"attempts":len(rows),"failed":len(failed),"report":str(destination/"report.md")}
