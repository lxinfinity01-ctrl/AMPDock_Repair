"""Transactional state machine and immutable attempt directories; execution deferred to P4/P5."""
import json
import time
from pathlib import Path
from ..utils.core import audit, csv_text, database, now, records, save, uid, write_new
TRANSITIONS={"PENDING":{"RUNNING","REVIEW"},"RUNNING":{"OUTPUT_VALIDATION","FAIL","REVIEW"},"OUTPUT_VALIDATION":{"PASS","FAIL","REVIEW"},"PASS":set(),"FAIL":set(),"REVIEW":set()}

class StateStore:
    def __init__(self,root): self.root=Path(root)
    def register(self,tasks):
        with database(self.root) as con:
            for task in tasks:
                existing=con.execute("SELECT data FROM tasks WHERE task_id=?",(task["task_id"],)).fetchone()
                if existing and json.loads(existing[0])!=task: raise ValueError("Task identity collision; refusing overwrite")
                save(con,"tasks",task["task_id"],task)
    def create_attempts(self,run_id,tasks):
        if not run_id or Path(run_id).name!=run_id or run_id in {".",".."}: raise ValueError("Unsafe run ID")
        destination=self.root/"runs"/run_id
        if destination.exists(): raise ValueError("Run already exists; immutable run directories cannot be overwritten")
        destination.mkdir(parents=True)
        self.register(tasks)
        with database(self.root) as con:
            for task in tasks:
                task_dir=destination/task["task_id"]; task_dir.mkdir()
                write_new(task_dir/"task.json",json.dumps(task,ensure_ascii=False,indent=2))
                attempt=uid("attempt")
                con.execute("INSERT INTO attempts(attempt_id,task_id,run_id,status) VALUES (?,?,?,?)",(attempt,task["task_id"],run_id,"PENDING"))
        return destination
    def transition(self,attempt_id,new_status,reason="",exit_code=None,resources=None,validation=None):
        with database(self.root) as con:
            con.execute("BEGIN IMMEDIATE")
            row=con.execute("SELECT * FROM attempts WHERE attempt_id=?",(attempt_id,)).fetchone()
            if not row: raise ValueError("Unknown attempt")
            if new_status not in TRANSITIONS.get(row["status"],set()): raise ValueError("Invalid state transition: "+row["status"]+" -> "+new_status)
            if new_status=="PASS":
                required=["input_valid","exit_success","required_outputs_exist","outputs_parseable","chains_valid","residues_valid"]
                if not validation or not all(validation.get(k) is True for k in required): raise ValueError("PASS requires complete output validation evidence")
                if row["exit_code"]!=0 and exit_code!=0: raise ValueError("PASS requires successful program exit code")
            timestamp=now(); start=timestamp if new_status=="RUNNING" else row["started_at"]
            terminal=new_status in {"PASS","FAIL","REVIEW"}; end=timestamp if terminal else row["ended_at"]
            from datetime import datetime
            elapsed=(datetime.fromisoformat(end)-datetime.fromisoformat(start)).total_seconds() if end and start else None
            con.execute("UPDATE attempts SET status=?,started_at=?,ended_at=?,exit_code=?,error=?,elapsed_seconds=?,resources=? WHERE attempt_id=?",(new_status,start,end,exit_code if exit_code is not None else row["exit_code"],reason,elapsed,json.dumps(resources or {}),attempt_id))
            con.execute("INSERT INTO events(attempt_id,time,old_status,new_status,reason) VALUES (?,?,?,?,?)",(attempt_id,timestamp,row["status"],new_status,reason))
            audit(self.root,"task_transition",{"attempt_id":attempt_id,"from":row["status"],"to":new_status,"reason":reason,"validation":validation},con)
    def status(self,run_id=None):
        with database(self.root) as con:
            sql="SELECT * FROM attempts"; params=()
            if run_id: sql+=" WHERE run_id=?"; params=(run_id,)
            return [dict(row) for row in con.execute(sql,params)]
    def recover(self,run_id,reason):
        if not reason.strip(): raise ValueError("Recovery reason required")
        count=0
        for row in self.status(run_id):
            if row["status"] in {"RUNNING","OUTPUT_VALIDATION"}:
                self.transition(row["attempt_id"],"REVIEW","Interrupted attempt: "+reason); count+=1
        return count
    def failed_tasks(self,run_id):
        ids={r["task_id"] for r in self.status(run_id) if r["status"]=="FAIL"}
        with database(self.root) as con: return [r for r in records(con,"tasks") if r["task_id"] in ids]
    def resumable_tasks(self,run_id):
        ids={r["task_id"] for r in self.status(run_id) if r["status"]=="PENDING"}
        with database(self.root) as con: return [r for r in records(con,"tasks") if r["task_id"] in ids]
