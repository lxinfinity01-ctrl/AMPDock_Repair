"""Loopback-only UI with serialized jobs; uses the existing P0-P3 services."""
import base64
import binascii
import json
import mimetypes
import secrets
import threading
import time
import webbrowser
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

from ..utils.core import TARGET_FIELDS, audit, atomic_view, csv_text, database, digest, now, read_csv, records, require_project, settings, uid, write_new
from ..utils.environment import inspect
from ..sequence_qc.service import annotate, candidates, qc
from ..ingest.service import ingest
from ..ingest.parsers import SUPPORTED
from ..targets.registry import validate, MISSING
from ..structures.rcsb import RCSBClient, download_candidates, search_targets
from ..structures.review import approve, qc_structures
from ..structures.selection import register_selected
from ..structures.cif import category, inspect_cif, parse_cif
from ..scheduler.planner import plan
from ..scheduler.state import StateStore
from ..reports.summary import summarize
from ..docking.engines.hex_windows import HexWindowsAdapter
from ..docking.engines.lightdock_wsl import LightDockWSLAdapter
from ..docking.engines.registry import engine_for, engine_states, external_calculation
from ..docking.ppi import register_input, input_rows, checked_input, reference_rows
from ..analysis.profile import input_profile, save_declaration, save_pae, checked_structure_bytes, DeclarationError
from ..analysis.service import analysis_list, checked_analysis, model_view
from ..analysis.interpretation import interpreted_report, standard as interpretation_standard
from ..analysis.dashboard import result_summary
from ..analysis.routing import limits as amp_limits
from .batch import run_batch,batch_list
from ..analysis.figures import export_figure_bundle,figure_list
from .guided import TARGET_CATALOG, register_targets, searchable_targets
from .readiness import readiness
from .reference_preparation import prepare as prepare_references
from .studies import StudyWorkspace, DraftConflict
from .protocol import UI_PROTOCOL

ASSETS=Path(__file__).parent/"static"
MAX_BODY=30*1024*1024
MAX_UPLOAD=20*1024*1024
COMPUTE_ACTIONS={"engine_trial","ppi_run","ppi_analyze","ppi_batch","ppi_figure","ppi_evidence","ppi_benchmark","ppi_validate","ppi_model_validate","ppi_input_mature_qc","ppi_review_export","standard_batch_run","research_analyze","research_analyze_batch","research_handoff","research_md","structure_predict"}
CONFIG_KEYS={"peptide_hint_max_length","protein_hint_min_length","near_duplicate_identity","rcsb_max_candidates","replicates"}

class WebApplication:
    def __init__(self,root,client_factory=RCSBClient,executor=None,runtime_root=None,on_change=None):
        self.root=require_project(root); self.token=secrets.token_urlsafe(32)
        self.client_factory=client_factory; self.owns_pool=executor is None; self.pool=executor or ThreadPoolExecutor(max_workers=1,thread_name_prefix="ampdock-ui")
        self.on_change=on_change; self.runtime_root=Path(runtime_root or root).resolve()
        self.tools_cache=None; self.tools_lock=threading.Lock()
        self.jobs={}; self.lock=threading.RLock(); self.environment=inspect(self.root)
        self.engine=HexWindowsAdapter(self.root,runtime_root); self.cancellations={}; self.local=threading.local()
        self.ppi_engine=LightDockWSLAdapter(self.root,runtime_root)
        self.job_dir=self.root/"state/ui_jobs"; self.job_dir.mkdir(exist_ok=True)
        for file in sorted(self.job_dir.glob("*.json")):
            try:
                job=json.loads(file.read_text(encoding="utf-8"))
                if job["status"] in {"QUEUED","RUNNING"}:
                    job.update(status="INTERRUPTED",ended_at=now(),error="上次界面关闭时操作未完成，请检查输出后重新操作。")
                    atomic_view(file,json.dumps(job,ensure_ascii=False))
                self.jobs[job["job_id"]]=job
            except (ValueError,KeyError,OSError): continue
    def docking_engine(self,payload):
        selected=engine_for(self.root,self.runtime_root,payload.get("engine_id"),payload.get("run_id"))
        return self.ppi_engine if isinstance(selected,LightDockWSLAdapter) else selected
    def close(self):
        with self.lock:
            for event in self.cancellations.values(): event.set()
        if self.owns_pool: self.pool.shutdown(wait=True)
    def relative_file(self,value,prefixes,extensions=None):
        if not isinstance(value,str) or not value: raise ValueError("请选择项目内的文件")
        file=Path(value)
        if not file.is_absolute(): file=self.root/file
        resolved=file.resolve()
        if not resolved.is_relative_to(self.root): raise ValueError("只能访问当前项目内的文件")
        relative=resolved.relative_to(self.root)
        if not any(relative.is_relative_to(Path(prefix)) for prefix in prefixes): raise ValueError("此文件不属于可访问的数据目录")
        if extensions and resolved.suffix.lower() not in extensions: raise ValueError("不支持此文件类型")
        if not resolved.is_file(): raise ValueError("文件不存在，请先下载或导入")
        return resolved
    def scientific_tools(self):
        from ..analysis.validation import probe_capabilities
        with self.tools_lock:
            if self.tools_cache is None or time.monotonic()-self.tools_cache[0]>30:
                self.tools_cache=(time.monotonic(),probe_capabilities(root=self.runtime_root))
            return self.tools_cache[1]
    def table(self,name):
        file=self.root/"results"/name
        return read_csv(file) if file.exists() else []
    def job_list(self):
        with self.lock: return [dict(j) for j in reversed(list(self.jobs.values()))][:60]
    def _save_job(self,job):
        atomic_view(self.job_dir/(job["job_id"]+".json"),json.dumps(job,ensure_ascii=False,indent=2))
    def submit(self,action,payload):
        allowed={"upload","paste","sequence_qc","annotate","target_save","target_import","target_batch","guided_search","search","download","structure_qc","approve","plan","summarize","settings","engine_check","engine_trial","ppi_upload","ppi_stop_run","ppi_check","ppi_run","ppi_analyze","ppi_batch","ppi_figure","prepare_references","ppi_profile","ppi_pae","ppi_evidence","ppi_benchmark","ppi_validate","ppi_model_validate","ppi_input_mature_qc","ppi_review_export","standard_batch_run","research_analyze","research_analyze_batch","research_handoff","research_md","scientific_review"}
        allowed.update({'standard_preparation','campaign_prepare','ppi_upload_batch','structure_predict','structure_prediction_adopt'})
        if action not in allowed: raise ValueError("不支持的操作；真实对接尚未开放")
        if not isinstance(payload,dict): raise ValueError("操作内容必须为对象")
        job={"job_id":uid("ui"),"action":action,"status":"QUEUED","created_at":now(),"started_at":"","ended_at":"","result":None,"error":""}
        with self.lock:
            if action in COMPUTE_ACTIONS and external_calculation(self.root):raise ValueError(external_calculation(self.root)["message"])
            if action in {'ppi_profile','ppi_pae','scientific_review'} and any(j['action'] in COMPUTE_ACTIONS and j['status'] in {'RUNNING','QUEUED'} for j in self.jobs.values()):
                raise ValueError('已有计算或评估正在运行，请完成或停止后再追加输入声明/PAE记录')
            if action in COMPUTE_ACTIONS and any(j["action"] in COMPUTE_ACTIONS and j["status"] in {"RUNNING","QUEUED"} for j in self.jobs.values()):
                raise ValueError("已有一个计算任务正在运行或排队，请等待或停止它")
            if action in COMPUTE_ACTIONS: self.cancellations[job["job_id"]]=threading.Event()
            self.jobs[job["job_id"]]=job; self._save_job(job)
        self.pool.submit(self._execute,job["job_id"],payload)
        return dict(job)
    def _execute(self,job_id,payload):
        with self.lock:
            job=self.jobs[job_id]
            if job["status"]=="CANCELLED":
                self.cancellations.pop(job_id,None); return
            job.update(status="RUNNING",started_at=now()); self._save_job(job)
        self.local.job_id=job_id
        try:
            result=self.perform(job["action"],payload)
            status="CANCELLED" if result.get("status")=="CANCELLED" else "ERROR" if result.get("status") in {"FAIL","FAILED","PARTIAL","TIMED_OUT"} else "DONE"
            with self.lock: job.update(status=status,result=result,error=result.get("error",result.get("reason","") if status=="ERROR" else ""),ended_at=now()); self._save_job(job)
            audit(self.root,"ui_operation_complete",{"job_id":job_id,"action":job["action"]})
        except InterruptedError as error:
            with self.lock: job.update(status="CANCELLED",error='',message=str(error),ended_at=now()); self._save_job(job)
            audit(self.root,"ui_operation_cancelled",{"job_id":job_id,"action":job["action"]})
        except Exception as error:
            with self.lock: job.update(status="ERROR",error=str(error),ended_at=now()); self._save_job(job)
            audit(self.root,"ui_operation_error",{"job_id":job_id,"action":job["action"],"error":str(error)})
        finally:
            self.local.job_id=None
            with self.lock: self.cancellations.pop(job_id,None)
            if self.on_change: self.on_change(job["action"],dict(job))
    def cancel(self,job_id):
        with self.lock:
            job=self.jobs.get(job_id)
            if not job or job["action"] not in COMPUTE_ACTIONS or job["status"] not in {"RUNNING","QUEUED"}:
                raise ValueError("此操作不是可停止的计算任务")
            self.cancellations[job_id].set()
            job["message"]="已请求停止，等待引擎退出"
            if job["status"]=="QUEUED": job.update(status="CANCELLED",ended_at=now())
            self._save_job(job)
            return dict(job)
    def engine_progress(self,job_id,value):
        if not job_id: return
        with self.lock:
            job=self.jobs[job_id]; job["progress"]=value
            job["message"]=value["message"]; self._save_job(job)
    def upload(self,payload,kind="sequences"):
        files=payload.get("files")
        if not isinstance(files,list) or not files: raise ValueError("请选择要导入的文件")
        decoded=[]; total=0
        for item in files:
            name=item.get("name","")
            if not name or "/" in name or "\\" in name or ":" in name or name in {".",".."}: raise ValueError("文件名无效")
            if kind=="targets" and Path(name).suffix.lower()!=".csv": raise ValueError("靶点清单请使用 CSV 模板")
            if kind=="sequences" and Path(name).suffix.lower() not in SUPPORTED: raise ValueError("不支持的序列文件类型："+name)
            try: raw=base64.b64decode(item.get("content_base64",""),validate=True)
            except (ValueError,binascii.Error): raise ValueError("文件编码无效，请重新选择文件")
            total+=len(raw)
            if total>MAX_UPLOAD: raise ValueError("每次上传总大小不能超过 20 MiB，请分批导入")
            decoded.append((name,raw))
        if kind=="targets" and len(decoded)!=1: raise ValueError("每次选择一个靶点 CSV 文件")
        paths=[]
        for name,raw in decoded:
            file=self.root/"data/raw/incoming/ui_uploads"/digest([name,digest(raw)])[:32]/name
            if file.exists():
                if digest(file.read_bytes())!=digest(raw): raise ValueError("已有上传原件发生变化，已停止以保留来源")
            else: write_new(file,raw)
            paths.append(file)
        if kind=="targets": return validate(self.root,paths[0])
        imported=[ingest(self.root,file) for file in paths]
        quality=qc(self.root)
        return {"import":{"files":len(paths),"new_candidates":sum(r["new_candidates"] for r in imported),"snapshots":[r["snapshot"] for r in imported]},"sequence_qc":quality}
    def perform(self,action,payload):
        if not isinstance(payload,dict): raise ValueError("操作内容必须为对象")
        if action in {'ppi_run','ppi_batch'}:
            draftfile=self.root/'state/web_draft.json'
            conditions=json.loads(draftfile.read_text(encoding='utf-8')).get('data',{}).get('research_conditions') if draftfile.exists() else None
            if conditions:
                from ..analysis.routing import recommend
                routed=recommend(conditions,self.runtime_root)
                blockers=[b for candidate in routed['candidates'] for b in candidate['blockers']]
                if blockers:raise ValueError('运行前兼容性检查：'+'；'.join(blockers))
        if action=="prepare_references": return prepare_references(self.root,self.runtime_root,payload.get("selections"))
        result=self._perform(action,payload)
        if action in {"upload","paste","target_save","target_import","target_batch","ppi_upload"} or (
                action == "ppi_upload_batch" and result['counts']['imported']):
            result["preparation"]=prepare_references(self.root,self.runtime_root)
            from ..batch.campaign_service import registered_preview
            result['standard_preparation_preview']=registered_preview(self.root)
        return result
    def _perform(self,action,payload):
        if not isinstance(payload,dict): raise ValueError("操作内容必须为对象")
        if action in {'standard_preparation','campaign_prepare'}:
            from ..batch.campaign_service import standardize_active,start_preparation
            return (standardize_active if action=='standard_preparation' else start_preparation)(self.runtime_root)
        if action=="scientific_review":
            from ..science.service import submit
            return submit(self.root,payload)
        if action=="structure_predict":
            from .structure_prediction import run
            job_id=getattr(self.local,'job_id',None)
            return run(self.root,self.runtime_root,payload,self.cancellations.get(job_id),
                       lambda value:self.engine_progress(job_id,value))
        if action=="structure_prediction_adopt":
            from .structure_prediction import adopt
            return adopt(self.root,payload)
        if action=="standard_batch_run":
            from ..batch.service import submit as submit_standard_batch
            return submit_standard_batch(self.root,self.runtime_root,payload)
        if action=="research_analyze_batch":
            from ..analysis.research_tools import run_batch as research_batch
            return research_batch(self.root,self.runtime_root,payload,cancel=self.cancellations.get(getattr(self.local,"job_id",None)))
        if action=="research_analyze":
            from ..analysis.research_tools import run_analysis
            return run_analysis(self.root,self.runtime_root,payload,cancel=self.cancellations.get(getattr(self.local,"job_id",None)))
        if action=="research_handoff":
            from ..analysis.research_tools import handoff
            return handoff(self.root,payload)
        if action=="research_md":
            from ..analysis.md_workflow import prepare
            return prepare(self.root,payload)
        if action=="ppi_profile":
            result=save_declaration(self.root,payload.get('input_id'),payload.get('molecular_form','UNKNOWN'),payload.get('system_context','UNKNOWN'),
                payload.get('reviewer',''),payload.get('reason',''),payload.get('identity_evidence',''),payload.get('activity_evidence',''),model_source_type=payload.get('model_source_type','UNKNOWN'))
            return {'status':'SAVED','declaration':result}
        if action=="ppi_pae":
            if payload.get('acknowledge_pae_mapping') is not True:
                raise ValueError('请明确确认PAE来源序列身份与残基顺序对应当前完整输入')
            item=payload.get('file')
            if not isinstance(item,dict):raise ValueError('请选择本机PAE JSON文件')
            try:raw=base64.b64decode(item.get('content_base64',''),validate=True)
            except (ValueError,binascii.Error):raise ValueError('PAE文件编码无效')
            result=save_pae(self.root,payload.get('input_id'),item.get('name'),raw,payload.get('reviewer',''),payload.get('reason',''))
            return {'status':'SAVED','pae':result}
        if action=="ppi_evidence":
            from ..analysis.evidence import assess_analysis
            job_id=getattr(self.local,'job_id',None)
            return assess_analysis(self.root,payload.get('analysis_id'),
                {key:payload[key] for key in ('top_n_values','cluster_thresholds') if key in payload},cancel=self.cancellations.get(job_id))
        if action=="ppi_benchmark":
            from ..analysis.benchmark import run_benchmark
            return run_benchmark(self.root,payload)
        if action=="ppi_model_validate":
            from ..analysis.model_qc import run_models
            job_id=getattr(self.local,'job_id',None)
            return run_models(self.root,payload.get('analysis_id'),self.runtime_root,pose_ids=payload.get('pose_ids'),cancel=self.cancellations.get(job_id),progress=lambda value:self.engine_progress(job_id,value))
        if action=="ppi_review_export":
            from ..analysis.credibility import export_review
            return export_review(self.root,payload.get('analysis_id'),self.runtime_root)
        if action=="ppi_validate":
            from ..analysis.validation import validate_structure
            row,_=checked_structure_bytes(self.root,payload.get('input_id'))
            if payload.get('role') and payload['role']!=row['role']:raise ValueError('输入角色不一致')
            return validate_structure(self.root,row['path'],payload.get('tool','auto'),timeout=60)
        if action=="ppi_input_mature_qc":
            from .batch_review import run_input_qc
            return run_input_qc(self.root,self.runtime_root,payload.get('input_id'))
        if action=="ppi_stop_run":
            from ..analysis.service import run_directory
            folder,report,_=run_directory(self.root,payload.get("run_id"))
            if report.get("engine_id")!="haddock3_wsl" or report.get("status")!="RUNNING":raise ValueError("仅可停止运行中的本地HADDOCK任务")
            (folder/"cancel.requested").touch(exist_ok=True)
            return {"status":"STOP_REQUESTED","run_id":report["run_id"]}
        if action=="ppi_check": return self.docking_engine(payload).check_installation()
        if action=="ppi_upload_batch":
            from .batch_structures import register_batch
            return register_batch(self.root,payload,MAX_UPLOAD)
        if action=="ppi_upload":
            item=payload.get("file")
            source=payload.get('source_path')
            if source and item:raise ValueError('上传文件与已下载文件请选择其一')
            if source:
                file=self.relative_file(source,['data/structures/downloaded'],{'.cif','.mmcif'})
                raw=file.read_bytes();name=file.name
            else:
                if not isinstance(item,dict):raise ValueError('请选择结构文件')
                try:raw=base64.b64decode(item.get('content_base64',''),validate=True)
                except (ValueError,binascii.Error):raise ValueError('结构文件编码无效')
                name=item.get('name','')
            if len(raw)>MAX_UPLOAD:raise ValueError('结构文件超过20 MiB')
            if not isinstance(name,str):raise ValueError('结构文件名无效')
            if Path(name).suffix.lower() in {'.cif','.mmcif'}:
                return register_selected(self.root,raw,name,payload.get('role'),payload.get('linked_id'),
                    payload.get('reviewer',''),payload.get('reason',''),payload.get('chain_id'),payload.get('acknowledge_chain_selection'))
            return register_input(self.root,raw,name,payload.get('role'),payload.get('linked_id'),
                                  payload.get('reviewer',''),payload.get('reason',''))
        if action=="ppi_batch":
            job_id=getattr(self.local,"job_id",None)
            return run_batch(self.root,self.docking_engine(payload),{**payload,'structures_only':True},self.cancellations.get(job_id),
                             lambda value:self.engine_progress(job_id,value))
        if action=="ppi_figure":
            job_id=getattr(self.local,"job_id",None)
            return export_figure_bundle(self.root,payload.get('analysis_id'),payload.get('pose_id'),runtime_root=self.runtime_root,
                cancel=self.cancellations.get(job_id),progress=lambda value:self.engine_progress(job_id,value))
        if action=="ppi_analyze":
            job_id=getattr(self.local,"job_id",None)
            return self.docking_engine(payload).analyze(payload,cancel=self.cancellations.get(job_id),
                progress=lambda value:self.engine_progress(job_id,value))
        if action=="ppi_run":
            job_id=getattr(self.local,"job_id",None)
            return self.docking_engine(payload).run({**payload,'structures_only':True},cancel=self.cancellations.get(job_id),
                                       progress=lambda value:self.engine_progress(job_id,value))
        if action=="engine_check": return self.engine.check_installation()
        if action=="engine_trial":
            job_id=getattr(self.local,"job_id",None)
            task=self.engine.prepare_input({"mode":"VENDOR_EXAMPLE","example_id":payload.get("example_id")})
            return self.engine.run(task,cancel=self.cancellations.get(job_id),progress=lambda value:self.engine_progress(job_id,value))
        if action=="upload": return self.upload(payload)
        if action=="target_import": return self.upload(payload,"targets")
        if action=="target_batch": return register_targets(self.root,payload)
        if action=="guided_search":
            with database(self.root) as con: targets=searchable_targets(records(con,"targets"))
            if not targets: raise ValueError("请先为蛋白靶点填写目标物种；RNA 与脂质需要单独方案")
            result=search_targets(self.root,self.client_factory(self.root),target_ids={r["target_id"] for r in targets})
            result["message"]="仅检索已填写物种的蛋白靶点，结果仍需核对链身份、菌株和结构。"
            if result.get("errors"): result["warning"]="部分或全部检索未完成，请查看结构页面的问题记录。"
            return result
        if action=="paste":
            text=payload.get("text","")
            if not isinstance(text,str) or not text.strip(): raise ValueError("请先粘贴序列")
            file=self.root/"data/raw/incoming/ui_pasted"/digest(text.encode("utf-8"))/"pasted_sequences.txt"
            if not file.exists(): write_new(file,text)
            elif file.read_text(encoding="utf-8")!=text: raise ValueError("已有粘贴原件发生变化，已停止以保留来源")
            return {"import":ingest(self.root,file),"sequence_qc":qc(self.root)}
        if action=="sequence_qc": return qc(self.root)
        if action=="annotate":
            if type(payload.get("verified",False)) is not bool: raise ValueError("身份确认状态无效")
            result=annotate(self.root,payload.get("candidate_id",""),payload.get("annotation",""),payload.get("reviewer",""),payload.get("reason",""),payload.get("verified",False),payload.get("route") or None)
            qc(self.root); return result
        if action=="target_save":
            supplied=payload.get("target",{})
            if not isinstance(supplied,dict) or not str(supplied.get("target_name","")).strip(): raise ValueError("请填写靶点名称")
            row={k:str(supplied.get(k,"")).strip() for k in TARGET_FIELDS}
            row["selected_structure_id"]=""; row["chain_ids"]=""
            with database(self.root) as con: existing=records(con,"targets")
            if row["target_id"] and row["target_id"] not in {t["target_id"] for t in existing}: raise ValueError("此靶点已不存在，请刷新页面")
            file=write_new(self.root/"data/raw/incoming"/uid("target_form")/"target.csv",csv_text([row],TARGET_FIELDS))
            return validate(self.root,file)
        if action=="search":
            with database(self.root) as con: targets=records(con,"targets")
            if not targets: raise ValueError("请先登记至少一个靶点")
            result=search_targets(self.root,self.client_factory(self.root))
            result["message"]="仅生成结构候选，需人工核查后批准。"
            if result.get("errors"): result["warning"]="部分或全部检索未完成，请查看检索错误表。"
            return result
        if action=="download":
            ids=payload.get("pdb_ids",[])
            rows=self.table("structure_candidates.csv")
            if not isinstance(ids,list) or not ids: raise ValueError("请勾选需要下载的候选结构")
            allowed={r.get("pdb_id") for r in rows}
            if not set(ids)<=allowed: raise ValueError("只能下载候选清单中的结构")
            result=download_candidates(self.root,[r for r in rows if r.get("pdb_id") in ids],self.client_factory(self.root))
            qc_structures(self.root,self.root/"data/structures/downloaded")
            if result.get("failed"): result["warning"]="存在下载失败项，请查看下载记录。"
            return result
        if action=="structure_qc": return qc_structures(self.root,self.root/"data/structures/downloaded")
        if action=="approve":
            file=self.relative_file(payload.get("file"),["data/structures/downloaded"],{".cif"})
            return approve(self.root,payload.get("target_id",""),file,payload.get("chains",""),payload.get("reviewer",""),payload.get("reason",""))
        if action=="plan": return plan(self.root)
        if action=="summarize":
            run_id=payload.get("run_id") or None
            if run_id and (Path(run_id).name!=run_id or run_id in {".",".."}): raise ValueError("运行编号无效")
            return summarize(self.root,run_id)
        if action=="settings":
            incoming=payload.get("settings",{})
            if not isinstance(incoming,dict) or set(incoming)-CONFIG_KEYS: raise ValueError("包含不支持修改的设置")
            proposed={**settings(self.root),**incoming}
            file=write_new(self.root/"config/history"/(uid("settings")+".json"),json.dumps(proposed,ensure_ascii=False,indent=2))
            checked=settings(self.root,file)
            atomic_view(self.root/"config/settings.yaml",json.dumps(checked,ensure_ascii=False,indent=2)+"\n")
            audit(self.root,"ui_settings_saved",{"file":str(file),"sha256":digest(checked)})
            return {"status":"SAVED"}
        raise ValueError("真实对接尚未开放")
    def state(self):
        from ..analysis.validation_status import validation_reviews
        from ..analysis.model_qc import unbound_qc_issues
        config=settings(self.root)
        ppi_states=engine_states(self.root,self.runtime_root)
        ppi_states["lightdock_wsl"]={**self.ppi_engine.check_installation(),"engine_id":"lightdock_wsl","name":"LightDock"}
        ppi_status=ppi_states["lightdock_wsl"]; ppi_runs=self.ppi_engine.runs()
        prepared_inputs=[];input_issues=[]
        for item in input_rows(self.root):
            try:
                checked,_=checked_input(self.root,item.get('input_id'),item.get('role'))
                prepared_inputs.append(checked)
            except (ValueError,OSError,KeyError,TypeError,UnicodeError) as error:
                input_issues.append({'input_id':item.get('input_id'),'label':item.get('label'),'role':item.get('role'),'error':str(error),
                    'object_id':item.get('candidate_id') if item.get('role')=='candidate' else item.get('target_id'),
                    'kind':'SCIENTIFIC_ROUTE' if isinstance(error,DeclarationError) else 'TECHNICAL'})
        sequence_rows=candidates(self.root,config)
        with database(self.root) as con:
            targets=records(con,"targets"); approvals=records(con,"approvals"); imports=records(con,"imports"); errors=records(con,"errors")
        approval_map={r["target_id"]:r for r in approvals}
        targets=[{**r,"approval":approval_map.get(r["target_id"])} for r in targets]
        plans=self.table("run_plan.csv")
        current_candidates={r["candidate_id"]:r for r in sequence_rows}
        current_targets={r["target_id"]:{k:v for k,v in r.items() if k not in {"imported_at","approval"}} for r in targets}
        stale=len(plans)!=len(sequence_rows)*len(targets)*config["replicates"]
        for row in plans:
            candidate=current_candidates.get(row.get("candidate_id")); target=current_targets.get(row.get("target_id"))
            if candidate is None or target is None:
                stale=True; continue
            input_hash=digest({"candidate":candidate,"target":target,"approval":approval_map.get(row["target_id"])})
            config_hash=digest({"settings":config,"input_hash":input_hash,"adapter_version":"unintegrated-P0-P3"})
            if row.get("input_hash")!=input_hash or row.get("config_hash")!=config_hash: stale=True
        missing_current=({"NO_CANDIDATES"} if not sequence_rows else set())|({"NO_TARGETS"} if not targets else set())
        missing_planned={r.get("reason_codes") for r in self.table("needs_review.csv") if r.get("scope")=="project"}
        plan_exists=(self.root/"results/run_plan.csv").exists()
        stale=plan_exists and (stale or missing_current!=missing_planned)
        structures=self.table("structure_review_queue.csv")
        downloaded={}
        for file in sorted((self.root/"data/structures/downloaded").glob("*.cif")):
            downloaded[file.stem.split("_",1)[0].upper()]=str(file.relative_to(self.root)).replace("\\","/")
        for row in structures:
            full=row.get("path") or downloaded.get(row.get("pdb_id","").upper())
            if full:
                try: row["file"]=str(self.relative_file(full,["data/structures/downloaded"],{".cif"}).relative_to(self.root)).replace("\\","/")
                except ValueError: pass
        runs=[]
        for directory in sorted((self.root/"runs").iterdir(),reverse=True):
            if not directory.is_dir(): continue
            file=directory/"run_plan.csv"
            run_plans=read_csv(file) if file.exists() else []
            runs.append({"run_id":directory.name,"tasks":len(run_plans),"file":"runs/"+directory.name+"/run_plan.csv"})
        reports=[]
        for file in sorted((self.root/"results/reports").glob("*/report.md"),reverse=True):
            reports.append({"name":"运行报告", "file":str(file.relative_to(self.root)).replace("\\","/"),"created_at":file.parent.name})
        events=[]; logfile=self.root/"logs/events.jsonl"
        if logfile.exists():
            with logfile.open(encoding="utf-8") as stream:
                from collections import deque
                for line in deque(stream,maxlen=30):
                    try: events.append(json.loads(line))
                    except ValueError: continue
        matrix=readiness(self.root, sequence_rows, targets, any(e.get('available') for e in ppi_states.values()))
        profiles={p['input_id']:p for p in matrix['scientific_profiles']}
        prepared_inputs=[{**row,'scientific_profile':profiles.get(row['input_id'])} for row in prepared_inputs]
        input_issues=[{**row,'scientific_profile':profiles.get(row['input_id'])} for row in input_issues]
        return {"project":{"name":"AMP_Bacterial_Docking","root":str(self.root),"stage":"单链蛋白探索性对接","local_only":True,"engine_available":ppi_status.get("available",False),"synthetic":(self.root/"SYNTHETIC_DATA_ONLY.txt").exists()},
          "counts":{"candidates":len(sequence_rows),"identity_review":sum(not r.get("identity_verified") for r in sequence_rows),"targets":len(targets),"approved":len(approvals),"structures":sum(bool(r.get("pdb_id")) for r in structures),"tasks":len(self.table("run_plan.csv")),"real_docking_runs":sum(r.get('status')=='COMPLETED' and r.get('mode')=='EXPLORATORY_PPI' for r in ppi_runs)},
          "validation_reviews":validation_reviews(self.root,prepared_inputs)+unbound_qc_issues(self.root),"ppi_engines":ppi_states,"external_calculation":external_calculation(self.root),"ppi_engine":ppi_status,"ppi_inputs":prepared_inputs,"ppi_input_issues":input_issues,"amp_length_classes":amp_limits(self.runtime_root),"research_summary":result_summary(self.root,self.runtime_root),"ppi_runs":ppi_runs,"ppi_figures":figure_list(self.root),"ppi_batches":batch_list(self.root),
          "reference_preparation":json.loads((self.root/"state/reference_preparation.json").read_text(encoding="utf-8")) if (self.root/"state/reference_preparation.json").exists() else None,
          "readiness":matrix,"scientific_profiles":list(profiles.values()),
          "engine":self.engine.check_installation(),"engine_trials":self.engine.trials(),
          "target_catalog":TARGET_CATALOG,"guided_search_target_ids":[r["target_id"] for r in searchable_targets(targets)],
          "candidates":sequence_rows,"targets":targets,"structures":structures,"plans":plans,"plan_stale":stale,"needs_review":self.table("needs_review.csv"),"duplicates":self.table("duplicate_map.csv"),"missing_fields":[{"target_id":t["target_id"],"field":field,"severity":"REVIEW","message":"Missing information"} for t in targets for field in MISSING if not t.get(field)],"imports":imports,"import_errors":errors[-100:],"search_errors":self.table("structure_search_errors.csv"),"downloads":self.table("download_manifest.csv"),"runs":runs[:40],"reports":reports[:40],"exports":[name for name in ["results/candidate_registry.csv","results/sequence_qc.csv","results/duplicate_map.csv","results/structure_review_queue.csv","results/run_plan.csv","results/import_errors.csv"] if (self.root/name).exists()],"events":list(reversed(events)),"jobs":self.job_list(),"environment":self.environment,"settings":config}
    def structure_source(self,file):
        source=self.relative_file(file,['data/structures/downloaded'],{'.cif','.mmcif'})
        report=inspect_cif(source.read_text(encoding='utf-8'))
        return {**report,'source_file':source.relative_to(self.root).as_posix(),'source_sha256':digest(source.read_bytes())}
    def preview(self,file):
        source=self.relative_file(file,["data/structures/downloaded","data/structures/approved"],{".cif"})
        text=source.read_text(encoding="utf-8"); report=inspect_cif(text); data=parse_cif(text)
        chains={r["chain_id"]:{"chain_id":r["chain_id"],"polymer_type":r["polymer_type"],"sequence_length":r["sequence_length"],"observed_residues":r["observed_residues"],"points":[]} for r in report["chains"]}
        seen=set(); model=None; count=0
        for atom in category(data,"_atom_site"):
            current=atom.get("pdbx_pdb_model_num","1")
            if model is None: model=current
            if current!=model: continue
            chain=chains.get(atom.get("label_asym_id"))
            if not chain: continue
            name="CA" if chain["polymer_type"].startswith("polypeptide") else "P"
            if atom.get("label_atom_id")!=name: continue
            key=(chain["chain_id"],atom.get("label_seq_id"))
            if key in seen: continue
            seen.add(key); count+=1
            if count>15000: break
            chain["points"].append([float(atom["cartn_"+axis]) for axis in "xyz"])
        return {"pdb_id":report["pdb_id"],"chains":list(chains.values()),"representation":"Cα / P skeleton; first model; max 15000 points", "truncated":count>15000,"flags":report["flags"]}

class UIHTTPServer(ThreadingHTTPServer):
    daemon_threads=True
    def __init__(self,address,app,task_mode=True):
        self.app=app; self.workspace=StudyWorkspace(app) if task_mode else None
        super().__init__(address,Handler)
    def server_close(self):
        if self.workspace: self.workspace.close()
        super().server_close()

class Handler(BaseHTTPRequestHandler):
    server_version="AMPDockLocal/0.2"
    def log_message(self,format,*args): pass
    def send(self,status,body,content_type="application/json; charset=utf-8",download=None):
        if not isinstance(body,bytes): body=json.dumps(body,ensure_ascii=False).encode("utf-8")
        self.send_response(status); self.send_header("Content-Type",content_type); self.send_header("Content-Length",str(len(body)))
        self.send_header("Cache-Control","no-store"); self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Content-Security-Policy","default-src 'self'; script-src 'self'; worker-src 'self' blob:; style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; object-src 'none'; base-uri 'none'")
        if download:
            from urllib.parse import quote
            self.send_header("Content-Disposition","attachment; filename*=UTF-8''"+quote(download))
        self.end_headers(); self.wfile.write(body)
    def trusted(self,write=False):
        port=self.server.server_address[1]; host=self.headers.get("Host","")
        allowed={"127.0.0.1:"+str(port),"localhost:"+str(port)}
        if host not in allowed: raise PermissionError("仅允许本机访问")
        origin=self.headers.get("Origin")
        if origin and origin!="http://"+host: raise PermissionError("此页面来源不受信任")
        if write and not secrets.compare_digest(self.headers.get("X-AMPDock-Token",""),self.server.app.token): raise PermissionError("会话已失效，请刷新页面")
    def do_GET(self):
        try:
            self.trusted(); route=urlsplit(self.path); query=parse_qs(route.query)
            if route.path=="/api/session": return self.send(200,{"token":self.server.app.token,"ui_protocol":UI_PROTOCOL})
            if route.path=="/api/ppi-interpretation-standard":return self.send(200,interpretation_standard())
            if route.path in {'/api/research-campaign','/api/research-campaign-summary'}:
                from ..batch.campaign_service import view
                result=view(self.server.app.runtime_root)
                return self.send(200,result,download='AMPDock_all_pairs_campaign.json' if route.path.endswith('-summary') else None)
            if route.path=="/api/research-dashboard" and self.server.workspace:
                from ..analysis.dashboard import summarize as dashboard_summary
                return self.send(200,dashboard_summary(self.server.workspace))
            if route.path=="/api/studies" and self.server.workspace: return self.send(200,{"studies":self.server.workspace.history(deleted=query.get("deleted",["0"])[0]=="1")})
            if route.path=="/api/draft" and self.server.workspace: return self.send(200,self.server.workspace.draft(query.get("study",[None])[0]))
            if route.path=="/api/method-benchmark":
                file=self.server.app.relative_file(query.get('file',[''])[0],['results/docking_benchmarks'],{'.json','.md'})
                return self.send(200,file.read_bytes(),'application/json' if file.suffix=='.json' else 'text/markdown; charset=utf-8',file.name)
            app=self.server.app
            if route.path.startswith("/api/") and self.server.workspace:
                ident=query.get("study",[None])[0]
                if route.path=="/api/state" and not ident: return self.send(200,{"mode":"HOME","jobs":[],"project":{"name":"AMP_Bacterial_Docking","root":str(self.server.app.root),"local_only":True}})
                app=self.server.workspace.app(ident)
            if route.path=="/api/state": return self.send(200,self.server.workspace.state(ident) if self.server.workspace else app.state())
            if route.path=="/api/structure-prediction":
                from .structure_prediction import preview
                return self.send(200,preview(app.root,query.get('scope',['study'])[0]))
            if route.path=="/api/scientific-admission":
                from ..science.service import snapshot
                return self.send(200,snapshot(app.root))
            if route.path=="/api/batch-platform":
                from ..batch.service import view
                return self.send(200,view(app.root,app.runtime_root))
            if route.path=="/api/batch-summary":
                from ..batch.reporting import document
                value=document(app.root,app.runtime_root)
                return self.send(200,value,download='AMPDock_batch_summary.json')
            if route.path=="/api/batch-results.csv":
                from ..batch.reporting import pair_csv
                return self.send(200,pair_csv(app.root,app.runtime_root).encode('utf-8'),'text/csv; charset=utf-8','AMPDock_batch_results.csv')
            if route.path=="/api/batch-inventory":
                from ..batch.inventory import scan
                return self.send(200,scan(app.runtime_root))
            if route.path=="/api/result-catalog":
                from ..analysis.result_management import catalog
                return self.send(200,catalog(app.root))
            if route.path=="/api/result-run":
                from ..analysis.result_management import detail
                return self.send(200,detail(app.root,query.get('run',[''])[0],app.runtime_root))
            if route.path=="/api/research-tools":
                from ..analysis.research_tools import capabilities
                return self.send(200,capabilities(app.runtime_root))
            if route.path=="/api/research-records":
                rows=[]
                for file in sorted((app.root/'results/research_analysis').glob('*/report.json'),reverse=True):
                    rows.append(json.loads(file.read_text(encoding='utf-8')))
                return self.send(200,{'records':rows})
            if route.path=="/api/ppi-profiles":return self.send(200,{'profiles':app.state()['scientific_profiles']})
            if route.path=="/api/ppi-evidence":
                from ..analysis.evidence import analysis_evidence
                _,report=checked_analysis(app.root,query.get('analysis',[''])[0])
                value=analysis_evidence(app.root,report)
                from ..analysis.credibility import evidence_summary
                value['credibility']=evidence_summary(app.root,report,app.runtime_root)
                return self.send(200,value)
            if route.path=="/api/scientific-tools":
                return self.send(200,app.scientific_tools())
            if route.path=="/api/ppi-benchmarks":
                rows=[]
                for file in sorted((app.root/'results/docking_benchmarks').glob('*/report.json'),reverse=True):
                    try:rows.append(json.loads(file.read_text(encoding='utf-8')))
                    except (ValueError,OSError):continue
                return self.send(200,{'benchmarks':rows[:50]})
            if route.path=="/api/jobs": return self.send(200,{"jobs":app.job_list()})
            if route.path=="/api/ppi-source":return self.send(200,app.structure_source(query.get("file",[""])[0]))
            if route.path=="/api/structure-preview": return self.send(200,app.preview(query.get("file",[""])[0]))
            if route.path=="/api/ppi-analysis":
                rows=analysis_list(app.root,query.get("run",[""])[0])
                latest=next((r for r in rows if r.get("status")=="COMPLETED"),None)
                if latest is None:raise ValueError("本次运行尚无完成的质量评估")
                _,report=checked_analysis(app.root,latest["analysis_id"])
                from ..analysis.credibility import enriched_report
                return self.send(200,enriched_report(app.root,report,app.runtime_root))
            if route.path=="/api/ppi-model":return self.send(200,model_view(app.root,query.get("analysis",[""])[0],query.get("pose",[""])[0],app.runtime_root))
            if route.path=="/api/ppi-preview": return self.send(200,engine_for(app.root,app.runtime_root,run_id=query.get("run",[""])[0]).preview(query.get("run",[""])[0],int(query.get("index",["0"])[0]),int(query.get("swarm",["0"])[0])))
            if route.path=="/api/download":
                file=app.relative_file(query.get("file",[""])[0],["results","data/processed","data/structures/downloaded","data/structures/approved","data/structures/ppi_inputs","config","runs"],{".csv",".fasta",".md",".json",".cif",".pdb",".zip",".yaml",".log",".png",".pse",".pml",".txt"})
                return self.send(200,file.read_bytes(),mimetypes.guess_type(file.name)[0] or "application/octet-stream",file.name)
            if route.path=="/api/source-download":
                file=app.relative_file(query.get("file",[""])[0],["data/raw"],SUPPORTED)
                name=query.get("name",[file.name])[0]
                if Path(name).name!=name or any(c in name for c in "\r\n/\\:"): raise ValueError("原件文件名无效")
                return self.send(200,file.read_bytes(),"application/octet-stream",name)
            assets={"/structure-prediction.js":"structure-prediction.js","/batch-platform.js":"batch-platform.js","/result-report.js":"result-report.js","/research.js":"research.js","/":"index.html","/app.js":"app.js","/engines.js":"engines.js","/prepare.js":"prepare.js","/docking.js":"docking.js","/workspace.js":"workspace.js","/studies.js":"studies.js","/reference-preparation.js":"reference-preparation.js","/help.js":"help.js","/interpretation.js":"interpretation.js","/quality.js":"quality.js","/molecular-viewer.js":"molecular-viewer.js","/docking-interpretation.js":"docking-interpretation.js","/molecular-figure-standard.js":"molecular-figure-standard.js","/vendor/3Dmol-min.js":"vendor/3Dmol-min.js","/styles.css":"styles.css","/science.js":"science.js","/credibility.js":"credibility.js"}
            if route.path not in assets: return self.send(404,{"error":"页面不存在"})
            file=ASSETS/assets[route.path]
            return self.send(200,file.read_bytes(),{".html":"text/html; charset=utf-8",".js":"text/javascript; charset=utf-8",".css":"text/css; charset=utf-8"}[file.suffix])
        except PermissionError as error: self.send(403,{"error":str(error)})
        except (ValueError,OSError) as error: self.send(400,{"error":str(error)})
        except Exception as error: self.send(500,{"error":"读取失败："+str(error)})
    def do_POST(self):
        try:
            self.trusted(True)
            route=urlsplit(self.path); query=parse_qs(route.query)
            if route.path not in {"/api/actions","/api/cancel","/api/studies","/api/study-rename","/api/study-delete","/api/study-restore","/api/draft","/api/ppi-source","/api/ppi-batch-preview","/api/recommend","/api/result-role","/api/batch-cancel","/api/batch-pairing","/api/batch-review"}: return self.send(404,{"error":"操作不存在"})
            if self.headers.get("Content-Type","").split(";",1)[0]!="application/json": raise ValueError("请求格式无效")
            size=int(self.headers.get("Content-Length","0"))
            if size<=0 or size>MAX_BODY: return self.send(413,{"error":"请求过大，请分批导入（每次至多 20 MiB）"})
            value=json.loads(self.rfile.read(size))
            if not isinstance(value,dict): raise ValueError("请求内容无效")
            if route.path=="/api/recommend":
                from ..analysis.routing import recommend
                return self.send(200,recommend(value,self.server.app.runtime_root))
            workspace=self.server.workspace; ident=query.get("study",[None])[0]
            if workspace:
                if route.path=="/api/studies": return self.send(201,workspace.create(value.get("name"),value.get("request_id")))
                if route.path=="/api/study-rename": return self.send(200,workspace.rename(ident,value.get("name")))
                if route.path=="/api/study-delete": return self.send(200,workspace.delete(ident))
                if route.path=="/api/study-restore": return self.send(200,workspace.restore(ident))
                if route.path=="/api/draft": return self.send(200,workspace.save_draft(ident,value.get("data"),value.get("revision")))
                app=workspace.app(ident)
            else: app=self.server.app
            if route.path=='/api/ppi-batch-preview':
                from .batch_structures import preview
                return self.send(200,preview(app.root,value.get('role'),value.get('files'),MAX_UPLOAD))
            if route.path=='/api/batch-pairing':
                from ..batch.pairing import update
                return self.send(200,update(app.root,value))
            if route.path=='/api/batch-review':
                from .batch_review import record
                return self.send(200,record(app.root,value))
            if route.path=='/api/batch-cancel':
                from ..batch.store import BatchStore
                BatchStore(app.root).cancel(value.get('batch_id'))
                return self.send(200,{'status':'CANCEL_REQUESTED'})
            if route.path=='/api/result-role':
                from ..analysis.result_management import set_role
                return self.send(200,set_role(app.root,value.get('task_id'),value.get('run_id'),value.get('role'),value.get('revision')))
            if route.path=='/api/ppi-source':
                item=value.get('file')
                if not isinstance(item,dict) or not isinstance(item.get('name'),str) or Path(item['name']).suffix.lower() not in {'.cif','.mmcif'}:
                    raise ValueError('请选择mmCIF原始结构文件查看链与组分')
                try:raw=base64.b64decode(item.get('content_base64',''),validate=True)
                except (ValueError,binascii.Error):raise ValueError('结构文件编码无效')
                if len(raw)>MAX_UPLOAD:raise ValueError('结构文件超过20 MiB')
                return self.send(200,{**inspect_cif(raw.decode('utf-8')),'source_sha256':digest(raw),'read_only':True})
            if route.path=="/api/cancel": return self.send(200,app.cancel(value.get("job_id")))
            if route.path!="/api/actions": raise ValueError("任务工作区尚未启用")
            return self.send(202,workspace.submit(ident,value.get("action"),value.get("payload",{})) if workspace else app.submit(value.get("action"),value.get("payload",{})))
        except PermissionError as error: self.send(403,{"error":str(error)})
        except DraftConflict as error: self.send(409,{"error":str(error)})
        except (ValueError,TypeError,OSError) as error: self.send(400,{"error":str(error)})
    def do_OPTIONS(self): self.send(403,{"error":"不支持跨站请求"})

def serve(root,port=8765,open_browser=False):
    if not 1<=port<=65535: raise ValueError("端口必须在 1–65535 之间")
    app=WebApplication(root)
    try: server=UIHTTPServer(("127.0.0.1",port),app,task_mode=True)
    except OSError as error:
        app.close()
        if getattr(error,"winerror",None)==10048 or error.errno==98:
            raise ValueError("端口已被占用，请使用 --port 8766 或检查已有窗口") from error
        raise ValueError("本机服务无法启动："+str(error)) from error
    url="http://127.0.0.1:"+str(server.server_address[1])
    audit(app.root,"ui_started",{"url":url,"local_only":True})
    print("AMPDock local interface: "+url,flush=True)
    print("Project: "+str(app.root),flush=True)
    if open_browser: threading.Timer(.5,lambda:webbrowser.open(url)).start()
    try: server.serve_forever()
    except KeyboardInterrupt: pass
    finally:
        server.server_close(); app.close()
