"""Explicit research workspaces, compact history and versioned local drafts.

Existing research remains in place. New studies receive independent project roots.
No endpoint chooses a study implicitly or launches work while restoring it.
"""
import json
import re
import sqlite3
import threading
from contextlib import closing
from pathlib import Path
from ..utils.core import atomic_view, audit, database, digest, initialize, now, records, uid, write_new

class DraftConflict(ValueError): pass

class StudyWorkspace:
    def __init__(self, base):
        self.base = base; self.root = base.root; self.lock = threading.RLock()
        self.directory = self.root/'state/research_tasks'; self.directory.mkdir(exist_ok=True)
        self.apps = {}; self._register_existing()

    def _file(self, ident):
        if not isinstance(ident, str) or not re.fullmatch(r'(LEGACY|study_[A-Za-z0-9_]+)', ident):
            raise ValueError('请选择有效的研究任务')
        return self.directory/(ident+'.json')

    def metadata(self, ident):
        file = self._file(ident)
        if not file.is_file(): raise ValueError('研究任务不存在，请从历史记录中选择')
        value = json.loads(file.read_text(encoding='utf-8'))
        if value.get('study_id') != ident: raise ValueError('任务登记记录不一致')
        return value

    def _name(self, value):
        if not isinstance(value, str) or not value.strip() or len(value.strip()) > 100 or any(ord(c)<32 for c in value):
            raise ValueError('任务名称请填写 1–100 个字符，不含控制字符')
        return value.strip()

    def _register_existing(self):
        if self._file('LEGACY').exists(): return
        with database(self.root) as con:
            existing = bool(records(con,'candidates') or records(con,'targets'))
        if not existing and not any((self.root/'results/ppi_runs').glob('*/report.json')): return
        archive = self.directory/uid('legacy_snapshot'); archive.mkdir()
        dbfile = self.root/'state/task_status.sqlite'
        with closing(sqlite3.connect(dbfile)) as source, closing(sqlite3.connect(archive/'task_status.sqlite')) as destination:
            source.backup(destination)
        inventory = []
        for prefix in ['data','results','config','logs']:
            for file in sorted((self.root/prefix).rglob('*')):
                if file.is_file() and not file.is_symlink() and file.resolve().is_relative_to(self.root):
                    raw=file.read_bytes()
                    inventory.append({'path':file.relative_to(self.root).as_posix(),'bytes':len(raw),'sha256':digest(raw)})
        write_new(archive/'files.json',json.dumps(inventory,ensure_ascii=False,indent=2))
        value = {'study_id':'LEGACY','name':'已有研究记录','created_at':now(),'updated_at':now(),
                 'legacy':True,'archive_snapshot':archive.relative_to(self.root).as_posix(),
                 'note':'原始研究保留在原路径；此记录提供显式历史入口，不移动或删除原件。'}
        write_new(self._file('LEGACY'),json.dumps(value,ensure_ascii=False,indent=2))

    def create(self, name, request_id):
        name = self._name(name)
        if not isinstance(request_id,str) or not re.fullmatch(r'[A-Za-z0-9_-]{12,100}',request_id):
            raise ValueError('新建请求缺少有效的重复提交标识')
        with self.lock:
            for file in self.directory.glob('study_*.json'):
                row=json.loads(file.read_text(encoding='utf-8'))
                if row.get('request_id') == request_id: return row
            ident=uid('study'); folder=self.root/'studies'/ident
            initialize(folder)
            workflow_config=self.root/"config/amp_workflows.json"
            if workflow_config.exists():write_new(folder/"config/amp_workflows.json",workflow_config.read_bytes())
            if (self.root/"SYNTHETIC_DATA_ONLY.txt").exists():
                write_new(folder/"SYNTHETIC_DATA_ONLY.txt","Independent synthetic UI test workspace.\n")
            value={'study_id':ident,'name':name,'created_at':now(),'updated_at':now(),'legacy':False,'request_id':request_id}
            write_new(self._file(ident),json.dumps(value,ensure_ascii=False,indent=2))
            audit(folder,'study_created',{'study_id':ident,'name':name})
            return value

    def project_root(self, ident, allow_deleted=False):
        value=self.metadata(ident)
        if value.get('deleted_at') and not allow_deleted: raise ValueError('此任务已删除，请先从已删除记录中恢复')
        if ident == 'LEGACY': return self.root
        original=self.root/'studies'/ident; folder=original.resolve()
        if not folder.is_relative_to(self.root/'studies') or original.is_symlink() or folder != original.absolute():
            raise ValueError('任务目录超出独立研究空间')
        return folder

    def app(self, ident):
        if not ident: raise ValueError('请先新建任务，或主动打开一条历史记录')
        with self.lock:
            folder=self.project_root(ident)
            if ident == 'LEGACY':
                self.base.on_change=lambda action,job:self.touch(ident,action,job)
                return self.base
            if ident not in self.apps:
                from .server import WebApplication
                self.apps[ident]=WebApplication(folder,client_factory=self.base.client_factory,
                    executor=self.base.pool,runtime_root=self.root,
                    on_change=lambda action,job:self.touch(ident,action,job))
            return self.apps[ident]

    def touch(self, ident, action, job=None):
        with self.lock:
            value=self.metadata(ident);value['updated_at']=now()
            if job:
                value['last_operation']={'action':action,'status':job['status'],'time':job.get('ended_at')}
            atomic_view(self._file(ident),json.dumps(value,ensure_ascii=False,indent=2))

    def rename(self, ident, name):
        name=self._name(name)
        with self.lock:
            folder=self.project_root(ident)
            value=self.metadata(ident);old=value['name'];value.update(name=name,updated_at=now())
            atomic_view(self._file(ident),json.dumps(value,ensure_ascii=False,indent=2))
            audit(folder,'study_renamed',{'previous_name':old,'name':name})
            return value

    def delete(self, ident):
        """Remove from active history without moving or deleting research files."""
        with self.lock:
            value=self.metadata(ident)
            if value.get('deleted_at'): return value
            folder=self.project_root(ident);app=self.app(ident)
            if any(j.get('status') in {'RUNNING','QUEUED'} for j in app.job_list()):
                raise ValueError('此任务仍有正在进行或排队的操作，请等待完成或停止计算后再删除')
            value.update(deleted_at=now(),updated_at=now())
            atomic_view(self._file(ident),json.dumps(value,ensure_ascii=False,indent=2))
            audit(folder,'study_deleted',{'study_id':ident,'recoverable':True})
            return value

    def restore(self, ident):
        with self.lock:
            value=self.metadata(ident)
            if not value.get('deleted_at'): return value
            folder=self.project_root(ident,allow_deleted=True)
            previous=value.pop('deleted_at');value.update(restored_at=now(),updated_at=now())
            atomic_view(self._file(ident),json.dumps(value,ensure_ascii=False,indent=2))
            audit(folder,'study_restored',{'study_id':ident,'deleted_at':previous})
            return value

    def draft(self, ident):
        file=self.project_root(ident)/'state/web_draft.json'
        if not file.exists(): return {'revision':0,'saved_at':None,'data':{}}
        return json.loads(file.read_text(encoding='utf-8'))

    def save_draft(self, ident, data, revision):
        if not isinstance(data,dict) or len(json.dumps(data,ensure_ascii=False).encode())>2*1024*1024:
            raise ValueError('草稿格式无效或超过 2 MiB，请导入文件保存大批量序列')
        if type(revision) is not int or revision < 0: raise ValueError('草稿版本无效')
        with self.lock:
            previous=self.draft(ident)
            if previous['data'] == data: return previous
            if previous['revision'] != revision:
                raise DraftConflict('另一个窗口已更新此任务。当前输入仍保存在本机，请重新打开任务核对后保存。')
            value={'revision':revision+1,'saved_at':now(),'data':data}
            folder=self.project_root(ident)
            write_new(folder/'state/web_draft_history'/(uid('draft')+'.json'),json.dumps(value,ensure_ascii=False,indent=2))
            atomic_view(folder/'state/web_draft.json',json.dumps(value,ensure_ascii=False,indent=2))
            self.touch(ident,'draft_saved')
            return value

    def state(self, ident):
        app=self.app(ident); result=app.state();result['study']=self.metadata(ident);result['draft']=self.draft(ident)
        return result

    def submit(self, ident, action, payload):
        compute={'ppi_run','engine_trial','ppi_analyze','ppi_batch','ppi_figure','structure_predict'}
        with self.lock:
            app=self.app(ident)
            if action in compute:
                from ..docking.engines.registry import external_calculation
                for folder in [self.root,*self.root.glob('studies/study_*')]:
                    active=external_calculation(folder)
                    if active:raise ValueError(active['message'])
                all_apps=[self.base,*self.apps.values()]
                if any(j.get('action') in compute and j.get('status') in {'QUEUED','RUNNING'}
                       for other in all_apps for j in other.job_list()):
                    raise ValueError('另一个研究任务正在计算，请等待或从该任务中停止')
            return app.submit(action,payload)

    def history(self, deleted=False):
        result=[]
        with self.lock:
            for file in self.directory.glob('*.json'):
                value=self.metadata(file.stem)
                if bool(value.get('deleted_at')) != deleted: continue
                folder=self.project_root(file.stem,allow_deleted=deleted)
                with database(folder) as con:
                    n_candidates=con.execute('SELECT count(*) FROM candidates').fetchone()[0]
                    n_targets=con.execute('SELECT count(*) FROM targets').fetchone()[0]
                app=self.base if value['study_id']=='LEGACY' else self.apps.get(value['study_id'])
                jobs=app.job_list() if app else []
                if not app:
                    for saved_job in sorted((folder/"state/ui_jobs").glob("*.json"),reverse=True):
                        try:
                            item=json.loads(saved_job.read_text(encoding="utf-8"))
                            if item.get("status") in {"RUNNING","QUEUED"}: item["status"]="INTERRUPTED"
                            jobs.append(item)
                        except (ValueError,OSError):continue
                runs=[]
                for report in (folder/'results/ppi_runs').glob('*/report.json'):
                    try:runs.append(json.loads(report.read_text(encoding='utf-8')))
                    except (ValueError,OSError):continue
                completed=sum(r.get('mode')=='EXPLORATORY_PPI' and r.get('status')=='COMPLETED' for r in runs)
                running=any(j['status'] in {'QUEUED','RUNNING'} for j in jobs)
                failed=bool(jobs and jobs[0]['status'] in {'ERROR','INTERRUPTED'})
                computing=any(j.get('action') in {'ppi_run','engine_trial','ppi_analyze','ppi_batch','ppi_figure','structure_predict'} and j.get('status') in {'QUEUED','RUNNING'} for j in jobs)
                status='RUNNING' if computing else 'PROCESSING' if running else 'ERROR' if failed else 'COMPLETED' if completed else 'NEEDS_PREPARATION' if n_candidates and n_targets else 'DRAFT'
                result.append({**{k:v for k,v in value.items() if k!='request_id'},'candidate_count':n_candidates,
                               'target_count':n_targets,'completed_runs':completed,'status':'DELETED' if deleted else status,
                               'resume_page':'prepare' if deleted else self.draft(value['study_id'])['data'].get('page','prepare')})
        return sorted(result,key=lambda r:r['updated_at'],reverse=True)

    def close(self):
        for app in self.apps.values():app.close()
