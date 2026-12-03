"""Append-only scientific evidence; never mutates registrations/native reports."""
import json,re
from pathlib import Path
from ..utils.core import digest,now,uid,write_new

KINDS={'identity','structure','hypothesis','model_audit'}
def evidence_path(root,item):
 root=Path(root).resolve();location=item.get('location','PROJECT');base=root
 if location=='WORKSPACE' and root.parent.name=='studies' and (root.parent.parent/'.ampdock-project').is_file():base=root.parent.parent
 elif location!='PROJECT':raise ValueError('证据来源位置无效')
 path=(base/str(item.get('path',''))).resolve()
 if not path.is_relative_to(base) or not path.is_file():raise ValueError('证据须位于当前项目或其已登记工作区')
 return base,path

def evidence(root,items):
 if not isinstance(items,list) or not items:raise ValueError('需要可校验的证据文件及来源')
 root=Path(root).resolve();out=[]
 for item in items:
  if not isinstance(item,dict):raise ValueError('证据格式无效')
  base,path=evidence_path(root,item)
  if not re.fullmatch('[0-9a-f]{64}',str(item.get('sha256',''))) or digest(path.read_bytes())!=item['sha256']:raise ValueError('证据SHA-256不一致')
  if item.get('kind') not in {'DATABASE','EXPERIMENT','SOURCE','MATURE_QC','STRUCTURE_REVIEW','AUDIT'}:raise ValueError('证据类别无效')
  out.append({**item,'path':path.relative_to(base).as_posix()})
 return out

class ScienceStore:
 def __init__(self,root):self.root=Path(root).resolve();self.directory=self.root/'state/scientific_admission'
 def records(self,kind):
  if kind not in KINDS:raise ValueError('科学记录类别无效')
  result=[]
  for path in (self.directory/kind).glob('science_*.json'):
   value=json.loads(path.read_text(encoding='utf-8'));content=value.get('content')
   if value.get('record_id')!=path.stem or not isinstance(content,dict) or content.get('kind')!=kind or digest(content)!=value.get('content_sha256'):raise ValueError('科学记录损坏，禁止静默放行')
   result.append(value)
  return result
 def append(self,kind,data,reviewer,reason):
  if kind not in KINDS or not isinstance(reviewer,str) or not reviewer.strip() or not isinstance(reason,str) or not reason.strip():raise ValueError('科学记录需要类别、记录人和依据')
  content={'kind':kind,'created_at':now(),'reviewer':reviewer.strip(),'reason':reason.strip(),'data':data};json.dumps(content,allow_nan=False)
  value={'record_id':uid('science'),'content_sha256':digest(content),'content':content};path=self.directory/kind/(value['record_id']+'.json');write_new(path,json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False));return value
 def latest(self,kind,match):
  values=[v for v in self.records(kind) if all(v['content']['data'].get(k)==x for k,x in match.items())]
  return max(values,key=lambda v:(v['content']['created_at'],v['record_id'])) if values else None
 def verify(self,record):
  data=record['content']['data'];evidence(self.root,data['evidence'])
  if data.get('qc_evidence'):evidence(self.root,[data['qc_evidence']])
  resolution=data.get('uncertainty_resolution') or {}
  if resolution.get('evidence'):evidence(self.root,resolution['evidence'])
  return data
