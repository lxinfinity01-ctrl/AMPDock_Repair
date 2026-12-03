"""Inventory of genuine project registrations, deduplicated with provenance."""
import json,sqlite3
from pathlib import Path
from contextlib import closing
from ..utils.core import digest
from ..web.reference_preparation import source_roots
from ..docking.ppi import reference_rows,input_rows,checked_input
from ..analysis.profile import input_profile
from ..analysis.routing import limits
from ..science.admission import structure_docking_admission
from ..science.store import ScienceStore
from .methods import route
from .pairing import model_choices

def collapse(roots):
 candidates={};targets={}
 for group in roots:
  for row in group['candidates']:
   seq=row.get('sequence_normalized',row.get('sequence_raw',''));key=digest(seq)
   candidates.setdefault(key,{'sequence':seq,'length':len(seq),'sources':[]})['sources'].append({'root':group['root'],'candidate_id':row['candidate_id'],'source':row.get('source_file')})
  for row in group['targets']:
   fields={k:str(row.get(k) or '').strip().casefold() for k in ['target_name','organism','strain','gene_name','accession','target_class']};key=digest(fields)
   targets.setdefault(key,{'identity':fields,'sources':[]})['sources'].append({'root':group['root'],'target_id':row['target_id']})
 return {'candidates':list(candidates.values()),'targets':list(targets.values()),'source_projects':len(roots)}

def scan(runtime):
 groups=[]
 for base in source_roots(runtime):
  if (base/'SYNTHETIC_DATA_ONLY.txt').exists():continue
  with closing(sqlite3.connect((base/'state/task_status.sqlite').as_uri()+'?mode=ro',uri=True)) as con:
   c=[json.loads(r[0]) for r in con.execute('SELECT data FROM candidates')];t=[json.loads(r[0]) for r in con.execute('SELECT data FROM targets')]
  groups.append({'root':str(base),'candidates':c,'targets':t})
 return collapse(groups)

def pair_ids(candidate_id,target_id):
 return {'pair_id':'pair_'+digest([candidate_id,target_id])[:24],'candidate_id':candidate_id,'target_id':target_id}

def cross_product(candidates,targets):
 return [pair_ids(c['candidate_id'],t['target_id']) for c in candidates for t in targets]

def matrix(root,pairing=None):
 candidates=reference_rows(root,'candidate');targets=reference_rows(root,'receptor');cm={c['candidate_id']:c for c in candidates};tm={t['target_id']:t for t in targets};prepared={};bad={}
 for item in input_rows(root):
  role=item['role'];key=item.get('candidate_id') or item.get('target_id')
  try:
   checked,_=checked_input(root,item['input_id'],role);obj=(cm if role=='candidate' else tm).get(key,{})
   profile=input_profile(root,checked,obj)
   if profile['blockers']:raise ValueError('；'.join(profile['blockers']))
   prepared.setdefault((role,key),[]).append(checked)
  except (ValueError,OSError,KeyError) as exc:bad.setdefault((role,key),[]).append(str(exc))
 rows=[];choices=model_choices(root);config=limits(root);science=ScienceStore(root)
 refs=cross_product(candidates,targets) if pairing is None else (
  {**pair_ids(p['candidate_id'],p['target_id']),'pairing_index':i} for i,p in enumerate(pairing['rows'],1)
  if p['candidate_id'] in cm and p['target_id'] in tm)
 for row in refs:
  c=cm[row['candidate_id']];t=tm[row['target_id']];seq=c.get('sequence_normalized','');cs=prepared.get(('candidate',row['candidate_id']),[]);rs=prepared.get(('receptor',row['target_id']),[])
  selection=choices.get(row['pair_id'],{})
  for role,models in [('candidate',cs),('receptor',rs)]:
   if len(models)>1 or (models and role in selection):
    row[role+'_models']=[{'input_id':m['input_id'],'name':Path(m['path']).name} for m in models]
  if 'candidate' in selection:cs=[item for item in cs if item['input_id']==selection['candidate']]
  if 'receptor' in selection:rs=[item for item in rs if item['input_id']==selection['receptor']]
  review=science.latest('structure',{'input_id':cs[0]['input_id']}) if len(cs)==1 else None
  form=review['content']['data']['molecular_form'] if review else None
  strategy=route(len(seq),t,config,form,has_candidate_model=len(cs)==1)
  missing=[]
  if not cs:missing.append('候选缺少经校验完整结构')
  if not rs:missing.append('靶标缺少经校验完整结构')
  ambiguous=len(cs)>1 or len(rs)>1 or any(row.get(role+'_models') and not models for role,models in [('candidate',cs),('receptor',rs)])
  status='NEEDS_SELECTION' if ambiguous else 'SPECIAL' if not strategy['executable'] else 'MISSING' if missing else 'READY'
  row.update(candidate_name=c.get('original_id') or '候选 '+str(candidates.index(c)+1),target_name=t.get('target_name'),length=len(seq),organism=t.get('organism'),strain=t.get('strain'),target_class=t.get('target_class'),preparation_status=status,reason=strategy['reason'] if status=='SPECIAL' else '存在多个模型版本，请明确选择' if ambiguous else '；'.join(missing+bad.get(('candidate',row['candidate_id']),[])+bad.get(('receptor',row['target_id']),[])),recommended_engines=strategy['engines'],QC_status='NOT_CHECKED',docking_status='NOT_STARTED',result_status='NOT_RUN')
  if len(cs)==1:row['candidate_input_id']=cs[0]['input_id']
  if len(rs)==1:row['receptor_input_id']=rs[0]['input_id']
  if status=='READY':row['input_sha256']={'candidate':cs[0]['sha256'],'receptor':rs[0]['sha256']}
  row['technical_preparation_status']=status;row['execution_status']='NOT_EXECUTED';row['scientific_quality']='NOT_ASSESSED'
  if status=='READY':
   row['reason']=strategy['reason']
   decisions={engine:{scope:structure_docking_admission(root,cs[0],rs[0],engine,scope) for scope in ['LOCAL','ALL_SURFACE']} for engine in strategy['engines']}
   allowed=[(engine,scope) for engine,scopes in decisions.items() for scope,d in scopes.items() if d['status']=='ADMITTED']
   row['admission_by_method']=decisions;row['scientific_admission']=(decisions[allowed[0][0]][allowed[0][1]] if allowed else next(iter(decisions.values()))['LOCAL'])
   if not allowed:row.update(preparation_status='SCIENTIFIC_REVIEW',reason='；'.join(row['scientific_admission']['blockers']))
   else:row['recommended_engines']=list(dict.fromkeys(e for e,s in allowed))
  rows.append(row)
 return rows
