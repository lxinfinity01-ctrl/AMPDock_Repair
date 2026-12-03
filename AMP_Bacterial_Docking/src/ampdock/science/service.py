"""Shared web/CLI scientific-review commands. No command starts docking."""
from .admission import save_identity,save_structure,save_hypothesis,evaluate
from .audits import import_phase1,save_model_review
from .store import ScienceStore

def submit(root,payload):
 action=payload.get('operation');reviewer=payload.get('reviewer','');reason=payload.get('reason','');data=payload.get('data',{})
 if action=='identity':result=save_identity(root,payload.get('input_id'),payload.get('role'),data,reviewer,reason)
 elif action=='structure':result=save_structure(root,payload.get('input_id'),payload.get('role'),data,reviewer,reason)
 elif action=='hypothesis':result=save_hypothesis(root,payload.get('candidate_input_id'),payload.get('receptor_input_id'),payload.get('engine','lightdock_wsl'),data,reviewer,reason)
 elif action=='model':result=save_model_review(root,data,reviewer,reason)
 elif action=='import-phase1':result=import_phase1(root,payload.get('source'),reviewer,reason)
 elif action=='evaluate':return evaluate(root,payload.get('candidate_input_id'),payload.get('receptor_input_id'),payload.get('engine','lightdock_wsl'),payload.get('search_scope','LOCAL'))
 else:raise ValueError('科学审查操作无效')
 return {'status':'RECORDED','record':result,'execution_status':'NOT_EXECUTED'}

def snapshot(root):
 store=ScienceStore(root);return {'records':{kind:store.records(kind) for kind in ['identity','structure','hypothesis','model_audit']},'scope':'Independent records; no native result state overwritten'}
