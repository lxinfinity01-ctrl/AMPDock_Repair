"""Scientific capability catalog separate from installed executable discovery."""
import math
from ..docking.input_checks import applicability

def registry():
 return [
 {'id':'lightdock_wsl','name':'LightDock','systems':['PROTEIN'],'formats':['pdb'],'score_direction':'descending','score_unit':'arbitrary units','max_residues':3000,'batch':True,'execution':'LOCAL_WSL','search':'Finite surface swarms; not complete global coverage','adapter':'ampdock.docking.engines.lightdock_wsl.LightDockWSLAdapter'},
 {'id':'haddock3_wsl','name':'HADDOCK3','systems':['PROTEIN'],'formats':['pdb'],'score_direction':'ascending','score_unit':'arbitrary units','max_residues':3000,'batch':True,'execution':'LOCAL_WSL','search':'Random surface AIR exploratory protocol; no invented experimental restraints','adapter':'ampdock.docking.engines.haddock_wsl.HADDOCK3WSLAdapter'},
 {'id':'hpepdock','name':'HPEPDOCK','systems':['PEPTIDE_PROTEIN'],'formats':['sequence','pdb'],'score_direction':'ascending','batch':False,'execution':'EXTERNAL_UNVERIFIED','search':'Blind peptide docking, short peptide recommendation'},
 {'id':'cabsdock','name':'CABS-dock','systems':['PEPTIDE_PROTEIN'],'formats':['sequence','pdb'],'score_direction':None,'batch':False,'execution':'SERVICE_UNAVAILABLE','search':'Flexible peptide blind search; official service outage'},
 {'id':'hdock','name':'HDOCK','systems':['PROTEIN'],'formats':['pdb'],'score_direction':'ascending','batch':False,'execution':'NOT_INTEGRATED'}]

def route(length,target,config=None,candidate_form=None, *, has_candidate_model=False):
 cfg=config or {'short_max':30,'medium_max':100};context=applicability(target,'receptor');kind=target.get('target_class','OTHER')
 if kind!='PROTEIN' or not context['allowed']:
  return {'executable':False,'engines':[],'reason':'；'.join(context['reasons']) or '需要经验证的专用'+kind+'适配器','analyses':['geometry_if_compatible'],'class':'SPECIAL'}
 if length<2:return {'executable':False,'engines':[],'reason':'序列无效','analyses':[],'class':'INVALID'}
 if candidate_form=='FLEXIBLE_PEPTIDE':return {'executable':False,'engines':['hpepdock','cabsdock'],'reason':'已声明柔性肽；需构象集合及经验证专用适配器','analyses':['geometry_if_compatible'],'class':'FLEXIBLE_REVIEW'}
 if (length<=cfg['short_max'] and not has_candidate_model
     and candidate_form not in {'FULL_LENGTH_PROTEIN','STRUCTURED_PEPTIDE'}):
  return {'executable':False,'engines':['hpepdock','cabsdock'],'reason':'短柔性肽须验证构象集合与专用适配器；不以单一模型自动放行','analyses':['geometry_if_compatible'],'class':'SHORT_REVIEW'}
 return {'executable':True,'engines':['lightdock_wsl','haddock3_wsl'],
         'reason':'短肽试算基于所选 PDB 的起始构象。' if length<=cfg['short_max'] else '双方结构已核对。',
         'analyses':['geometry','MolProbity','arpeggio','prodigy'],
         'class':'SHORT' if length<=cfg['short_max'] else 'MEDIUM' if length<=cfg['medium_max'] else 'LONG'}

def budget(value):
 result={k:value.get(k,d) for k,d in [('workers',1),('threads_per_task',1),('cpu_limit',4),('memory_gb',16),('per_task_memory_gb',4)]}
 if any(type(v) not in (int,float) or not math.isfinite(v) or v<=0 for v in result.values()) or any(type(result[k]) is not int for k in ['workers','threads_per_task','cpu_limit']):raise ValueError('资源预算必须为正，工作进程和CPU必须为整数')
 if result['workers']*result['threads_per_task']>result['cpu_limit'] or result['workers']*result['per_task_memory_gb']>result['memory_gb']:raise ValueError('并发CPU或内存预算超出限制')
 return result

def execution_parameters(engine,seed,steps=100,swarms=3,sampling=200,select=20,smoke=False,search_scope='LOCAL',replicates=1):
 if engine=='haddock3_wsl':
  from ..docking.engines.haddock_common import parameters
  return parameters({'seed':seed,'sampling':20 if smoke else sampling,'select':2 if smoke else select})
 if engine=='lightdock_wsl':
  from ..docking.sampling import sampling_parameters
  result=sampling_parameters({'steps':10 if smoke else steps,'swarm_count':1 if smoke else swarms,'search_scope':search_scope,'replicates':replicates,'seed':seed,'starting_points_seed':seed,'sampling_design':'INDEPENDENT_STARTS' if replicates>1 or search_scope=='ALL_SURFACE' else 'REGION_EXPLORATION'});result.pop('replicate_group',None);return result
 raise ValueError('引擎未接入实际计算')
