import sys,pathlib,json,argparse
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from ampdock.docking.engines.haddock_wsl import HADDOCK3WSLAdapter,PYTHON,DISTRO,VERSION
from ampdock.utils.core import atomic_view
parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['example','pilot','production','analyze']);parser.add_argument('--run-id');a=parser.parse_args()
state=ROOT/'state/engines/haddock3_wsl.json';state.parent.mkdir(parents=True,exist_ok=True)
if not state.exists():atomic_view(state,json.dumps({'version':VERSION,'python':PYTHON,'distro':DISTRO,'example_directory':'results/haddock_install_20261030/official_example','use':'nonprofit research'}))
study=ROOT if a.mode=='example' else ROOT/'studies/study_20261021T093246_0679dbe5e6';adapter=HADDOCK3WSLAdapter(study,ROOT)
last=[None]
def progress(x):
 if x.get('stage')!=last[0]:print(json.dumps(x,ensure_ascii=False),flush=True);last[0]=x.get('stage')
if a.mode=='example':result=adapter.run({'mode':'OFFICIAL_EXAMPLE','sampling':8,'select':4,'seed':917,'ncores':4},progress=progress)
elif a.mode=='analyze':result=adapter.analyze({'run_id':a.run_id},progress=progress)
else:
 from ampdock.docking.ppi import input_rows,checked_input
 from ampdock.docking.engines.registry import external_calculation
 if external_calculation(study):raise ValueError('Existing validation still running')
 inputs={}
 for item in input_rows(study):
  item,raw=checked_input(study,item['input_id'],item['role'])
  if item.get('sequence_length')==({'receptor':806,'candidate':148}[item['role']]):inputs[item['role']]=item['input_id']
 if len(inputs)!=2:raise ValueError('Exact 148/806 full-length inputs not found')
 result=adapter.run({'mode':'EXPLORATORY_PPI','acknowledge_exploratory':True,'candidate_input_id':inputs['candidate'],'receptor_input_id':inputs['receptor'],'sampling':200 if a.mode=='pilot' else 2000,'select':20 if a.mode=='pilot' else 100,'replicates':1 if a.mode=='pilot' else 3,'seed':917,'ncores':4},progress=progress)
if a.mode=='example' and result.get('status')=='COMPLETED':
 data=json.loads(state.read_text());data['verified_example_report']=result['report_file'];atomic_view(state,json.dumps(data,indent=2))
print(json.dumps({k:result[k] for k in ['run_id','status','error','analysis_error','quality_analysis','model_count','replicate_run_ids'] if k in result},ensure_ascii=False),flush=True)
sys.exit(0 if result.get('status')=='COMPLETED' else 1)
