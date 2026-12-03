"""Actual local HADDOCK3 execution, independent of LightDock coordinates or interfaces."""
import json,os,time,subprocess,shutil,zipfile
from pathlib import Path
from .haddock_common import ENGINE_ID,VERSION,SCORE,parameters,stage_input,config
from .lightdock_wsl import DISTRO,linux_path,LightDockWSLAdapter
from ..ppi import checked_input
from ...utils.core import digest,uid,now,atomic_view,write_new
PYTHON='/home/ampdock/.venvs/amp-haddock3-2026.10.1/bin/python'

class HADDOCK3WSLAdapter:
    engine_id=ENGINE_ID
    def __init__(self,root,runtime_root=None):self.root=Path(root).resolve();self.runtime_root=Path(runtime_root or root).resolve()
    def check_installation(self):
        try:
            data=json.loads((self.runtime_root/'state/engines/haddock3_wsl.json').read_text(encoding='utf8'))
            if data.get('version')!=VERSION or data.get('python')!=PYTHON or data.get('distro')!=DISTRO:raise ValueError('HADDOCK环境记录不匹配')
            available=False
            if data.get('verified_example_report'):
                file=(self.runtime_root/data['verified_example_report']).resolve()
                if not file.is_relative_to(self.runtime_root/'results/ppi_runs'):raise ValueError('示例记录路径异常')
                report=json.loads(file.read_text())
                available=report.get('status')=='COMPLETED' and report.get('engine_id')==ENGINE_ID and report.get('mode')=='OFFICIAL_EXAMPLE' and report.get('model_count',0)>0
                for model in report.get('models',[]):
                    path=(self.runtime_root/model['file']).resolve()
                    available=available and path.is_relative_to(file.parent) and digest(path.read_bytes())==model['sha256']
            return {**data,'engine_id':ENGINE_ID,'name':'HADDOCK3','installed':True,'available':available,'status':'READY_EXPLORATORY' if available else 'EXAMPLE_VALIDATION_REQUIRED','message':'刚体盲对接＋能量最小化 · 4核上限' if available else '已安装，等待CNS及官方示例验收'}
        except FileNotFoundError:return {'engine_id':ENGINE_ID,'name':'HADDOCK3','installed':False,'available':False,'status':'NOT_INSTALLED','message':'HADDOCK3尚未安装验收'}
        except (OSError,ValueError,KeyError) as error:return {'engine_id':ENGINE_ID,'name':'HADDOCK3','installed':False,'available':False,'status':'INSTALLATION_RECORD_INVALID','message':str(error)}
    def parameters(self,payload):return parameters(payload)
    def runs(self):return [r for r in LightDockWSLAdapter(self.root,self.runtime_root).runs() if r.get('engine_id')==ENGINE_ID]
    def preview(self,run_id,index,swarm=0):return LightDockWSLAdapter.preview(self,run_id,index,swarm)
    def run(self,payload,cancel=None,progress=None):
        params=parameters(payload);results=[];campaign=payload.get('replicate_group') or uid('haddock_campaign')
        for repeat in range(params['replicates']):
            if cancel and cancel.is_set():return {'status':'CANCELLED','replicate_run_ids':[r['run_id'] for r in results]}
            report=self._run_single({**payload,**params,'seed':params['seed']+repeat*1000,'replicates':1,'replicate_group':campaign,'replicate_index':repeat+1,'replicate_count':params['replicates']},cancel,progress)
            results.append(report)
            if report['status']!='COMPLETED':break
            try:
                analysis=self.analyze({'run_id':report['run_id']},cancel,progress)
                report['quality_analysis']={k:analysis[k] for k in ('analysis_id','score_count','selected_count','flags','status')}
            except InterruptedError:return {'status':'CANCELLED','replicate_run_ids':[r['run_id'] for r in results]}
            except Exception as error:report['analysis_error']=str(error)
        if not results:return {'status':'CANCELLED','model_count':0}
        return {**results[-1],'replicate_run_ids':[r['run_id'] for r in results]}
    def _run_single(self,payload,cancel=None,progress=None):
        mode=payload.get('mode','EXPLORATORY_PPI');admission=None
        if mode=='EXPLORATORY_PPI':
            from ...science.admission import require_admission
            admission=require_admission(self.root,payload.get('candidate_input_id'),payload.get('receptor_input_id'),ENGINE_ID,payload,
                                        structures_only=payload.get('structures_only') is True)
        params=parameters(payload);install=self.check_installation()
        if mode not in {'OFFICIAL_EXAMPLE','EXPLORATORY_PPI'}:raise ValueError('运行类型无效')
        if not install['installed'] or mode!='OFFICIAL_EXAMPLE' and not install['available']:raise ValueError('HADDOCK3尚未通过CNS及官方示例验收')
        if mode=='EXPLORATORY_PPI' and payload.get('acknowledge_exploratory') is not True:raise ValueError('请确认探索性计算范围')
        raw={};inputs={}
        if mode=='OFFICIAL_EXAMPLE':
            example=self.runtime_root/install['example_directory'];manifest=json.loads((example/'sources.json').read_text())
            for role,name in [('receptor','e2a-hpr_1GGR.pdb'),('candidate','e2a-hpr_1GGR.pdb')]:
                source=(example/name).read_bytes();expected=next(x['sha256'] for x in manifest if x['name']==name)
                if digest(source)!=expected:raise ValueError('官方示例源文件校验失败')
                text=source.decode('ascii');text=text.split('ENDMDL')[0]
                raw[role]=('\n'.join(l for l in text.splitlines() if l.startswith('ATOM  ') and l[21:22]==('A' if role=='receptor' else 'B'))+'\nEND\n').encode('ascii')
                # Official reference omits the final carbonyl O in both chains.
                # Trim only that incomplete terminal residue for this software example; research inputs remain strict.
                from ...analysis.quality import atoms
                example_atoms=atoms(raw[role]);last=example_atoms[-1]['residue']
                if not any(x['residue']==last and x['name']=='O' for x in example_atoms):
                    raw[role]=('\n'.join(x['line'] for x in example_atoms if x['residue']!=last)+'\nEND\n').encode('ascii')
                inputs[role]={'label':'HADDOCK官方E2A–HPr示例 · '+role,'source':'official fixed commit example','reason':'Official reference: each incomplete terminal residue omitted (missing carbonyl O), source hash retained; protein chains separated and randomly rotated by rigidbody; no experimental interface restraints used in this no-MD software test.'}
        else:
            for role in ('receptor','candidate'):
                item,data=checked_input(self.root,payload.get(role+'_input_id'),role);inputs[role]=item;raw[role]=data.read_bytes()
        work=self.root/'results/ppi_runs'/uid('ppi');work.mkdir(parents=True)
        report={'run_id':work.name,'engine_id':ENGINE_ID,'engine':'HADDOCK3','engine_version':VERSION,'native_score_spec':SCORE,'status':'RUNNING','analysis_status':'NOT_STARTED','mode':mode,'started_at':now(),
            'scientific_admission':admission,'parameters':params,'seed':params['seed'],'ncores':params['ncores'],'sampling_design':'HADDOCK_RANDOM_SURFACE_PATCHES','search_scope':'LOCAL','inputs':inputs,'input_sha256':{r:digest(x) for r,x in raw.items()},
            'replicate_group':payload.get('replicate_group'),'replicate_index':payload.get('replicate_index',1),'replicate_count':payload.get('replicate_count',1),
            'models':[],'model_count':0,'report_file':(work/'report.json').relative_to(self.root).as_posix(),
            'limitations':['刚体盲对接＋能量最小化；未运行MD或标准半柔性精修','原生评分仅用于相同方法、体系和设置内排序，不是亲和力','接触约束来自HADDOCK自身姿态；接触保留不构成独立稳定性证据','全长单体与天然装配适用性仍需复核；未验证结合或抗菌活性']}
        for role,name in [('receptor','receptor.pdb'),('candidate','ligand.pdb')]:write_new(work/name,raw[role])
        mapping={}
        for role in ('receptor','candidate'):
            staged,mapping[role]=stage_input(raw[role],role);write_new(work/('staged_'+role+'.pdb'),staged)
        write_new(work/'residue_mapping.json',json.dumps(mapping,indent=2));write_new(work/'workflow.cfg',config(work,params));write_new(work/'request.json',json.dumps(report,ensure_ascii=False,indent=2))
        def save():atomic_view(work/'report.json',json.dumps(report,ensure_ascii=False,indent=2))
        save();start=time.monotonic();process=None
        if os.name=='nt':command=['C:/Windows/System32/wsl.exe','-d',DISTRO,'-u','ampdock','--exec',PYTHON,linux_path(self.runtime_root/'tools/haddock_runner.py'),linux_path(work)]
        else:command=[PYTHON,str(self.runtime_root/'tools/haddock_runner.py'),str(work)]
        write_new(work/'launch.json',json.dumps({'argv':command},indent=2))
        try:
            with (work/'runner.log').open('wb') as log:
                process=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
                requested=None
                while process.poll() is None:
                    if cancel and cancel.is_set() or time.monotonic()-start>params['timeout_seconds']+60:
                        (work/'cancel.requested').touch(exist_ok=True)
                        if requested is None:requested=time.monotonic()
                        if time.monotonic()-requested>30:raise RuntimeError('停止请求未获监督器确认；保留进程记录供恢复')
                    try:value=json.loads((work/'progress.json').read_text())
                    except (ValueError,OSError):value={}
                    if progress:progress({'message':'HADDOCK3 · '+value.get('native_stage',value.get('stage','启动中')),'seconds':round(time.monotonic()-start,1),'ncores':params['ncores'],'stage':value.get('stage','STARTING'),'log_file':(work/'native.log').relative_to(self.root).as_posix()})
                    time.sleep(.5)
            state=json.loads((work/'progress.json').read_text())
            if state['stage']=='CANCELLED':report.update(status='CANCELLED',error='任务已停止')
            elif state['stage']=='TIMED_OUT':report.update(status='TIMED_OUT',error=state['error'])
            elif process.returncode or state['stage']!='EXPORTED':raise ValueError(state.get('error','原生计算或输出验证失败'))
            else:
                native=json.loads((work/'native_models.json').read_text());selected=sorted((m for m in native['models'] if m['stage']=='emref'),key=lambda m:(m['native_score'],m['native_id']))
                from ...analysis.quality import atoms,ca,interface
                nr=len(atoms((work/'staged_receptor.pdb').read_bytes()));nr_res=len(mapping['receptor']);nl_res=len(mapping['candidate'])
                for i,model in enumerate(selected):
                    data=atoms((work/model['file']).read_bytes());left,right=data[:nr],data[nr:];lc,rc=ca(left),ca(right)
                    report['models'].append({**model,'native_index':i,'pose_id':'h'+str(i+1),'rank':i+1,'native_score_spec':SCORE,'file':(work/model['file']).relative_to(self.root).as_posix(),
                        'receptor_residues':nr_res,'candidate_residues':nl_res,'ca_pairs_below_2_5_angstrom':sum(__import__('math').dist(a,b)<2.5 for a in lc for b in rc)})
                report.update(status='COMPLETED',model_count=len(selected),score_count=native['counts']['rigidbody'],native_counts=native['counts'],output_identity_validated=True)
        except Exception as error:report.update(status='FAIL',error=str(error))
        finally:
            if process is not None and process.poll() is None:
                (work/'cancel.requested').touch(exist_ok=True)
                try:process.wait(timeout=25)
                except subprocess.TimeoutExpired:report.update(status='FAIL',error='监督器尚未确认退出，禁止自动重启任务')
            report.update(seconds=round(time.monotonic()-start,1),ended_at=now());report['files']=[f.relative_to(self.root).as_posix() for f in work.iterdir() if f.is_file()];save()
        if report['status']=='COMPLETED':self.bundle(work,report)
        return report
    def bundle(self,work,report):
        lines=['# HADDOCK3运行报告','',report['run_id'],f"状态：{report['status']}；刚体模型{report.get('score_count',0)}；最小化模型{report['model_count']}",
            '流程：topoaa → rigidbody (ranair) → seletop → emref → clustfcc；无MD。','',*['- '+x for x in report['limitations']]]
        atomic_view(work/'report.md','\n'.join(lines));report['summary_file']=(work/'report.md').relative_to(self.root).as_posix();report['bundle_file']=(work/'results.zip').relative_to(self.root).as_posix()
        report['files']=list(dict.fromkeys(report['files']+[report['summary_file'],report['bundle_file']]))
        atomic_view(work/'report.json',json.dumps(report,ensure_ascii=False,indent=2))
        with zipfile.ZipFile(work/'results.zip.tmp','w',zipfile.ZIP_DEFLATED) as z:
            for file in sorted(work.rglob('*')):
                if file.is_file() and file.name not in {'results.zip','results.zip.tmp'}:z.write(file,file.relative_to(work).as_posix())
        (work/'results.zip.tmp').replace(work/'results.zip')
    def analyze(self,payload,cancel=None,progress=None):
        from ...analysis.haddock import analyze
        return analyze(self.root,payload.get('run_id'),cancel,progress,self.runtime_root)
