"""Local WSL2 LightDock adapter with actual coordinate export verification."""
import json
import math
import os
import re
import shutil
import subprocess
import time
from pathlib import Path
from ..ppi import checked_input, pdb_ca, scores
from ..artifacts import report_bundle
from ..sampling import sampling_parameters, repeat_parameters, FIXED, SCORING_FUNCTION, scoring_provenance
from ...utils.core import digest, uid, now, write_new, atomic_view, audit

DISTRO = 'AMP_Docking_Ubuntu_2204'
PYTHON = '/opt/ampdock-lightdock/bin/python'

def linux_path(path):
    value = Path(path).resolve().as_posix()
    if not re.match(r'^[A-Za-z]:/', value): raise ValueError('WSL adapter expects an absolute Windows drive path')
    return '/mnt/'+value[0].lower()+value[2:]

class LightDockWSLAdapter:
    def __init__(self, root, runtime_root=None):
        self.root = Path(root).resolve()
        self.runtime_root = Path(runtime_root or root).resolve()

    def check_installation(self):
        file = self.runtime_root/'state/engines/lightdock_wsl.json'
        if not file.exists(): return {'installed': False, 'available': False, 'status': 'NOT_INSTALLED', 'message': 'LightDock 环境尚未完成验证'}
        try:
            data = json.loads(file.read_text(encoding='utf-8'))
            if data.get('distro') != DISTRO or data.get('python') != PYTHON or data.get('version') != '0.9.4':
                raise ValueError('引擎安装记录不符合本适配器')
            available = False
            reference = data.get('verified_example_report')
            if reference:
                report_file = (self.runtime_root/reference).resolve()
                if not report_file.is_relative_to(self.runtime_root/'results/ppi_runs'): raise ValueError('验证记录路径异常')
                report = json.loads(report_file.read_text(encoding='utf-8'))
                available = report.get('status') == 'COMPLETED' and report.get('mode') == 'OFFICIAL_EXAMPLE' and report.get('model_count', 0) >= 1
                for model in report.get('models', []):
                    model_file = (self.runtime_root/model['file']).resolve()
                    if not model_file.is_relative_to(report_file.parent) or digest(model_file.read_bytes()) != model['sha256']:
                        available = False
            return {**data, 'installed': True, 'available': available,
                    'status': 'READY_EXPLORATORY' if available else 'EXAMPLE_VALIDATION_REQUIRED',
                    'message': '可运行多区域探索性对接、独立重复与构象质量评估' if available else '已安装，尚需官方示例与构象导出验收'}
        except (ValueError, OSError, KeyError) as error:
            return {'installed': False, 'available': False, 'status': 'INSTALLATION_RECORD_INVALID', 'message': str(error)}

    def runs(self):
        result = []
        for file in sorted((self.root/'results/ppi_runs').glob('*/report.json'), reverse=True):
            try:
                row=json.loads(file.read_text(encoding='utf-8'))
                if row.get('status')=='RUNNING' and (file.parent/'sampling_regions.json').exists():
                    regions=json.loads((file.parent/'sampling_regions.json').read_text(encoding='utf-8'))
                    row['swarm_indices']=regions['swarm_indices']
                result.append(row)
            except (ValueError, OSError): continue
        from ...analysis.service import analysis_list
        latest={}
        for item in analysis_list(self.root):
            if item.get('status')=='COMPLETED':latest.setdefault(item['run_id'],item)
        for row in result:
            item=latest.get(row['run_id'])
            if item:row['quality_analysis']={k:item[k] for k in ['analysis_id','score_count','selected_count','flags','status']}
        return result

    def run(self,payload,cancel=None,progress=None):
        if cancel is not None and cancel.is_set():return {'status':'CANCELLED','model_count':0}
        if payload.get('mode')=='OFFICIAL_EXAMPLE':return self._run_single(payload,cancel,progress)
        params=sampling_parameters(payload);results=[];reference=None
        for repeat in range(params['replicates']):
            if cancel and cancel.is_set():return {'status':'CANCELLED','replicate_run_ids':[r['run_id'] for r in results]}
            item={**payload,**repeat_parameters(params,repeat)}
            if params['replicates']==1:
                for key in ['replicate_index','replicate_count']:
                    if key in payload:item[key]=payload[key]
            item.pop('fixed_reference_provenance',None)
            if params['sampling_design']==FIXED and reference:
                item['fixed_reference_provenance']=reference
            def update(value):
                label='固定起点重复' if params['sampling_design']==FIXED else '区域探索'
                if progress:progress({**value,'message':f"{label} {repeat+1}/{params['replicates']} · "+value['message']})
            report=self._run_single(item,cancel,update);results.append(report)
            if report['status']!='COMPLETED':continue
            reference=reference or report.get('sampling_provenance')
            if params['sampling_design']==FIXED and not reference:
                raise ValueError('缺少实际起点记录，不能继续固定起点重复')
            try:report['quality_analysis']=self.analyze({'run_id':report['run_id']},cancel,update)
            except InterruptedError:return {'status':'CANCELLED','replicate_run_ids':[r['run_id'] for r in results]}
            except Exception as error:report['warning']='计算完成，质量评估未完成：'+str(error)
        result=dict(results[-1]);result['replicate_run_ids']=[r['run_id'] for r in results]
        result['replicate_results']=[{'run_id':r['run_id'],'status':r['status']} for r in results]
        if any(r['status']!='COMPLETED' for r in results):result['status']='PARTIAL' if any(r['status']=='COMPLETED' for r in results) else 'FAIL'
        return result

    def analyze(self,payload,cancel=None,progress=None):
        from ...analysis.service import prepare_analysis,finish_analysis
        if cancel and cancel.is_set():return {'status':'CANCELLED'}
        work,manifest=prepare_analysis(self.root,payload.get('run_id'),payload.get('top_n',40),payload.get('cluster_rmsd',4.0))
        # Reuse matching genuine exports when available; missing poses are reconstructed by LightDock.
        source=self.root/'results/ppi_runs'/manifest['run_id']
        original=json.loads((source/'report.json').read_text(encoding='utf-8'))
        by_id={(m.get('swarm',0),m['native_index']):m for m in original['models']}
        selection=json.loads((work/'selection.json').read_text(encoding='utf-8'))
        for swarm in sorted({r['swarm'] for r in selection}):
            rows=[r for r in selection if r['swarm']==swarm]
            # The native writer appends; never pre-populate a partially reusable swarm.
            if not all((r['swarm'],r['pose_index']) in by_id for r in rows):continue
            for row in rows:
                model=by_id[(row['swarm'],row['pose_index'])]
                file=(self.root/model['file']).resolve()
                if not file.is_relative_to(source) or digest(file.read_bytes())!=model['sha256']:raise ValueError('原始导出构象校验失败')
                shutil.copyfile(file,work/row['file'])
        command=['C:/Windows/System32/wsl.exe','-d',DISTRO,'-u','ampdock','--exec',PYTHON,
          linux_path(self.runtime_root/'tools/lightdock_analysis_runner.py'),linux_path(work)]
        write_new(work/'launch.json',json.dumps({'argv':command},indent=2))
        process=None;start=time.monotonic()
        try:
            with (work/'runner.log').open('wb') as output:
                process=subprocess.Popen(command,stdout=output,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
                requested=None
                while process.poll() is None:
                    if (cancel and cancel.is_set()) or time.monotonic()-start>1800:
                        (work/'cancel.requested').touch(exist_ok=True)
                        if requested is None:requested=time.monotonic()
                        if time.monotonic()-requested>20:process.terminate();raise RuntimeError('导出进程未响应停止')
                    if progress:progress({'message':'补导出筛选构象','seconds':round(time.monotonic()-start,1),'stage':'model_export'})
                    time.sleep(.3)
            native=json.loads((work/'progress.json').read_text())
            if native.get('stage')=='CANCELLED':raise InterruptedError('分析已停止')
            if process.returncode or native.get('stage')!='EXPORTED':raise ValueError(native.get('error','构象补导出失败'))
            return finish_analysis(self.root,work,cancel,progress)
        except Exception as error:
            manifest.update(status='CANCELLED' if isinstance(error,InterruptedError) else 'FAIL',error=str(error),ended_at=now())
            atomic_view(work/'analysis.json',json.dumps(manifest,ensure_ascii=False,indent=2))
            raise
        finally:
            if process is not None and process.poll() is None:
                (work/'cancel.requested').touch(exist_ok=True)
                try:process.wait(timeout=20)
                except subprocess.TimeoutExpired:process.terminate();process.wait(timeout=5)

    def _run_single(self, payload, cancel=None, progress=None):
        if cancel is not None and cancel.is_set():
            return {'status': 'CANCELLED', 'model_count': 0, 'error': '任务在启动前已停止'}
        mode = payload.get('mode')
        admission=None
        if mode=='EXPLORATORY_PPI':
            from ...science.admission import require_admission
            admission=require_admission(self.root,payload.get('candidate_input_id'),payload.get('receptor_input_id'),'lightdock_wsl',payload,
                                        structures_only=payload.get('structures_only') is True)
        installation = self.check_installation()
        if mode not in {'OFFICIAL_EXAMPLE', 'EXPLORATORY_PPI'}: raise ValueError('请选择官方验证或探索性蛋白对接')
        if not installation['installed'] or (mode != 'OFFICIAL_EXAMPLE' and not installation['available']):
            raise ValueError('LightDock 尚未通过官方示例与模型导出验收')
        params=sampling_parameters({**payload, **({'swarm_count':1,'seed':324324,'replicates':1} if mode=='OFFICIAL_EXAMPLE' else {})})
        steps=params['steps']
        if mode == 'OFFICIAL_EXAMPLE':
            if steps != 100: raise ValueError('官方示例固定为 100 步')
            folder = self.runtime_root/installation['example_directory']
            rec, lig = folder/'2UUY_rec.pdb', folder/'2UUY_lig.pdb'
            for file in (rec, lig):
                if digest(file.read_bytes()) != installation['example_sha256'][file.name]: raise ValueError('官方示例文件校验失败')
            inputs = {'receptor': {'label': '2UUY 官方 receptor'}, 'candidate': {'label': '2UUY 官方 ligand'}}
        else:
            if payload.get('acknowledge_exploratory') is not True:
                raise ValueError('请确认这是探索性结构计算，不能据评分推断抗菌活性')
            receptor, rec = checked_input(self.root, payload.get('receptor_input_id'), 'receptor')
            candidate, lig = checked_input(self.root, payload.get('candidate_input_id'), 'candidate')
            inputs = {'receptor': receptor, 'candidate': candidate}
        rec_ca, lig_ca = pdb_ca(rec.read_bytes()), pdb_ca(lig.read_bytes())
        work = self.root/'results/ppi_runs'/uid('ppi')
        work.mkdir(parents=True)
        for file, name in ((rec, 'receptor.pdb'), (lig, 'ligand.pdb')): shutil.copyfile(file, work/name)
        ident = work.name
        write_new(work/'sampling.json',json.dumps({**params,'official':mode=='OFFICIAL_EXAMPLE',
          **({'fixed_reference_provenance':payload['fixed_reference_provenance']} if payload.get('fixed_reference_provenance') else {})},indent=2))
        report = {'run_id': ident, 'mode': mode, 'status': 'RUNNING', 'started_at': now(), 'steps': steps,
                  'swarm_indices': [0], 'cpu_cores': 1, 'model_count': 0, 'models': [], 'inputs': inputs,
                  'engine_version': '0.9.4', 'scoring_function': SCORING_FUNCTION, 'parameters':params,'model_selection': 'Official native 0–9' if mode=='OFFICIAL_EXAMPLE' else f"Global top {params['export_global_top']} then up to {params['export_per_swarm']} per sampled swarm; total coordinate cap {params['max_export_models']}; all native scores retained",
                  'scientific_admission':admission,'search_scope':params['search_scope'],'anm_seed':params['anm_seed'],'gso_seed':params['seed'],'starting_points_seed':params['starting_points_seed'],'replicate_group':params['replicate_group'],
                  'sampling_design':params['sampling_design'],'replicate_index':payload.get('replicate_index',1),
                  'replicate_count':payload.get('replicate_count',1),
                  'scope': 'Execution/export validation' if mode == 'OFFICIAL_EXAMPLE' else 'Exploratory sampled-surface PPI',
                  'limitations': ['有限区域采样，需核对实际覆盖范围', '结构评估见独立分析记录；未进行实验验证',
                                 'DFIRE 原始评分不等于结合自由能或抗菌效果', '全长输入保持不变；计算准备会去除氢和末端 OXT 原子',
                                 '不支持膜、RNA、脂质及含辅因子体系的普通入口'],
                  'input_sha256': {'receptor': digest(rec.read_bytes()), 'candidate': digest(lig.read_bytes())}}
        def save_report(): atomic_view(work/'report.json', json.dumps(report, ensure_ascii=False, indent=2))
        save_report(); start = time.monotonic(); process = None
        log = work/'runner.log'
        command = ['C:/Windows/System32/wsl.exe', '-d', DISTRO, '-u', 'ampdock', '--exec', PYTHON,
                   linux_path(self.runtime_root/'tools/lightdock_linux_runner.py'), linux_path(work), str(steps)]
        write_new(work/'launch.json', json.dumps({'argv': command}, indent=2))
        try:
            with log.open('wb') as output:
                process = subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT,
                    creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
                cancellation_time = None
                while process.poll() is None:
                    elapsed = time.monotonic()-start
                    if (cancel and cancel.is_set()) or elapsed > params['timeout_seconds']+900+(params['max_export_models']*300):
                        (work/'cancel.requested').touch(exist_ok=True)
                        if cancellation_time is None: cancellation_time = time.monotonic()
                        if time.monotonic()-cancellation_time > 20:
                            process.terminate(); raise RuntimeError('WSL 未及时响应停止请求，请检查当前任务日志')
                    native = {}
                    try: native = json.loads((work/'progress.json').read_text())
                    except (ValueError, OSError): pass
                    stage = native.get('stage', 'STARTING')
                    if stage.startswith('model_export_'): stage='model_export'
                    label = {'STARTING': '启动计算', 'setup': '准备结构与初始位置', 'simulation': '对接计算',
                             'model_export': '导出真实构象', 'EXPORTED': '校验构象', 'CANCELLED': '已停止', 'FAIL': '失败'}.get(stage, stage)
                    if stage == 'simulation':
                        try:regions=json.loads((work/'sampling_regions.json').read_text())['swarm_indices']
                        except (OSError,ValueError,KeyError):regions=[0]
                        state=[]
                        for swarm in regions:
                            checkpoints=[int(p.stem.split('_')[-1]) for p in (work/f'swarm_{swarm}').glob('gso_*.out') if p.stem.split('_')[-1].isdigit()]
                            state.append(str(swarm)+':'+str(max(checkpoints,default=0))+'/'+str(steps))
                        label+=' · 区域步数 '+', '.join(state)
                    if progress: progress({'seconds': round(elapsed, 1), 'stage': native.get('stage', 'STARTING'),
                        'message': 'LightDock · '+label, 'log_file': str(log.relative_to(self.root)).replace('\\', '/')})
                    time.sleep(.5)
            native = json.loads((work/'progress.json').read_text()) if (work/'progress.json').exists() else {}
            if native.get('stage') == 'CANCELLED': report.update(status='CANCELLED', error='用户已停止任务')
            elif process.returncode != 0 or native.get('stage') != 'EXPORTED':
                raise RuntimeError(native.get('error') or 'WSL/LightDock 执行失败，请查看 runner.log')
            else:
                regions=json.loads((work/'sampling_regions.json').read_text())
                report['swarm_indices']=regions['swarm_indices']
                report['sampling_regions']=regions
                report['score_coverage']=json.loads((work/'score_coverage.json').read_text())
                if params['search_scope']=='ALL_SURFACE' and not report['score_coverage']['all_generated_swarms_executed']:raise ValueError('未执行全部生成swarm，禁止标为全表面')
                report['sampling_provenance']=json.loads((work/'sampling_provenance.json').read_text(encoding='utf-8'))
                raw_scores=[]
                for swarm in report['swarm_indices']:
                    raw_scores.extend({**s,'swarm':swarm} for s in scores((work/f'swarm_{swarm}'/f'gso_{steps}.out').read_text()))
                report['score_count']=len(raw_scores)
                if len(raw_scores)!=len(report['swarm_indices'])*params['glowworms']:raise ValueError('原生终态评分不完整')
                write_new(work/'scores.json',json.dumps(raw_scores,indent=2))
                expected=''.join(p['aa'] for p in rec_ca+lig_ca)
                exported=json.loads((work/'exported_models.json').read_text())
                if not exported:raise ValueError('引擎没有导出真实构象')
                score_map={(s['swarm'],s['pose_index']):s['dfire_score'] for s in raw_scores}
                for row in exported:
                    file=(work/row['file']).resolve()
                    if not file.is_relative_to(work):raise ValueError('导出模型路径异常')
                    raw=file.read_bytes();points=pdb_ca(raw,strict=False)
                    if ''.join(p['aa'] for p in points)!=expected:raise ValueError('导出构象丢失或改变了输入残基')
                    minimum=math.inf;clashes=0
                    for left in points[:len(rec_ca)]:
                        for right in points[len(rec_ca):]:
                            distance=math.dist(left['xyz'],right['xyz']);minimum=min(minimum,distance)
                            if distance<2.5:clashes+=1
                    index=row['native_index'];swarm=row['swarm']
                    report['models'].append({'native_index':index,'swarm':swarm,'pose_id':f's{swarm}-p{index}',
                      'file':file.relative_to(self.root).as_posix(),'sha256':digest(raw),
                      'receptor_residues':len(rec_ca),'candidate_residues':len(lig_ca),
                      'dfire_score':score_map[(swarm,index)],'minimum_ca_distance_angstrom':round(minimum,3),
                      'ca_pairs_below_2_5_angstrom':clashes,'coordinates_and_full_sequences_validated':True})
                report['scoring_provenance']=scoring_provenance(report,json.loads((work/'native_commands.json').read_text()))
                if report['scoring_provenance']['status']!='EXPLICIT' or report['scoring_provenance']['function']!=SCORING_FUNCTION:raise ValueError('实际评分命令与固定评分协议不一致')
                report.update(status='COMPLETED', model_count=len(report['models']), validation='FULL_SEQUENCES_AND_FINITE_COORDINATES')
        except Exception as error: report.update(status='FAIL', error=str(error))
        finally:
            if process is not None and process.poll() is None:
                (work/'cancel.requested').touch(exist_ok=True)
                try: process.wait(timeout=20)
                except subprocess.TimeoutExpired: process.terminate(); process.wait(timeout=5)
            report.update(seconds=round(time.monotonic()-start, 2), ended_at=now(),
                          report_file=str((work/'report.json').relative_to(self.root)).replace('\\', '/'))
            report['files'] = [str(p.relative_to(self.root)).replace('\\', '/') for p in work.iterdir() if p.is_file() and p.suffix in {'.log', '.json'}]
            save_report()
            if report['status'] == 'COMPLETED':
                try: report_bundle(self.root, report)
                except (OSError, ValueError) as error:
                    report['warning'] = '构象已完成；结果包生成失败：'+str(error); save_report()
            audit(self.root, 'lightdock_run', {'run_id': ident, 'mode': mode, 'status': report['status'], 'model_count': report['model_count']})
        if mode == 'OFFICIAL_EXAMPLE' and report['status'] == 'COMPLETED' and self.root == self.runtime_root:
            manifest = self.root/'state/engines/lightdock_wsl.json'
            value = json.loads(manifest.read_text(encoding='utf-8')); value['verified_example_report'] = report['report_file']
            atomic_view(manifest, json.dumps(value, ensure_ascii=False, indent=2))
        return report

    def preview(self, run_id, index, swarm=0):
        report = next((r for r in self.runs() if r['run_id'] == run_id), None)
        if not report or report['status'] != 'COMPLETED': raise ValueError('该运行没有已验收构象')
        model = next((m for m in report['models'] if m['native_index'] == index and m.get('swarm',0)==swarm), None)
        if model is None: raise ValueError('构象不存在')
        file = (self.root/model['file']).resolve()
        if not file.is_relative_to(self.root/'results/ppi_runs') or digest(file.read_bytes()) != model['sha256']:
            raise ValueError('构象校验失败')
        points = pdb_ca(file.read_bytes(), strict=False); split = model['receptor_residues']
        return {'pdb_id': run_id+' · pose '+str(index), 'chains': [
            {'chain_id': '受体', 'points': [p['xyz'] for p in points[:split]], 'sequence_length': split, 'observed_residues': split},
            {'chain_id': '候选', 'points': [p['xyz'] for p in points[split:]], 'sequence_length': len(points)-split, 'observed_residues': len(points)-split}]}
