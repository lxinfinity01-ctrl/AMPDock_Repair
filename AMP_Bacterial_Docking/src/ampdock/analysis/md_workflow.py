"""Reviewable MD/MMGBSA validation plan; topology must be reviewed first."""
import hashlib
from .routing import recommend
from .research_tools import folder, save, checked

def prepare(root,payload):
    plan=recommend(payload,root)
    if len(plan['candidates'])!=1:raise ValueError('每次为一个优选复合物建立MD方案')
    candidate=plan['candidates'][0]
    if candidate['blockers']:raise ValueError('特殊残基、环化、二硫键或序列问题必须先解决拓扑兼容性')
    file=checked(root,payload.get('file'),{'.pdb'})
    from ..science.audits import require_model_eligibility
    eligibility=require_model_eligibility(root,file)
    if not payload.get('forcefield') or not payload.get('topology_reviewed'):raise ValueError('须明确力场并确认拓扑和端基兼容性')
    if not isinstance(payload.get('duration_ns'),(int,float)) or isinstance(payload['duration_ns'],bool) or not 0<payload['duration_ns']<=10000:raise ValueError('请根据采样收敛需要指定模拟时长（ns）')
    group=candidate['length_class'];dest=folder(root,'md_plan')
    value={'status':'PREPARED_NOT_RUN','candidate':candidate,'input':str(file.relative_to(root)),'input_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),
      'forcefield':payload['forcefield'],'duration_ns':payload['duration_ns'],'replicates':'建议独立重复并按收敛性延长，不对所有长度强制统一时长',
      'strategy':{'short':'重点监测肽构象变化、解离、聚类和界面占有率','medium':'监测二级结构、柔性环和界面变化','long':'分结构域对齐，监测界面与域间运动'}[group],
      'gates':['显式确认质子化、端基、二硫键和拓扑','检查水模型/离子/盒尺寸与力场一致性','能量最小化→NVT→NPT及平衡诊断','生产期周期边界处理、受体对齐与收敛检查','确认受体/肽索引、轨迹与拓扑一致性','MM/GBSA窗口和残基分解的统计不确定度'],
      'outputs':{key:None for key in ['RMSD','RMSF','hydrogen_bond_occupancy','dynamic_interface','MMGBSA_delta_g_bind','energy_components','residue_decomposition']},
      'directory':str(dest.relative_to(root)),'limitations':'本入口生成审核方案，不会在缺少验证拓扑或GROMACS环境时自动执行。'}
    (dest/'mmpbsa.in.txt').write_text('&general\n startframe=1, endframe=999999, interval=10,\n/\n&gb\n igb=5, saltcon=0.15,\n/\n&decomp\n idecomp=2, dec_verbose=1,\n/\n')
    (dest/'workflow.md').write_text('# MD + MM/GBSA 审核方案\n\n'+value['strategy']+'\n\n'+'\n'.join(str(i+1)+'. '+gate for i,gate in enumerate(value['gates']))+'\n\n模板必须按体系调整；999999不是已获得轨迹帧数。所有指标当前未运行。\n',encoding='utf-8')
    value['files']=[str(f.relative_to(root)).replace('\\','/') for f in dest.iterdir()]+[str((dest/'report.json').relative_to(root)).replace('\\','/')]
    return save(dest,value)
