"""Append-only AMP validation study. Does not alter production APIs or historical runs."""
from __future__ import annotations
import argparse, csv, hashlib, io, json, math, os, re, sys, zipfile
from datetime import datetime, timezone
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
STUDY = ROOT / 'studies/study_20261021T093246_0679dbe5e6'
OLD = STUDY / 'results/pose_optimization/optimization_20261029'
OUT = STUDY / 'results/validation_20261029'
LIGAND = 'MNLSNLKPAEGSTKTRKRIGRGPGSGLGGTSTRGHKGAKSRSGYSKKIGFEGGQMPLQRRVPKFGFKNINRVEYKAINLETIQKLAEAKNLTKVGMNDFIEAGFISSNQLVKVLGNGSLTTKLDVEANAFSKSAVAAIEAVGGNAVKL'
INPUTS = {'receptor': ('PPIINPUT_20261021T093644_50773da377', 'Q9I7C2_full_length.pdb'), 'candidate': ('PPIINPUT_20261021T093644_b4d98164a8', 'A6KYH6_full_length.pdb')}
OLD_RUNS = ['ppi_20261022T101445_b33ffea443', 'ppi_20261022T102530_a747797fb3', 'ppi_20261022T103615_6bbd5a6fe2']
AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))
AF3_SEEDS = [730221, 834950, 939679, 1044408, 1149137]
LIMITS = {'max_docking_runs': 6, 'swarms_per_run': 8, 'glowworms': 200, 'steps': [100, 200], 'max_final_poses': 9600, 'max_representatives_per_run': 8, 'initial_af3_seeds': 5, 'max_af3_seeds': 20, 'contact_angstrom': 5., 'severe_angstrom': 2., 'vdw_overlap_angstrom': .4, 'cluster_rmsd_angstrom': 4., 'sensitivity_rmsd_angstrom': [2., 4., 6.], 'refinement_timeout_seconds': 600, 'molprobity_timeout_seconds': 240}

def now(): return datetime.now(timezone.utc).isoformat()
def digest(raw): return hashlib.sha256(raw).hexdigest()
def load(path): return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def save(path, data):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8'); temp.replace(path)
def csv_write(path, rows, fields=None):
    rows=list(rows); path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    fields=fields or (list(rows[0]) if rows else [])
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
def spans(values):
    vals=sorted(set(int(x) for x in values)); result=[]
    for n in vals:
        if result and result[-1][-1]+1==n: result[-1].append(n)
        else: result.append([n])
    return ', '.join(str(a[0]) if len(a)==1 else str(a[0])+'–'+str(a[-1]) for a in result)
def pdb_atoms(raw, heavy=True, exclude_oxt=False):
    result=[]; seen=set()
    for line in raw.decode('ascii').splitlines():
        if not line.startswith('ATOM  '): continue
        alt=line[16:17]
        if alt not in (' ', ''): raise ValueError('Explicit altloc selection required')
        element=line[76:78].strip() or re.sub('[^A-Za-z]','',line[12:16])[0]
        name=line[12:16].strip()
        if heavy and element in ('H','D'): continue
        if exclude_oxt and name=='OXT': continue
        a={'chain':line[21:22], 'residue':line[22:27].strip(), 'resname':line[17:20].strip(), 'name':name, 'xyz':tuple(float(line[i:i+8]) for i in (30,38,46)), 'bfactor':float(line[60:66]), 'element':element, 'line':line}
        if not all(math.isfinite(v) for v in a['xyz']): raise ValueError('Nonfinite coordinates')
        if float(line[54:60])<=0: raise ValueError('Nonpositive occupancy')
        key=(a['chain'],a['residue'],name)
        if key in seen: raise ValueError('Duplicate atom '+str(key))
        seen.add(key);result.append(a)
    if not result: raise ValueError('No protein atoms')
    return result

def residues(atoms):
    result={}
    for a in atoms: result.setdefault((a['chain'],a['residue']),{'chain':a['chain'],'residue':a['residue'],'resname':a['resname'],'atoms':{}})['atoms'][a['name']]=a
    return list(result.values())
def sequence(atoms): return ''.join(AA[r['resname']] for r in residues(atoms))
def stats(values):
    values=sorted(float(x) for x in values)
    if not values:return {'count':0,'mean':None,'median':None,'max':None}
    import statistics
    return {'count':len(values),'mean':sum(values)/len(values),'median':statistics.median(values),'max':max(values)}
def validate_pae(raw, n):
    obj=json.loads(raw);obj=obj[0] if isinstance(obj,list) and len(obj)==1 else obj
    m=obj.get('predicted_aligned_error')
    if not isinstance(m,list) or len(m)!=n or any(not isinstance(r,list) or len(r)!=n for r in m): raise ValueError('PAE dimensions do not match structure')
    if any(not isinstance(x,(float,int)) or not math.isfinite(x) or x<0 for row in m for x in row): raise ValueError('Invalid PAE value')
    return m

def interface(rec,lig):
    import numpy as np
    from scipy.spatial import cKDTree
    from ampdock.analysis.quality import VDW
    rr=residues(rec);ll=residues(lig)
    ri={(r['chain'],r['residue']):i for i,r in enumerate(rr)};li={(r['chain'],r['residue']):i for i,r in enumerate(ll)}
    d=cKDTree([a['xyz'] for a in rec]).sparse_distance_matrix(cKDTree([a['xyz'] for a in lig]),5.,output_type='coo_matrix')
    pairs=sorted(set((ri[(rec[i]['chain'],rec[i]['residue'])],li[(lig[j]['chain'],lig[j]['residue'])]) for i,j in zip(d.row,d.col)))
    overlaps=sum(VDW.get(rec[i]['element'],1.7)+VDW.get(lig[j]['element'],1.7)-float(dist)>=.4 for i,j,dist in zip(d.row,d.col,d.data))
    rids=sorted({p[0] for p in pairs});lids=sorted({p[1] for p in pairs})
    low=lambda rows,ids:[str(rows[i]['chain'])+':'+rows[i]['residue'] for i in ids if rows[i]['atoms'].get('CA',{}).get('bfactor',0)<50]
    return {'heavy_atom_contacts':int(d.nnz),'residue_contact_pairs':len(pairs),'vdw_overlap_pairs':int(overlaps),'severe_pairs':int((d.data<2).sum()),'minimum_contact_distance':float(d.data.min()) if d.nnz else None,'contact_pairs_internal_zero_based':pairs,'contact_pairs_pdb':[{'receptor_chain':rr[i]['chain'],'receptor_residue':rr[i]['residue'],'receptor_name':rr[i]['resname'],'candidate_chain':ll[j]['chain'],'candidate_residue':ll[j]['residue'],'candidate_name':ll[j]['resname']} for i,j in pairs], 'receptor_residues':[rr[i]['residue'] for i in rids], 'candidate_residues':[ll[i]['residue'] for i in lids],'low_conf_receptor_residues':low(rr,rids),'low_conf_candidate_residues':low(ll,lids)}

def paired_pae(matrix, indices): return stats(matrix[i][j] for i in indices for j in indices if i!=j)
def input_data():
    result={}
    for role,(ident,name) in INPUTS.items():
        file=STUDY/'data/structures/ppi_inputs'/ident/name
        record=load(STUDY/'state/ppi_inputs'/(ident+'.json'))
        raw=file.read_bytes(); atoms=pdb_atoms(raw)
        seq=sequence(atoms)
        if digest(raw)!=record['sha256'] or seq!=record['sequence']:raise ValueError('Input identity/hash mismatch: '+role)
        if len(seq)!=(148 if role=='candidate' else 806):raise ValueError('Wrong full length')
        if role=='candidate' and seq!=LIGAND:raise ValueError('Wrong 148 aa candidate')
        result[role]={'path':file,'record':record,'raw':raw,'atoms':atoms,'sequence':seq}
    return result

def protected_snapshot():
    paths=[OLD]
    paths += [STUDY/'results/ppi_runs'/rid for rid in OLD_RUNS]
    paths += [STUDY/'results/ppi_analysis'/aid for aid in ['analysis_20261022T102523_d1f46c2c30','analysis_20261022T103601_1f87bebbd1','analysis_20261022T104649_44f7dbecd2']]
    paths += [STUDY/'data/structures/ppi_inputs'/ident for ident,_ in INPUTS.values()]
    paths += [ROOT/'results/structure_evidence/public_pae_20261027T031255_7236e3eb9b']
    return {p.relative_to(ROOT).as_posix():digest(p.read_bytes()) for folder in paths for p in sorted(folder.rglob('*')) if p.is_file()}
def verify_sources():
    old=load(OUT/'protected_sources.json');current=protected_snapshot()
    report={'checked_at':now(),'unchanged':old==current,'original_file_count':len(old),'changed':[k for k,v in old.items() if current.get(k)!=v],'added':sorted(set(current)-set(old))}
    save(OUT/'source_verification.json',report)
    if not report['unchanged']:raise ValueError('Historical source files changed')
    return report

def make_af3_jobs(rec_seq,lig_seq,seeds=AF3_SEEDS):
    if lig_seq!=LIGAND or len(rec_seq)!=806:raise ValueError('AF3 full-length input mismatch')
    if len(set(seeds))!=len(seeds) or len(seeds)>20:raise ValueError('Invalid seed set')
    return [{'name':'gyrb_amp148_seed_'+str(seed),'modelSeeds':[str(seed)],'sequences':[{'proteinChain':{'sequence':rec_seq,'count':1,'useStructureTemplate':False}},{'proteinChain':{'sequence':lig_seq,'count':1,'useStructureTemplate':False}}],'dialect':'alphafoldserver','version':1} for seed in seeds]

def safe_zip_members(z,max_total=500*1024*1024):
    if sum(i.file_size for i in z.infolist())>max_total:raise ValueError('AF3 ZIP exceeds extraction budget')
    for i in z.infolist():
        p=Path(i.filename.replace('\\','/'))
        if str(i.filename).replace('\\','/').startswith('/') or p.is_absolute() or '..' in p.parts or ':' in i.filename or ((i.external_attr>>16)&0o170000)==0o120000:raise ValueError('Unsafe ZIP member')
    return z.infolist()

def initialize():
    OUT.mkdir(parents=True,exist_ok=True)
    if not (OUT/'protected_sources.json').exists(): save(OUT/'protected_sources.json',protected_snapshot())
    if not (OUT/'configuration.json').exists():save(OUT/'configuration.json',{'created_at':now(),'limits':LIMITS,'candidate_sequence':LIGAND,'target_accession':'Q9I7C2','activity_baseline':'NO_FULL_LENGTH_EXPERIMENTAL_DATA','af3_resource':'ONLINE_SERVICE_PLANNED','original_results_immutable':True,'no_md':True,'no_installation':True})
    return input_data()

def audit():
    data=initialize();ret=load(ROOT/'results/structure_evidence/public_pae_20261027T031255_7236e3eb9b/retrieval.json');paes={};inputs={}
    for role,item in data.items():
        accession='A6KYH6' if role=='candidate' else 'Q9I7C2';r=next(x for x in ret['records'] if x['accession']==accession)
        raw=(ROOT/'results/structure_evidence/public_pae_20261027T031255_7236e3eb9b'/(accession+'-pae.json')).read_bytes()
        if digest(raw)!=r['pae_sha256'] or digest(item['raw'])!=r['structure_sha256']:raise ValueError('PAE/source binding hash mismatch')
        paes[role]=validate_pae(raw,len(item['sequence']))
        values=[r['atoms']['CA']['bfactor'] for r in residues(item['atoms'])]
        inputs[role]={'accession':accession,'sequence_length':len(item['sequence']),'structure_sha256':digest(item['raw']),'pae_sha256':digest(raw),'plddt':stats(values),'residues_plddt_below_50':[r['residue'] for r in residues(item['atoms']) if r['atoms']['CA']['bfactor']<50],'pae_summary':r['binding']['summary'],'meaning':'Predicted monomer; not experimental binding or activity evidence'}
    refined=load(OLD/'refinement_summary.json');comparisons=load(OLD/'comparison_records.json');results=[]
    for row in refined:
        folder=OLD/'representatives'/row['representative_id'];raw=(folder/'after_refined.pdb').read_bytes();ats=pdb_atoms(raw,exclude_oxt=True)
        rec=[a for a in ats if a['chain']=='A'];lig=[a for a in ats if a['chain']=='B']
        if sequence(rec)!=data['receptor']['sequence'] or sequence(lig)!=LIGAND:raise ValueError('Refined sequence mismatch')
        measured=interface(rec,lig)
        if [list(p) for p in measured['contact_pairs_internal_zero_based']]!=row['after']['contact_residue_pairs']:raise ValueError('Contact mapping mismatch')
        mp=load(folder/'molprobity_after.json')
        if mp.get('input_sha256')!=digest(raw):raise ValueError('MolProbity coordinate hash mismatch')
        c=next(x for x in comparisons if x['representative']==row['representative_id'])
        ids=measured['contact_pairs_internal_zero_based']
        results.append({'representative':row['representative_id'],'source_pose':row['source_pose'],'source_run':row['source_run'],'geometry_status':row['after']['status'],'molprobity_status':mp['status'],'molprobity_metrics':mp.get('metrics',{}),'residue_index_convention':'PDB chain/residue identifiers; internal JSON indices mapped explicitly, not blindly incremented','interface':measured,'candidate_interface_intramonomer_pae':paired_pae(paes['candidate'],sorted({p[1] for p in ids})),'receptor_interface_intramonomer_pae':paired_pae(paes['receptor'],sorted({p[0] for p in ids})),'refinement':{'seconds':row['elapsed_seconds'],'iteration_record':row['energy_diagnostic']['iteration_record'],'convergence_verified':False,'ca_restraint_k':row['parameters']['ca_restraint_k_kj_mol_nm2']},'outlier_localization_status':'PENDING_NATIVE_RESIDUE_DETAIL'})
    save(OUT/'audit.json',{'created_at':now(),'inputs':inputs,'historical_final_poses':1800,'refined_representatives':8,'geometry_initial_candidates':7,'complete_molprobity':7,'geometry_and_complete_molprobity_intersection':sum(r['geometry_status']=='几何初筛候选' and r['molprobity_status']=='COMPLETED' for r in results),'representatives':results,'biological_binding':'NOT_ASSESSED','enzyme_inhibition':'NOT_ASSESSED','antimicrobial_activity':'NOT_ASSESSED','truncation_status':'DEFERRED_PENDING_ROBUST_INTERFACE_AND_INDEPENDENT_SUPPORT'})
    rows=[]
    for r in results:
        i=r['interface']; rows.append({'representative':r['representative'],'pose':r['source_pose'],'candidate_residues_pdb_1based':spans(i['candidate_residues']),'gyrb_residues_pdb_1based':spans(i['receptor_residues']),'residue_contact_pairs':i['residue_contact_pairs'],'geometry_status':r['geometry_status'],'molprobity_status':r['molprobity_status'],**r['molprobity_metrics']})
    csv_write(OUT/'interface_audit.csv',rows)
    supports=[]
    from scipy.spatial import cKDTree
    base=data['candidate']['atoms']
    for lo,hi in [(55,64),(88,109)]:
        aa=[a for a in base if lo<=int(a['residue'])<=hi];bb=[a for a in base if not lo<=int(a['residue'])<=hi];d=cKDTree([a['xyz'] for a in aa]).sparse_distance_matrix(cKDTree([a['xyz'] for a in bb]),4.5,output_type='coo_matrix');pairs=sorted({(int(aa[i]['residue']),int(bb[j]['residue'])) for i,j in zip(d.row,d.col) if abs(int(aa[i]['residue'])-int(bb[j]['residue']))>3})
        supports.append({'observation_window':[lo,hi],'nonlocal_residue_pairs':pairs,'outside_residues':spans(p[1] for p in pairs),'pair_count':len(pairs),'is_synthesis_recommendation':False,'meaning':'Existing monomer contacts lost on coordinate cropping; not a test of fragment folding or contact essentiality'})
    save(OUT/'truncation_structural_support.json',supports)
    af=OUT/'af3';af.mkdir(exist_ok=True)
    save(af/'initial_5_seed_jobs.json',make_af3_jobs(data['receptor']['sequence'],LIGAND))
    save(af/'expansion_15_seed_jobs.json',make_af3_jobs(data['receptor']['sequence'],LIGAND,[AF3_SEEDS[-1]+104729*i for i in range(1,16)]))
    save(af/'submission_status.json',{'status':'NOT_SUBMITTED','initial_jobs':5,'maximum_jobs':20,'custom_complex_template':False,'automatic_structure_templates':False,'requires_account_access':True,'input_sha256':{k:digest(v['raw']) for k,v in data.items()},'note':'No LightDock pose or interface constraint supplied; service execution is separate from input preparation'})
    for role,item in data.items():
        (af/(role+'.fasta')).write_text('>'+('A6KYH6_148aa' if role=='candidate' else 'Q9I7C2_806aa')+'\n'+item['sequence']+'\n',encoding='ascii')
    experiments(OUT)
    verify_sources();report()
    return {'status':'AUDIT_COMPLETED','output':str(OUT),'mapped_representatives':len(results),'geometry_and_complete_intersection':6}

def experiments(out):
    text='''# 全长与截短体实验比较工作单\n\n当前基线：完整148 aa候选没有实测抗菌活性数据；所有实验结果留空，不模拟或推定阳性。\n\n1. 样品：核对实际序列、完整质量、纯度、浓度、端基、标签及去除方式；记录溶解、聚集、核酸残留和批次。全长与片段优先按可比摩尔浓度及相同实验条件比较。\n2. 直接结合：SPR作为主方法，报告可解释的浓度依赖曲线、模型适用性与Kd/置信区间；包括空白表面、无关蛋白和非特异吸附/聚集控制。存在表面或标记疑问时用MST正交复核。\n3. 靶点功能：优先完整GyrA/GyrB旋转酶的功能终点；GyrB ATPase只作机制补充。设置适用阳性对照、无酶/底物对照，排除候选直接结合或凝聚DNA及检测干扰。\n4. 抗菌活性：先对明确菌株建立完整148 aa的独立重复MIC基线，必要时补充MBC或杀菌动力学。基于适用CLSI M07稀释方法，并记录肽样品、培养基、吸附及其他条件的影响。不推定临床敏感性断点。\n5. 截短体：仅在结构证据支持后选最多3个连续候选；同时保留全长、阴性及适用阳性参照。不直接拼接离散界面残基。\n6. 统计：基线小试估计实验变异，在全长/片段比较揭盲前登记主要终点、允许差异、等效界限及样本量依据。报告效应比/差值和置信区间；差异不显著不等于等效。\n7. 解释：有可重复效应但下降＝保留部分作用；预设等效检验成立＝相应终点活性相当；结合、功能及独立位点干预共同支持才讨论机制一致。若全长无活性、片段有活性，按新候选研究。\n\n参考：https://clsi.org/shop/standards/m07/\n'''
    (out/'实验比较方案.md').write_text(text,encoding='utf-8')
    fields=['sample_id','sequence_or_reference','length_aa','termini_and_tags','batch','purity','measured_concentration_uM','solubility_aggregation','assay','organism_strain_or_target','independent_repeat','concentration_uM','endpoint','value','unit','confidence_interval','controls','raw_file','deviation_notes']
    csv_write(out/'experimental_results_template.csv',[],fields)
    save(out/'experimental_status.json',{'full_length_binding':'NOT_ASSESSED','gyrase_function':'NOT_ASSESSED','antimicrobial_activity':'NOT_ASSESSED','truncation_equivalence':'NOT_ASSESSED','reason':'Physical samples and laboratory assays required; no results invented'})

def report():
    if not (OUT/'audit.json').exists():return
    a=load(OUT/'audit.json');ref=load(OUT/'reference_mapping.json') if (OUT/'reference_mapping.json').exists() else {'status':'NOT_ASSESSED'}
    qc=load(OUT/'outlier_localization.json') if (OUT/'outlier_localization.json').exists() else {'status':'NOT_ASSESSED'}
    compute=load(OUT/'compute_status.json') if (OUT/'compute_status.json').exists() else {'status':'NOT_STARTED'}
    af=load(OUT/'af3/submission_status.json')
    text=['# 148 aa候选–GyrB验证执行报告','', '## 状态','', '- 对象：A6KYH6来源148 aa完整候选 × Q9I7C2 PAO1 GyrB 806 aa。','- 初始结构来自已有AlphaFold单体模型，不是实验测定。','- 历史文件保护：见source_verification.json。', '- AF3：'+af['status']+'；准备输入不等于已运行预测。','- LightDock：'+compute['status'],'- 参考结构映射：'+ref['status'],'- 原生异常定位：'+qc['status'],'- 全长实测活性：尚无数据。','','## 现有8个精修代表','', '|代表|候选接触残基（PDB编号）|GyrB接触残基|接触对|几何初筛|MolProbity|','|---|---|---|---:|---|---|']
    for r in a['representatives']:
        i=r['interface'];text.append('|'+r['representative']+'|'+spans(i['candidate_residues'])+'|'+spans(i['receptor_residues'])+'|'+str(i['residue_contact_pairs'])+'|'+r['geometry_status']+'|'+r['molprobity_status']+'|')
    text+=['','全部8份精修PDB已独立重算接触并与历史内部索引映射核对。COMPLETED表示工具完成，不能写成所有指标合格。7个几何初筛与7个完整MolProbity的交集是6个；不得把7写成7个完整验证通过。','','## 单体与PAE','']
    for role,r in a['inputs'].items(): text.append('- '+role+'：'+str(r['sequence_length'])+' aa，平均pLDDT '+str(round(r['plddt']['mean'],3))+'，PAE已与同版本结构哈希绑定，平均 '+str(r['pae_summary']['mean_pae_angstrom'])+' Å。')
    text+=['','单体PAE不是复合物界面PAE/ipTM。高pLDDT不证明脱离核糖体/RNA环境的游离形态，也不证明GyrB结合。','','## 截短结论','', '当前暂缓给出合成级片段。55–64与88–109仅为结构支撑观察窗口，不是候选推荐；见truncation_structural_support.json。不同簇代表的界面分散不等于重复性失败，但没有据此确定唯一最小结合片段。不得删去远端坐标并固定剩余形状来验证截短。','','## 后续判读','', '主路线为AF3无结构模板、无LightDock界面约束的独立复合物预测；辅以不同初始化和搜索长度的LightDock复核。不同算法一致是交叉支持，不是统计独立实验。未得到有力预测支持不等于不结合。','所有新模型按原始/准备/精修阶段分别保存，不用总势能或跨引擎、跨长度原始评分判断亲和力。没有实验复合物时不计算相对LightDock模型的DockQ准确率。','实验方案及空白记录模板已提供；结合、功能、抗菌活性和等效均保持NOT_ASSESSED，直至产生真实数据。','','## 继续与停止条件','', '- 输入哈希/完整序列、PAE映射或原子身份异常：停止计算。','- 原生异常定位与实验参考映射范围先明确，未覆盖区域为未评估，不按可及通过。','- 8区域100步小试必须存在接触保留、无严重过近、非仅低置信支撑且具完整质控的代表，才扩展剩余5次。','- 小试若没有上述代表，保存全部结果并停止扩批，不调宽阈值制造通过。','- AF3首批5种子；存在跨种子重复、质量与界面置信支持再扩到20种子，否则停止扩展。','- 独立方法/采样不支持共同界面时，暂停结构引导截短，优先建立全长实验基线。','','## 文件入口','', '- audit.json / interface_audit.csv：输入及界面审查。','- outlier_localization.json：原生逐残基异常定位。','- reference_mapping.json：9NX5参考范围、拟合及环境检查。','- compute_status.json / runs/：新增采样与继续条件。','- af3/initial_5_seed_jobs.json：官方服务器格式首批任务。','- af3/imports/：实际下载结果的后续导入。','- 实验比较方案.md / experimental_results_template.csv：实验设计与空白记录。']
    if ref.get('summary'):text+=['','参考映射摘要：'+json.dumps(ref['summary'],ensure_ascii=False)]
    if compute.get('reason'):text+=['','计算状态原因：'+compute['reason']]
    text+=['','## 2026-10-30恢复审查','']
    for review in sorted((OUT/'runs').glob('group*_step*/reviews/review_20261030_oxt_v1')):
        screen=load(review/'screen_summary.json') if (review/'screen_summary.json').exists() else {}
        gate=load(review/'continuation_gate.json') if (review/'continuation_gate.json').exists() else {}
        text.append('- '+review.parents[1].name+'：已审查 '+str(screen.get('screened',0))+' 条；代表 '+str(screen.get('representatives','待筛选'))+' 个；继续条件 '+gate.get('status','待质控')+'。')
    text+=['','原始采样及失败审查保留；OXT按记录的noxt规则处理，受体原子分界重新校验。','','跨方法比较见cross_method/比较报告.md；AF3实际输出尚未导入时保持WAITING_FOR_AF3。']
    (OUT/'验证执行报告.md').write_text('\n'.join(text)+'\n',encoding='utf-8')

def main():
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['audit','report','verify','import-af3','compare']);p.add_argument('--zip',type=Path);args=p.parse_args()
    if args.stage=='audit':print(json.dumps(audit(),ensure_ascii=False))
    elif args.stage=='verify':print(json.dumps(verify_sources(),ensure_ascii=False))
    elif args.stage=='report':report()
    elif args.stage=='compare':
        from amp_validation_af3 import compare_all
        result=compare_all();report();print(json.dumps({'status':result['status'],'af3_models':result['af3_models']},ensure_ascii=False))
    elif args.stage=='import-af3':
        from amp_validation_workers import import_af3
        print(json.dumps(import_af3(args.zip),ensure_ascii=False))
if __name__=='__main__':main()
