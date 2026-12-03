"""Geometric screens without affinity or activity prediction."""
import math
from collections import defaultdict
from itertools import product
from ..docking.ppi import AA

SIDE = {
 'ALA':'CB','ARG':'CB CG CD NE CZ NH1 NH2','ASN':'CB CG OD1 ND2','ASP':'CB CG OD1 OD2',
 'CYS':'CB SG','GLN':'CB CG CD OE1 NE2','GLU':'CB CG CD OE1 OE2','GLY':'',
 'HIS':'CB CG ND1 CD2 CE1 NE2','ILE':'CB CG1 CG2 CD1','LEU':'CB CG CD1 CD2',
 'LYS':'CB CG CD CE NZ','MET':'CB CG SD CE','PHE':'CB CG CD1 CD2 CE1 CE2 CZ',
 'PRO':'CB CG CD','SER':'CB OG','THR':'CB OG1 CG2','TRP':'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2',
 'TYR':'CB CG CD1 CD2 CE1 CE2 CZ OH','VAL':'CB CG1 CG2'}
VDW = {'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80}
OFFSETS = list(product((-1,0,1), repeat=3))

def atoms(raw):
    """Keep file order; molecule identity must not depend on chain IDs."""
    result=[]
    for line in raw.decode('ascii').splitlines():
        if not line.startswith('ATOM  '): continue
        if len(line)<54: raise ValueError('PDB 原子行不完整')
        name=line[12:16].strip(); res=line[17:20].strip()
        element=line[76:78].strip().upper() if len(line)>=78 else ''
        if not element: element=name.lstrip('0123456789')[:1].upper()
        xyz=[float(line[i:i+8]) for i in (30,38,46)]
        if not all(math.isfinite(v) for v in xyz): raise ValueError('非有限坐标')
        if res not in AA: raise ValueError('非标准蛋白残基')
        result.append({'name':name,'resname':res,'chain':line[21:22].strip() or '_',
          'residue':line[22:27].strip(),'xyz':xyz,'element':element,
          'bfactor':float(line[60:66]) if len(line)>=66 and line[60:66].strip() else None,'line':line})
    if not result: raise ValueError('无蛋白原子')
    return result

def signature(data):
    return [(a['resname'],a['residue'],a['name']) for a in data]

def prepared(data):
    return [a for a in data if a['element'] not in {'H','D'} and a['name']!='OXT']

def split_model(raw, receptor, ligand):
    data=atoms(raw); nr=len(receptor)
    if len(data)!=nr+len(ligand) or signature(data[:nr])!=signature(receptor) or signature(data[nr:])!=signature(ligand):
        raise ValueError('导出原子数量、顺序或身份与制备输入不一致')
    return data[:nr],data[nr:]

def ca(data):
    return [a['xyz'] for a in data if a['name']=='CA']

def residue_key(a):
    return a['chain']+':'+a['resname']+a['residue']

def input_quality(raw, predicted=False):
    data=atoms(raw); residues={}
    for a in data: residues.setdefault((a['chain'],a['residue']),[]).append(a)
    missing=[]
    for key,group in residues.items():
        expected=set(('N CA C O '+SIDE[group[0]['resname']]).split())
        absent=sorted(expected-{a['name'] for a in group})
        if absent: missing.append({'residue':residue_key(group[0]),'atoms':absent})
    breaks=[]; previous=None
    for group in residues.values():
        current={a['name']:a for a in group}
        if 'CA' not in current: raise ValueError('残基缺少 Cα')
        if previous and previous['CA']['chain']==current['CA']['chain']:
            distance=math.dist(previous['CA']['xyz'],current['CA']['xyz'])
            if distance>4.5 or distance<2.5:
                breaks.append({'left':residue_key(previous['CA']),'right':residue_key(current['CA']),'ca_distance':round(distance,3)})
        previous=current
    confidence=[a['bfactor'] for a in data if a['name']=='CA']
    invalid=any(v is not None and (not math.isfinite(v) or not 0<=v<=100) for v in confidence)
    confidence_status=('NOT_ASSESSED' if not predicted else 'INVALID' if invalid else
                       'NOT_ASSESSED' if not confidence or any(v is None for v in confidence) else 'ASSESSED')
    use_confidence=confidence_status=='ASSESSED'
    return {'residues':len(residues),'heavy_atoms':len(prepared(data)),
      'missing_heavy_atoms':missing,'ca_chain_breaks':breaks,
      'plddt_status':confidence_status,
      'confidence_interpretation':'pLDDT from source metadata/declaration, finite 0–100 C-alpha values' if use_confidence else
          'pLDDT invalid or missing; not interpreted as confidence' if predicted else 'B-factor not interpreted as confidence',
      'mean_plddt':round(sum(confidence)/len(confidence),2) if use_confidence else None,
      'residues_plddt_below_50':[residue_key(a) for a in data if use_confidence and a['name']=='CA' and a['bfactor'] is not None and a['bfactor']<50],
      'residues_plddt_below_70':[residue_key(a) for a in data if use_confidence and a['name']=='CA' and a['bfactor'] is not None and a['bfactor']<70],
      'scope':'重原子完整性、相邻 Cα 距离与已声明预测结构置信度；未进行立体化学精修'}

def interface(receptor, ligand, contact=5.0, overlap=0.4):
    """Cross-molecule heavy atoms; VdW overlap is not MolProbity clashscore."""
    receptor=[a for a in receptor if a['element'] not in {'H','D'}]
    ligand=[a for a in ligand if a['element'] not in {'H','D'}]
    grid=defaultdict(list)
    for a in receptor: grid[tuple(math.floor(x/contact) for x in a['xyz'])].append(a)
    pairs={}; clashes=[]; clash_count=0; severe=0; contacts=0; minimum=math.inf; rr=set();lr=set()
    for b in ligand:
        cell=tuple(math.floor(x/contact) for x in b['xyz'])
        for off in OFFSETS:
            for a in grid.get(tuple(cell[i]+off[i] for i in range(3)),()):
                d=math.dist(a['xyz'],b['xyz'])
                if d>contact: continue
                contacts+=1; minimum=min(minimum,d)
                ar,br=residue_key(a),residue_key(b); rr.add(ar);lr.add(br)
                key=(ar,br)
                if key not in pairs or d<pairs[key]['distance']:
                    pairs[key]={'receptor':ar,'candidate':br,'distance':round(d,3),
                      'receptor_atom':a['name'],'candidate_atom':b['name'],'start':a['xyz'],'end':b['xyz']}
                delta=VDW.get(a['element'],1.7)+VDW.get(b['element'],1.7)-d
                if delta>=overlap:
                    clash_count+=1
                    if d<2.0: severe+=1
                    if len(clashes)<100: clashes.append({'receptor':ar+':'+a['name'],'candidate':br+':'+b['name'],
                       'distance':round(d,3),'overlap':round(delta,3),'start':a['xyz'],'end':b['xyz']})
    return {'contact_cutoff_angstrom':contact,'vdw_overlap_cutoff_angstrom':overlap,
      'heavy_atom_contacts':contacts,'residue_contact_count':len(pairs),
      'minimum_contact_distance':round(minimum,3) if math.isfinite(minimum) else None,
      'vdw_overlap_pairs':clash_count,'severe_pairs_below_2_angstrom':severe,
      'receptor_residues':sorted(rr),'candidate_residues':sorted(lr),
      'contacts':sorted(pairs.values(),key=lambda p:(p['distance'],p['receptor'],p['candidate'])),
      'clashes':clashes,'clash_details_truncated':clash_count>len(clashes),
      'screen':'SEVERE_OVERLAP' if severe else ('VDW_OVERLAP_REVIEW' if clash_count else ('CONTACT_REVIEW' if contacts else 'NO_CONTACT')),
      'limitations':'重原子范德华球重叠筛查；未加氢，未进行氢键角度、静电、溶剂化、埋藏面积或亲和力计算。'}

def fit_transform(moving, reference):
    """Horn least squares via Jacobi eigenvectors of a symmetric 4x4 matrix."""
    if len(moving)!=len(reference) or len(moving)<3: raise ValueError('对齐至少需要三个对应 Cα')
    cm=[sum(p[i] for p in moving)/len(moving) for i in range(3)]
    cr=[sum(p[i] for p in reference)/len(reference) for i in range(3)]
    s=[[sum((p[i]-cm[i])*(q[j]-cr[j]) for p,q in zip(moving,reference)) for j in range(3)] for i in range(3)]
    xx,xy,xz=s[0];yx,yy,yz=s[1];zx,zy,zz=s[2]
    n=[[xx+yy+zz,yz-zy,zx-xz,xy-yx],
       [yz-zy,xx-yy-zz,xy+yx,zx+xz],
       [zx-xz,xy+yx,-xx+yy-zz,yz+zy],
       [xy-yx,zx+xz,yz+zy,-xx-yy+zz]]
    v=[[float(i==j) for j in range(4)] for i in range(4)]
    for _ in range(80):
        i,j=max(((i,j) for i in range(4) for j in range(i+1,4)),key=lambda ij:abs(n[ij[0]][ij[1]]))
        if abs(n[i][j])<1e-12: break
        theta=.5*math.atan2(2*n[i][j],n[j][j]-n[i][i]); c=math.cos(theta);ss=math.sin(theta)
        for k in range(4):
            ni,nj=n[k][i],n[k][j];n[k][i]=c*ni-ss*nj;n[k][j]=ss*ni+c*nj
        for k in range(4):
            ni,nj=n[i][k],n[j][k];n[i][k]=c*ni-ss*nj;n[j][k]=ss*ni+c*nj
        for k in range(4):
            vi,vj=v[k][i],v[k][j];v[k][i]=c*vi-ss*vj;v[k][j]=ss*vi+c*vj
    col=max(range(4),key=lambda i:n[i][i]);w,x,y,z=[v[i][col] for i in range(4)]
    rotation=[[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],
              [2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],
              [2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]]
    def transform(p): return [sum(rotation[i][j]*(p[j]-cm[j]) for j in range(3))+cr[i] for i in range(3)]
    return transform

def rmsd(a,b):
    if not a or len(a)!=len(b): raise ValueError('RMSD 原子对应不一致')
    return math.sqrt(sum(sum((x-y)**2 for x,y in zip(p,q)) for p,q in zip(a,b))/len(a))

def pose_distance(rec_a,lig_a,rec_b,lig_b):
    transform=fit_transform(rec_a,rec_b)
    return rmsd([transform(p) for p in lig_a],lig_b)


def supplementary_geometry(data):
    """Bounded heavy-atom internal checks; never complete stereochemical validation.

    Nonlocal pairs omit same and adjacent chain residues (bond topology is unknown).
    They are diagnostic close approaches, not a chemical clashscore.
    """
    groups={}
    for atom in data:
        groups.setdefault((atom['chain'],atom['residue']),[]).append(atom)
    index={key:i for i,key in enumerate(groups)}
    outliers=[];checked=0;previous=None
    def bond(a,b,low,high,label):
        nonlocal checked
        if a is None or b is None:return
        checked+=1;distance=math.dist(a['xyz'],b['xyz'])
        if not low<=distance<=high:
            outliers.append({'left':residue_key(a)+':'+a['name'],'right':residue_key(b)+':'+b['name'],
                'bond':label,'distance_angstrom':round(distance,3),'screen_range_angstrom':[low,high]})
    for key,group in groups.items():
        byname={a['name']:a for a in group}
        for first,last,low,high in [('N','CA',1.2,1.7),('CA','C',1.2,1.8),('C','O',1.0,1.5)]:
            bond(byname.get(first),byname.get(last),low,high,first+'-'+last)
        if previous and previous[0][0]==key[0]:
            bond(previous[1].get('C'),byname.get('N'),1.1,1.6,'peptide C-N (file-adjacent residues)')
        previous=(key,byname)
    grid=defaultdict(list);count=0;details=[]
    heavy=[a for a in data if a['element'] not in {'H','D'}]
    for atom in heavy:
        cell=tuple(math.floor(x/2.) for x in atom['xyz'])
        ai=index[(atom['chain'],atom['residue'])]
        for off in OFFSETS:
            for other,oi in grid.get(tuple(cell[k]+off[k] for k in range(3)),()):
                if atom['chain']==other['chain'] and abs(ai-oi)<=1:continue
                distance=math.dist(atom['xyz'],other['xyz'])
                if distance<2.:
                    count+=1
                    if len(details)<50:details.append({'left':residue_key(other)+':'+other['name'],
                        'right':residue_key(atom)+':'+atom['name'],'distance_angstrom':round(distance,3)})
        grid[cell].append((atom,ai))
    return {'status':'SUPPLEMENTARY_SCREEN','heavy_atoms':len(heavy),'backbone_bonds_checked':checked,
        'backbone_bond_outlier_count':len(outliers),'backbone_bond_outliers':outliers[:100],
        'backbone_details_truncated':len(outliers)>100,
        'nonlocal_pairs_below_2_angstrom':count,'nonlocal_close_approaches':details,
        'close_approach_details_truncated':count>len(details),
        'complete_stereochemistry':{'status':'NOT_ASSESSED','reason':'No hydrogen optimization, Ramachandran, rotamers or full chemical topology validation.'},
        'limitations':'Broad diagnostic bond ranges and nonadjacent-residue heavy-atom distances; covalent exceptions and chain breaks need review. Not MolProbity or a calibrated clashscore.'}
