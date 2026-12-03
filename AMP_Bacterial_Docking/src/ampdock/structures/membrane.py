"""A declared predicted membrane frame, never an experimental membrane assignment."""
import math
from .standardize import checked_file
from ..analysis.quality import atoms

def helix_consensus_frame(raw, ranges):
    import numpy as np
    ca=[a for a in atoms(raw) if a['name']=='CA']
    if len(ranges)<3:raise ValueError('At least3 independent annotated TM helices are required')
    axes=[];centers=[];halfspans=[];details=[]
    for start,end in ranges:
        group=ca[start-1:end]
        if len(group)!=end-start+1 or len(group)<12:raise ValueError('TM residue mapping incomplete')
        if sum(a['bfactor'] is not None and a['bfactor']>=70 for a in group)/len(group)<.8:raise ValueError('TM frame lacks a high-confidence helical core')
        xyz=np.array([a['xyz'] for a in group]);center=xyz.mean(axis=0);_,_,vectors=np.linalg.svd(xyz-center,full_matrices=False);axis=vectors[0]
        if axes and np.dot(axis,axes[0])<0:axis=-axis
        axes.append(axis);centers.append(center);span=np.ptp((xyz-center)@axis)/2;halfspans.append(span)
        details.append({'start':start,'end':end,'half_axial_span_A':float(span)})
    normal=np.mean(axes,axis=0);normal/=np.linalg.norm(normal)
    if any(abs(np.dot(a,normal))<math.cos(math.radians(30)) for a in axes):raise ValueError('Annotated helices do not support a common membrane normal')
    center=np.mean(centers,axis=0);half=float(np.median(halfspans))
    if not 10<=half<=22:raise ValueError('TM axial span inconsistent with a usable hydrophobic slab')
    reference=np.array([1.,0,0]) if abs(normal[0])<.8 else np.array([0.,1,0])
    x=np.cross(reference,normal);x/=np.linalg.norm(x);y=np.cross(normal,x);rotation=np.vstack([x,y,normal])
    frame={'normal':normal.tolist(),'origin':center.tolist(),'rotation':rotation.tolist(),'half_thickness_A':half,
           'basis':'UniProt-annotated TM helix consensus in a predicted full model','evidence_level':'INFERRED',
           'TM_helices':details,'scope':'Geometric topology proxy; not measured lipid/headgroup coordinates or a validated native membrane state'}
    lines=[]
    for line in raw.decode('ascii').splitlines():
        if line.startswith('ATOM  '):
            xyz=np.array([float(line[i:i+8]) for i in (30,38,46)]);out=rotation@(xyz-center);line=line[:30]+''.join(f'{v:8.3f}' for v in out)+line[54:]
        lines.append(line)
    return ('\n'.join(lines)+'\n').encode('ascii'),frame
