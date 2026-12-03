"""Append-only expansion and bounded refinement of the three AMP LightDock runs.

Run using the existing LightDock Python for --stage screen, and the isolated
QC Python for --stage refine. No production API, scoring rule or input is changed.
"""
from __future__ import annotations
import argparse,csv,hashlib,io,json,math,os,shutil,subprocess,sys,time,zipfile
from pathlib import Path
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENMM_CPU_THREADS='2')
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
STUDY=ROOT/'studies/study_20261021T093246_0679dbe5e6'
OUT=STUDY/'results/pose_optimization/optimization_20261029'
RUNS=[('ppi_20261022T101445_b33ffea443','analysis_20261022T102523_d1f46c2c30'),('ppi_20261022T102530_a747797fb3','analysis_20261022T103601_1f87bebbd1'),('ppi_20261022T103615_6bbd5a6fe2','analysis_20261022T104649_44f7dbecd2')]
CONTROL=('ppi_20261022T102530_a747797fb3','s3-p132')
PARAMETERS={'contact_angstrom':5.0,'vdw_overlap_angstrom':0.4,'severe_distance_angstrom':2.0,'cluster_rmsd_angstrom':4.0,'max_representatives':8,'batch_size':50,'ph':7.0,'forcefield':['amber14-all.xml','implicit/gbn2.xml'],'ca_restraint_k_kj_mol_nm2':1000.0,'minimization_max_iterations':500,'minimization_tolerance_kj_mol_nm':10.0,'pose_timeout_seconds':600,'cpu_threads':2,'nonbonded_method':'CutoffNonPeriodic','nonbonded_cutoff_nm':2.0,'minimization_wall_budget_seconds':120,'bond_constraints':None}
def now():
 from datetime import datetime,timezone
 return datetime.now(timezone.utc).isoformat()
def sha(raw):return hashlib.sha256(raw).hexdigest()
def save(file,obj):
 file=Path(file);file.parent.mkdir(parents=True,exist_ok=True)
 temp=file.with_suffix(file.suffix+'.tmp');temp.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8');temp.replace(file)
def table(file,rows):
 if not rows:return
 with Path(file).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),extrasaction='ignore');w.writeheader();w.writerows(rows)
def progress(stage,**values):
 obj={'stage':stage,'time':now(),**values};save(OUT/'progress.json',obj);print(json.dumps(obj,ensure_ascii=False),flush=True)
def source_snapshot():
 result={}
 for rid,aid in RUNS:
  for directory in [STUDY/'results/ppi_runs'/rid,STUDY/'results/ppi_analysis'/aid]:
   for f in sorted(directory.rglob('*')):
    if f.is_file():result[f.relative_to(STUDY).as_posix()]=sha(f.read_bytes())
 return result
def original_sources_unchanged():
 initial=json.loads((OUT/'source_hashes_before.json').read_text());current=source_snapshot()
 result={'checked_at':now(),'file_count':len(initial),'unchanged':initial==current,'changed':[k for k,v in initial.items() if current.get(k)!=v],'added':sorted(set(current)-set(initial))}
 save(OUT/'source_verification.json',result)
 if not result['unchanged']:raise ValueError('Original source files changed')
 return result
def scientific_status(row):
 if row['severe_pairs'] or not row['heavy_atom_contacts']:return '暂不采用'
 if row['vdw_overlap_pairs'] or row['low_conf_interface_residues'] or row['backbone_outliers'] or row['missing_heavy_atoms'] or row['ca_chain_breaks'] or row['internal_nonlocal_pairs_below_2']:return '需复核'
 return '几何初筛候选'
def fast_interface(rec,lig):
 import numpy as np
 from scipy.spatial import cKDTree
 from ampdock.analysis.quality import VDW
 rxyz=np.array([a['xyz'] for a in rec]);lxyz=np.array([a['xyz'] for a in lig])
 d=cKDTree(rxyz).sparse_distance_matrix(cKDTree(lxyz),5.,output_type='coo_matrix')
 rr={};ll={}
 ri=np.array([rr.setdefault((a['chain'],a['residue']),len(rr)) for a in rec]);li=np.array([ll.setdefault((a['chain'],a['residue']),len(ll)) for a in lig])
 v1=np.array([VDW.get(a['element'],1.7) for a in rec]);v2=np.array([VDW.get(a['element'],1.7) for a in lig])
 overlap=v1[d.row]+v2[d.col]-d.data>=0.4
 severe=d.data<2.
 rset=set(ri[d.row].tolist());lset=set(li[d.col].tolist())
 lowr={ri[i] for i,a in enumerate(rec) if a['name']=='CA' and a['bfactor'] is not None and a['bfactor']<50}
 lowl={li[i] for i,a in enumerate(lig) if a['name']=='CA' and a['bfactor'] is not None and a['bfactor']<50}
 return {'heavy_atom_contacts':int(d.nnz),'residue_contact_pairs':int(len(np.unique(ri[d.row]*len(ll)+li[d.col]))),'vdw_overlap_pairs':int(overlap.sum()),'severe_pairs':int(severe.sum()),'minimum_contact_distance':round(float(d.data.min()),3) if d.nnz else None,'low_conf_interface_residues':len(rset&lowr)+len(lset&lowl),'low_conf_receptor_residues':sorted(str(k[0])+':'+str(k[1]) for k,i in rr.items() if i in rset&lowr),'low_conf_candidate_residues':sorted(str(k[0])+':'+str(k[1]) for k,i in ll.items() if i in lset&lowl),'contact_residue_pairs':sorted(set((int(ri[i]),int(li[j])) for i,j in zip(d.row,d.col)))}
def fast_internal(data):
 import numpy as np
 from scipy.spatial import cKDTree
 from ampdock.analysis.quality import SIDE
 groups={}
 for i,a in enumerate(data):groups.setdefault((a['chain'],a['residue']),{})[a['name']]=i
 coords=np.array([a['xyz'] for a in data]);bad=0;missing=0;breaks=0;bonds=0;previous=None;outlier_details=[]
 def bond(i,j,lo,hi,label):
  nonlocal bad,bonds
  if i is None or j is None:return
  bonds+=1;d=float(np.linalg.norm(coords[i]-coords[j]));failure=not lo<=d<=hi
  bad+=failure
  if failure and len(outlier_details)<30:outlier_details.append({'bond':label,'left':data[i]['residue']+':'+data[i]['name'],'right':data[j]['residue']+':'+data[j]['name'],'distance':round(d,3)})
 for key,group in groups.items():
  res=data[next(iter(group.values()))]['resname'];missing+=len(set(('N CA C O '+SIDE[res]).split())-set(group))
  for f,l,lo,hi in [('N','CA',1.2,1.7),('CA','C',1.2,1.8),('C','O',1.0,1.5)]:bond(group.get(f),group.get(l),lo,hi,f+'-'+l)
  if previous and previous[0][0]==key[0]:
   bond(previous[1].get('C'),group.get('N'),1.1,1.6,'peptide C-N')
   if 'CA' in group and 'CA' in previous[1]:
    distance=float(np.linalg.norm(coords[group['CA']]-coords[previous[1]['CA']]));breaks+=not 2.5<=distance<=4.5
  previous=(key,group)
 resindex={k:i for i,k in enumerate(groups)};ids=np.array([resindex[(a['chain'],a['residue'])] for a in data]);chains=np.array([a['chain'] for a in data])
 pairs=cKDTree(coords).query_pairs(2.,output_type='ndarray');count=0
 if pairs.size:
  ii,jj=pairs.T;distance=np.linalg.norm(coords[ii]-coords[jj],axis=1);nonlocal_mask=~((chains[ii]==chains[jj])&(np.abs(ids[ii]-ids[jj])<=1));count=int(((distance<2.)&nonlocal_mask).sum())
 return {'backbone_outliers':int(bad),'backbone_bonds_checked':bonds,'missing_heavy_atoms':missing,'ca_chain_breaks':int(breaks),'internal_nonlocal_pairs_below_2':count,'backbone_outlier_examples':outlier_details,'residue_count':len(groups)}
def evaluate(raw,nr,expected=None):
 from ampdock.analysis.quality import atoms,signature
 data=atoms(raw)
 if expected is not None and signature(data)!=expected:raise ValueError('Exported heavy atom identity/order mismatch')
 rec,lig=data[:nr],data[nr:]
 if any(a['element'] in ('H','D') for a in data):raise ValueError('Unexpected hydrogen in heavy-atom source')
 a,b=fast_internal(rec),fast_internal(lig);metrics=fast_interface(rec,lig)
 for key in ['backbone_outliers','backbone_bonds_checked','missing_heavy_atoms','ca_chain_breaks','internal_nonlocal_pairs_below_2']:metrics[key]=a[key]+b[key]
 metrics['receptor_backbone_outliers']=a['backbone_outliers'];metrics['candidate_backbone_outliers']=b['backbone_outliers']
 metrics['backbone_outlier_examples']={'receptor':a['backbone_outlier_examples'],'candidate':b['backbone_outlier_examples']}
 metrics['receptor_residues']=a['residue_count'];metrics['candidate_residues']=b['residue_count']
 return metrics,rec,lig

def load_pose(row):
 with zipfile.ZipFile(OUT/row['coordinate_archive']) as z:raw=z.read(row['archive_member'])
 if sha(raw)!=row['coordinate_sha256']:raise ValueError('Archived pose SHA256 mismatch')
 return raw
def ca_arrays(raw,nr):
 import numpy as np
 from ampdock.analysis.quality import atoms
 data=atoms(raw)
 return np.array([a['xyz'] for a in data[:nr] if a['name']=='CA']),np.array([a['xyz'] for a in data[nr:] if a['name']=='CA'])
def aligned_ligand_rmsd(a,b):
 import numpy as np
 r1,l1=a;r2,l2=b;c1=r1.mean(0);c2=r2.mean(0);u,_,vt=np.linalg.svd((r1-c1).T@(r2-c2));rot=u@vt
 if np.linalg.det(rot)<0:u[:,-1]*=-1;rot=u@vt
 return float(np.sqrt(np.mean(np.sum(((l1-c1)@rot+c2-l2)**2,axis=1))))
def quality_order(r):return (r['low_conf_interface_residues'],r['vdw_overlap_pairs'],-r['dfire_score'],r['run_id'],r['pose_id'])
def select_representatives(rows):
 eligible=sorted([r for r in rows if r['heavy_atom_contacts']>0 and r['severe_pairs']==0],key=quality_order)
 clusters=[];cache={}
 for row in eligible:
  key=(row['run_id'],row['pose_id']);coords=ca_arrays(load_pose(row),row['receptor_heavy_atoms']);cache[key]=coords
  matches=[(aligned_ligand_rmsd(coords,c['coords']),i) for i,c in enumerate(clusters)]
  matches=[m for m in matches if m[0]<=4.]
  if matches:distance,index=min(matches)
  else:index=len(clusters);distance=0.;clusters.append({'coords':coords,'leader':row,'members':[]})
  row['expanded_cluster']=index+1;row['rmsd_to_cluster_leader']=round(distance,4);clusters[index]['members'].append(key)
 selected=[c['leader'] for c in clusters[:7]]
 control=next((r for r in eligible if (r['run_id'],r['pose_id'])==CONTROL),None)
 if control and control not in selected:selected.append(control)
 elif len(clusters)>7:selected.append(clusters[7]['leader'])
 for i,row in enumerate(selected):
  folder=OUT/'representatives'/('rep_'+str(i+1).zfill(2));folder.mkdir(parents=True,exist_ok=True)
  raw=load_pose(row);(folder/'original_lightdock.pdb').write_bytes(raw)
  row['representative_id']=folder.name;row['is_control']=(row['run_id'],row['pose_id'])==CONTROL
  save(folder/'source.json',row)
 save(OUT/'representatives.json',selected)
 save(OUT/'expanded_clusters.json',[{'cluster':i+1,'leader':[c['leader']['run_id'],c['leader']['pose_id']],'size':len(c['members']),'members':c['members']} for i,c in enumerate(clusters)])
 return selected,len(clusters),len(eligible)

def screen():
 import numpy as np
 from ampdock.analysis.quality import atoms,prepared,signature,interface,supplementary_geometry
 from ampdock.analysis.service import checked_run
 OUT.mkdir(parents=True,exist_ok=True)
 if (OUT/'screen_summary.json').exists():
  progress('SCREEN_ALREADY_COMPLETED');original_sources_unchanged();return
 if not (OUT/'source_hashes_before.json').exists():save(OUT/'source_hashes_before.json',source_snapshot())
 save(OUT/'parameters.json',PARAMETERS)
 rows=[];verification=[];source_checks=[]
 for rid,aid in RUNS:
  source,report,_=checked_run(STUDY,rid);a=json.loads((STUDY/'results/ppi_analysis'/aid/'analysis.json').read_text())
  old={m['pose_id']:m for m in a['models']};work=OUT/'reconstruction'/rid;work.mkdir(parents=True,exist_ok=True)
  for name in ['receptor.pdb','ligand.pdb','lightdock_receptor.pdb','lightdock_ligand.pdb','lightdock_rec.nm.npy','lightdock_lig.nm.npy','setup.json']:
   dest=work/name;raw=(source/name).read_bytes()
   if dest.exists() and dest.read_bytes()!=raw:raise ValueError('Staged input differs')
   if not dest.exists():dest.write_bytes(raw)
  rec=prepared(atoms((work/'lightdock_receptor.pdb').read_bytes()));lig=prepared(atoms((work/'lightdock_ligand.pdb').read_bytes()));nr=len(rec);expected=signature(rec+lig)
  if len({x['residue'] for x in rec})!=806 or len({x['residue'] for x in lig})!=148:raise ValueError('Unexpected sequence lengths')
  source_checks.append({'run_id':rid,'receptor':fast_internal(rec),'candidate':fast_internal(lig)})
  ranked=json.loads((source/'scores.json').read_text());ranked.sort(key=lambda r:(-r['dfire_score'],r.get('swarm',0),r['pose_index']));rankmap={(r.get('swarm',0),r['pose_index']):i+1 for i,r in enumerate(ranked)}
  for swarm in report['swarm_indices']:
   native=(source/f'swarm_{swarm}'/f"gso_{report['steps']}.out").read_text();lines=[l for l in native.splitlines() if l.startswith('(')]
   if len(lines)!=200:raise ValueError('Expected exactly 200 final-step poses per region')
   for start in range(0,len(lines),50):
    folder=work/f'swarm_{swarm}'/f'batch_{start:03d}';folder.mkdir(parents=True,exist_ok=True);archive=folder/'coordinates.zip';record=folder/'metrics.json'
    if record.exists() and archive.exists():rows.extend(json.loads(record.read_text()));verification.extend(json.loads((folder/'verification.json').read_text()));progress('SCREEN_RESUMED',poses=len(rows));continue
    selection=folder/'selected.out';selection.write_text('\n'.join(lines[start:start+50])+'\n')
    command=['/opt/ampdock-lightdock/bin/lgd_generate_conformations.py',str(work/'receptor.pdb'),str(work/'ligand.pdb'),str(selection),'50','--setup',str(work/'setup.json')]
    with (folder/'export.log').open('w') as log:result=subprocess.run(command,cwd=folder,stdout=log,stderr=subprocess.STDOUT,timeout=300)
    if result.returncode:raise RuntimeError('Official conformer exporter failed: '+str(folder/'export.log'))
    batch=[];checks=[]
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
     for i,line in enumerate(lines[start:start+50]):
      file=folder/f'lightdock_{i}.pdb'
      if not file.exists():raise ValueError('Exporter omitted an expected pose')
      raw=file.read_bytes();metrics,rc,lc=evaluate(raw,nr,expected)
      pose=f's{swarm}-p{start+i}';row={'run_id':rid,'pose_id':pose,'swarm':swarm,'native_index':start+i,'rank':rankmap[(swarm,start+i)],'dfire_score':float(line.split(')',1)[1].split()[-1]),'receptor_heavy_atoms':nr,'coordinate_sha256':sha(raw),'coordinate_archive':archive.relative_to(OUT).as_posix(),'archive_member':file.name,'previously_screened':pose in old,**metrics}
      row['status']=scientific_status(row)
      if pose in old:
       original=old[pose];reference=(STUDY/original['file']).read_bytes();p=np.array([x['xyz'] for x in atoms(reference)]);q=np.array([x['xyz'] for x in rc+lc]);delta=float(np.max(np.abs(p-q)))
       geom=original['interface'];same=all([geom['heavy_atom_contacts']==metrics['heavy_atom_contacts'],geom['residue_contact_count']==metrics['residue_contact_pairs'],geom['vdw_overlap_pairs']==metrics['vdw_overlap_pairs'],geom['severe_pairs_below_2_angstrom']==metrics['severe_pairs']])
       if delta!=0 or not same:raise ValueError('Reconstruction or geometry disagrees with historical export: '+pose)
       checks.append({'run_id':rid,'pose_id':pose,'max_coordinate_difference_angstrom':delta,'interface_counts_match':same})
       if len(checks)==1:
        for partner,fast in [(rc,fast_internal(rc)),(lc,fast_internal(lc))]:
         slow=supplementary_geometry(partner)
         if fast['backbone_outliers']!=slow['backbone_bond_outlier_count'] or fast['internal_nonlocal_pairs_below_2']!=slow['nonlocal_pairs_below_2_angstrom']:raise ValueError('Internal diagnostic implementation disagreement')
      z.writestr(file.name,raw);batch.append(row)
    for i in range(len(batch)):(folder/f'lightdock_{i}.pdb').unlink()
    save(record,batch);save(folder/'verification.json',checks);rows.extend(batch);verification.extend(checks)
    progress('SCREENING',poses=len(rows),expected=1800,run_id=rid,swarm=swarm)
 if len(rows)!=1800 or len({(r['run_id'],r['pose_id']) for r in rows})!=1800:raise ValueError('Incomplete or duplicated screening')
 if len(verification)!=166:raise ValueError('Not all 166 prior exports verified')
 save(OUT/'all_pose_metrics.json',rows);save(OUT/'reconstruction_verification.json',verification);save(OUT/'source_internal_checks.json',source_checks)
 selected,nclusters,eligible=select_representatives(rows)
 save(OUT/'all_pose_metrics.json',rows)
 fields=['run_id','pose_id','rank','dfire_score','previously_screened','status','heavy_atom_contacts','residue_contact_pairs','vdw_overlap_pairs','severe_pairs','minimum_contact_distance','low_conf_interface_residues','backbone_outliers','ca_chain_breaks','missing_heavy_atoms','internal_nonlocal_pairs_below_2']
 table(OUT/'all_pose_screening.csv',[{k:r[k] for k in fields} for r in rows])
 summary={'completed_at':now(),'screened':len(rows),'previously_screened':166,'newly_screened':len(rows)-166,'severe_overlap':sum(r['severe_pairs']>0 for r in rows),'no_contact':sum(r['heavy_atom_contacts']==0 for r in rows),'no_severe_with_contact':eligible,'zero_vdw_with_contact':sum(r['vdw_overlap_pairs']==0 and r['heavy_atom_contacts']>0 for r in rows),'conservative_geometry_candidates':sum(r['status']=='几何初筛候选' for r in rows),'review':sum(r['status']=='需复核' for r in rows),'clusters_among_nonsevere':nclusters,'selected_representatives':len(selected),'reconstruction_matches':len(verification),'max_verified_coordinate_difference_angstrom':max(v['max_coordinate_difference_angstrom'] for v in verification),'scope':'All 1800 existing final-step poses from the same three locally sampled regions; no new docking','limitations':['Diagnostic internal geometry is not complete stereochemistry','Original prediction confidence is retained; minimization cannot improve pLDDT','Historical scoring default remains unverified, not a binding energy']}
 save(OUT/'screen_summary.json',summary);original_sources_unchanged();progress('SCREEN_COMPLETED',**summary)

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--stage',choices=['screen','refine','report','selftest'],required=True);args=parser.parse_args()
 if args.stage=='screen':screen()
 elif args.stage=='refine':
  from amp_refine_pose import refine_all
  refine_all()
 elif args.stage=='report':
  from amp_refine_pose import write_report
  write_report()
 elif args.stage=='selftest':
  import unittest
  suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'),pattern='test_pose_optimization.py');result=unittest.TextTestRunner(verbosity=2).run(suite);sys.exit(not result.wasSuccessful())
if __name__=='__main__':main()
