"""Concrete isolated preparation handlers; unavailable chemistry never becomes PASS."""
import gzip,json,os,re,time,urllib.request,urllib.parse,importlib.util
from pathlib import Path
from collections import Counter
from ..utils.core import digest,uid,write_new
from ..structures.standardize import diagnose,process,checked_file
from ..structures.cif import parse_cif,category

def fetch(folder,name,url):
    root=folder.resolve().parents[2]
    cache=root/'state/public_preparation_downloads'/(digest(url)+'.json')
    if cache.exists():
        item=json.loads(cache.read_text(encoding='utf-8'))
        if item['url']!=url:raise ValueError('Public source cache URL mismatch')
        return checked_file(root,item['reference'])[0]
    # Reuse already downloaded artifacts from an interrupted task; never rescan inputs.
    for previous in (root/'results/campaign_preparation').glob('task_*/'+name):
        receipt=previous.with_suffix(previous.suffix+'.source.json')
        if receipt.exists():
            item=json.loads(receipt.read_text())
            if item.get('url')==url and item.get('sha256')==digest(previous.read_bytes()):
                write_new(cache,json.dumps({'url':url,'reference':file_ref(root,previous)}));return previous
    file=folder/name
    if file.exists():
        return file
    request=urllib.request.Request(url,headers={'User-Agent':'AMPDock-local-preparation/1.0'})
    with urllib.request.urlopen(request,timeout=25) as response:
        raw=response.read(20*1024*1024+1)
        if len(raw)>20*1024*1024:raise ValueError('Public download exceeds20MiB')
    write_new(file,raw)
    write_new(file.with_suffix(file.suffix+'.source.json'),json.dumps({'url':url,'sha256':digest(raw),'retrieved_epoch':time.time(),'private_sequence_uploaded':False},indent=2))
    write_new(cache,json.dumps({'url':url,'reference':file_ref(root,file)}))
    return file

def file_ref(root,file):
    return {'file':file.resolve().relative_to(root.resolve()).as_posix(),'sha256':digest(file.read_bytes())}

def entity_for(manifest,task):
    return next((x for x in manifest['entities'] if x['id']==task.get('entity_id')),None)

def geometry(root,manifest,task,folder):
    entity=entity_for(manifest,task);row=diagnose(root,entity)
    if row['repair_candidate']:
        request=folder/'geometry_request.json';write_new(request,json.dumps({'entities':[entity],'toolchain':manifest['toolchain']},ensure_ascii=False))
        report=process(root,request,repair=True);row=report['entities'][0]
    errors=[x for x in row['issues'] if x['category'] in ('INPUT','INPUT_GEOMETRY','PROVENANCE')]
    return {'status':'BLOCKED' if errors else 'COMPLETED','outputs':{'diagnosis':row,'selected_structure':row.get('selected_structure'),
        'native_qc':(row.get('repair',{}).get('derivative') or entity.get('derivative') or entity).get('native_qc')},
        'next_action':'需要有证据的新完整模型/构象方案；不重复同一失败修复' if errors else '进入体系状态及方法复核'}

def component_census(root,entity):
    results=[]
    for ref in entity.get('reference_files',[]):
        file,raw=checked_file(root,ref)
        if file.name.endswith('.gz'):raw=gzip.decompress(raw)
        if file.name.endswith(('.cif','.cif.gz','.mmcif')):
            data=parse_cif(raw.decode('utf-8'));atoms=category(data,'_atom_site');polymers=category(data,'_entity_poly')
            molecules=category(data,'_entity');descriptions={x['id']:x.get('pdbx_description','') for x in molecules}
            residue_counts=Counter(a.get('label_comp_id') for a in atoms)
            rows={'reference':ref,'atom_count':len(atoms),'polymer_entities':[dict(x,description=descriptions.get(x['entity_id'],'')) for x in polymers],
                  'component_atom_counts':dict(residue_counts),'assemblies':category(data,'_pdbx_struct_assembly'),
                  'assembly_operators':category(data,'_pdbx_struct_assembly_gen'),
                  'unmodeled_residue_count':len(category(data,'_pdbx_unobs_or_zero_occ_residues')),
                  'all_components_retained_in_source':True}
            # Identify an A-site proposal using native author numbering, not by deleting the ribosome.
            if entity.get('molecular_form')=='RNA_COMPLEX':
                ids={x['entity_id'] for x in polymers if '16s' in descriptions.get(x['entity_id'],'').lower()}
                sites=[a for a in atoms if a.get('label_entity_id') in ids and a.get('auth_seq_id') in ('1492','1493') and a.get('label_atom_id') in ('N9','N1')]
                rows['A_site_annotation_proposal']={'status':'STRUCTURAL_NUMBERING_PROPOSAL_REQUIRES_MAPPING_REVIEW',
                    'source':'16S rRNA entity plus author1492/1493 numbering; complete assembly remains immutable',
                    'atoms':[{k:a.get(k) for k in ('auth_asym_id','auth_seq_id','label_comp_id','label_atom_id','cartn_x','cartn_y','cartn_z')} for a in sites]}
                rows['RNA_noncanonical_residue_names']=sorted({a.get('label_comp_id') for a in atoms if a.get('label_entity_id') in {p['entity_id'] for p in polymers if 'ribonucleotide' in p.get('type','')} and a.get('label_comp_id') not in ('A','C','G','U')})
            results.append(rows)
    return results

def state(root,manifest,task,folder,campaign):
    entity=entity_for(manifest,task);components=set(entity.get('required_components',[]))
    geometry_row=next(x for x in campaign.tasks() if x['task_id']=='geometry:'+entity['id'])
    if not components:
        selected=geometry_row['record'].get('outputs',{}).get('selected_structure')
        return {'status':'COMPLETED','outputs':{'selected_structure':selected,'state':'EXPLORATORY_FIXED_REFERENCE_ONLY',
            'confidence_resolution':'UNVERIFIED','scope':'Full sequence reference conformer hypothesis, not natural oligomer/AMP validation',
            'interface_policy':'Any parentpLDDT<70, unresolved relative domain orientation or known flexible/context-sensitive surface remains REVIEW'},
            'next_action':'按精确结构版本和方法生成独立探索性审查，不自动升级正式科研结论'}
    result={'status':'BLOCKED','outputs':{'required_components':sorted(components),'census':component_census(root,entity)},'next_action':''}
    if 'MEMBRANE' in components and 'LIPID' not in components:
        if entity['id'] not in ('MexB','BamA'):
            result['next_action']='先完成本靶标身份和全长构架核实；不下载或借用其他靶标的取向模型'
            return result
        urls=([('21fo_opm.pdb','https://opm-assets.storage.googleapis.com/pdb/21fo.pdb'),
               ('2v50_opm.pdb','https://opm-assets.storage.googleapis.com/pdb/2v50.pdb')] if entity['id']=='MexB' else
              [('9pxi_opm.pdb','https://opm-assets.storage.googleapis.com/pdb/9pxi.pdb')])
        downloads=[]
        for name,url in urls:
            try:
                file=fetch(folder,name,url);raw=file.read_bytes()
                if not raw.startswith((b'HEADER',b'REMARK',b'TITLE',b'ATOM')):raise ValueError('Not a PDB structure')
                downloads.append({'status':'DOWNLOADED_PENDING_SEQUENCE_AND_ORIENTATION_REVIEW','reference':file_ref(root,file),'url':url})
            except Exception as exc:downloads.append({'status':'UNAVAILABLE','url':url,'reason':str(exc)})
        result['outputs']['orientation_downloads']=downloads
        result['next_action']='核实OPM模板序列/装配映射和膜边界，建立完整受体状态并进行组分感知原生质控；下载成功不等于准入'
    elif 'RNA' in components:
        result['next_action']='复核16S A位点编号映射、tRNA/蛋白占位、修饰核苷酸拓扑和完整70S资源；不采用裸蛋白或裁剪片段替代'
    elif 'LIPID' in components:
        enzymes=[]
        for gene in ('mraY','murG'):
            url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':f'(gene_exact:{gene}) AND (organism_id:208964)','format':'json'})
            try:
                file=fetch(folder,gene+'_PAO1.json',url);data=json.loads(file.read_text());annotations=[]
                for item in data.get('results',[]):
                    annotations.append({'accession':item['primaryAccession'],'catalytic_activity':[c for c in item.get('comments',[]) if c.get('commentType')=='CATALYTIC ACTIVITY']})
                enzymes.append({'reference':file_ref(root,file),'annotations':annotations})
            except Exception as exc:enzymes.append({'gene':gene,'error':str(exc)})
        result['outputs']['PAO1_biosynthesis_records']=enzymes
        result['outputs']['chemical_target']=entity['id']
        result['next_action']='依据PAO1 MraY/MurG的Rhea/ChEBI实体确定DAP型化学结构、完整C55和质子化；再验证三维构象及CNS参数，不能仅凭lipid名称选模型'
    else:
        result['next_action']='先完成必要辅因子状态与配位参数审查'
    return result

def cofactor(root,manifest,task,folder):
    original=root/'docs/full32_campaign_20261103/FrdB_full244_preparation.json'
    data=json.loads(original.read_text());top=Path('/home/ampdock/.venvs/amp-haddock3-2026.10.1/lib/python3.10/site-packages/haddock/cns/toppar')
    matches=[]
    for name in ('cofactors.top','cofactors.param','protein-allhdg5-4.top','protein-allhdg5-4.param'):
        file=top/name
        if file.exists():
            text=file.read_text(errors='replace');residues=re.findall(r'^\s*(?:residue|RESI)\s+(\S+)',text,re.M|re.I)
            matches.append({'file':str(file),'sha256':digest(file.read_bytes()),'cluster_named_residues':[x for x in residues if x.upper() in ('FES','F3S','SF4','CFE','CYF')]})
    return {'status':'BLOCKED','outputs':{'full_candidate_length':data['candidate_length'],'cluster_atoms':data['cluster_atoms'],
        'clusters':data['clusters'],'coordination_distances':data['coordination_distances'],'native_CNS_topology_inspection':matches,
        'original_holo_proposal':file_ref(root,original),'state':'PROVISIONAL_COORDINATES_NOT_VALIDATED_HOLO'},
        'next_action':'为FES/F3S/SF4全部三簇确定氧化态、Cys配位和完整经验证CNS拓扑；CFE/CYF或独立Fe离子支持不等于三簇全部支持'}

def identity(root,manifest,task,folder):
    entity=entity_for(manifest,task)
    url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':'(gene_exact:yejM) AND (organism_id:83333)','format':'json'})
    output={'classification':'UNVERIFIED','PAO1_candidate':'Q9I533/PA0924','scope':'Full-protein orthology required; shared YejM N-domain alone insufficient'}
    try:
        file=fetch(folder,'Ecoli_YejM_reference.json',url);data=json.loads(file.read_text());output['reference']=file_ref(root,file)
        output['reference_candidates']=[{'accession':x['primaryAccession'],'length':x['sequence']['length'],'name':x.get('proteinDescription',{})} for x in data.get('results',[])]
        candidate_file=root/'docs/full32_campaign_20261103/public/Q9I533_uniprot.json';candidate=json.loads(candidate_file.read_text())
        sequence=candidate.get('sequence',{}).get('value','')
        from Bio.Align import PairwiseAligner
        aligner=PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-1;aligner.open_gap_score=-5;aligner.extend_gap_score=-.5
        similarities=[]
        for x in data.get('results',[]):
            other=x['sequence']['value'];alignment=aligner.align(sequence,other)[0];aligned=int(sum(b-a for a,b in alignment.aligned[0]));matches=int(sum(sequence[i]==other[j] for (a,b),(c,d) in zip(*alignment.aligned) for i,j in zip(range(a,b),range(c,d))))
            similarities.append({'reference_accession':x['primaryAccession'],'paired_residues':aligned,'identity_over_paired':matches/aligned if aligned else 0,
                'query_coverage':aligned/len(sequence),'reference_coverage':aligned/len(other),'alignment_method':'Global2/-1,open-5,extend-0.5; not itself orthology evidence'})
        output['full_sequence_alignments']=similarities
    except Exception as exc:output['reference_review_error']=str(exc)
    output['literature_limitation']={'doi':'10.31635/ccschem.024.202404925','organism':'Klebsiella pneumoniae','direct_binding':'NOT_ESTABLISHED_IN_ORIGINAL_ARTICLE','scope':'Does not establish PAO1 YejM identity or direct binding'}
    return {'status':'BLOCKED','outputs':output,'next_action':'结合全长比对、完整域架构和PAO1正交/基因注释独立裁定；证据不足保持UNVERIFIED，不以其他菌种替代'}

def protocol(root,manifest,task,folder):
    definition=manifest['protocols'][task['protocol_id']]
    if definition['engine']=='lightdock_wsl':
        state=root/'docs/phase4_exploratory_20261103/route_A/runs'
        examples=[]
        for pair in manifest['pairs']:
            for native in pair.get('native_pair_ids',[]):
                for file in (state/native).glob('seed_*/report.json'):
                    r=json.loads(file.read_text())
                    if r.get('execution_status')=='COMPLETED' and r.get('all_surface_complete') and r.get('steps')==100 and r.get('glowworms')==200:
                        examples.append(file_ref(root,file))
        return {'status':'COMPLETED' if examples else 'BLOCKED','outputs':{'protocol_validated':bool(examples),'supported_components':['PROTEIN'] if examples else [],
            'completed_actual_research_runs':examples,'scope':'Engine/protocol execution compatibility, not scientific binding validation'},
            'next_action':'按精确输入版本完成科学审查后入队'}
    return {'status':'BLOCKED','outputs':{'protocol_validated':False,'supported_components':[],
        'requested_components':definition['components'],'engine':definition['engine'],
        'native_HADDOCK_present':Path('/home/ampdock/.venvs/amp-haddock3-2026.10.1/bin/haddock3').exists(),
        'scope':'Installed executable is not a validated chemistry/membrane/RNA protocol'},
        'next_action':'先完成本路线实际组分/状态/参数输入，再以完整组分执行拓扑和输出验证；不修改普通蛋白入口以绕过限制'}

def execute_task(campaign,task):
    manifest=campaign.manifest();root=campaign.root
    folder=root/'results/campaign_preparation'/uid('task');folder.mkdir(parents=True)
    campaign.record_task(task['task_id'],'RUNNING',reason='执行独立准备检查')
    handlers={'prepare_geometry':geometry,'prepare_cofactor':cofactor,'prepare_identity':identity,'validate_protocol':protocol}
    try:
        result=state(root,manifest,task,folder,campaign) if task['handler']=='prepare_state' else handlers[task['handler']](root,manifest,task,folder)
    except Exception as exc:
        result={'status':'FAILED','outputs':{},'error':str(exc),'next_action':'检查本任务原生日志/输入，不阻断独立任务'}
    result.update(task_id=task['task_id'],handler=task['handler'],completed_epoch=time.time(),formal_route_B_changed=False)
    try:
        encoded=json.dumps(result,ensure_ascii=False,indent=2)
    except (TypeError,ValueError) as exc:
        result={'task_id':task['task_id'],'status':'FAILED','outputs':{},'error':'Result serialization failed: '+str(exc),
                'next_action':'复用已下载输入修复工程故障；不重跑结构或降低科研门槛','completed_epoch':time.time()}
        encoded=json.dumps(result,ensure_ascii=False,indent=2)
    write_new(folder/'report.json',encoded)
    campaign.record_task(task['task_id'],result['status'],[file_ref(root,folder/'report.json')],result.get('outputs'),
                         result.get('error','独立准备执行记录'),result.get('next_action',''))
    return result
