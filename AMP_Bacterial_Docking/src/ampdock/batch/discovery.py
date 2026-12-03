"""Official structure lookup; search identity is never assumed full coverage."""
import json,urllib.request,urllib.parse,urllib.error,time
from pathlib import Path
from ..utils.core import digest,now
STANDARD=set('ACDEFGHIKLMNPQRSTVWY')

def exact_sequence(expected,actual):return bool(expected) and set(expected)<=STANDARD and expected==actual

def select_prediction(items,sequence):
 good=[x for x in items if exact_sequence(sequence,x.get('uniprotSequence','')) and str(x.get('pdbUrl','')).startswith('https://alphafold.ebi.ac.uk/')]
 if len(good)!=1:raise ValueError('AlphaFold模型序列不完整匹配或版本有歧义')
 return good[0]

def request(url,body=None):
 req=urllib.request.Request(url,data=json.dumps(body).encode() if body else None,headers={'Accept':'application/json','Content-Type':'application/json','User-Agent':'AMPDock/0.3 research'})
 for attempt in range(3):
  try:
   with urllib.request.urlopen(req,timeout=45) as response:return response.read()
  except urllib.error.HTTPError as exc:
   if exc.code==204:return b'{}'
   if exc.code<500 and exc.code!=429:raise
   if attempt==2:raise
  except OSError:
   if attempt==2:raise
  time.sleep(1+attempt)

def sequence_search(sequence,content='experimental'):
 body={'query':{'type':'terminal','service':'sequence','parameters':{'evalue_cutoff':0.001,'identity_cutoff':1.0,'sequence_type':'protein','value':sequence}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':20},'results_content_type':[content]}}
 raw=request('https://search.rcsb.org/rcsbsearch/v2/query',body)
 if not raw.strip():return {'total_count':0,'result_set':[]}
 return json.loads(raw)

def entity(identifier):
 entry,eid=identifier.rsplit('_',1)
 return json.loads(request('https://data.rcsb.org/rest/v1/core/polymer_entity/'+entry+'/'+eid))

def discover_sequence(sequence):
 result={'sequence_sha256':digest(sequence),'length':len(sequence),'experimental':[],'predicted':[],'errors':[],'checked_at':now()}
 if not exact_sequence(sequence,sequence):result['errors'].append('非标准序列需审核');return result
 for content in ['experimental','computational']:
  key='experimental' if content=='experimental' else 'predicted'
  try:
   hits=sequence_search(sequence,content)
   for hit in hits.get('result_set',[]):
    try:
     data=entity(hit['identifier']);actual=data.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','').replace('\n','')
     ids=data.get('rcsb_polymer_entity_container_identifiers',{});refs=ids.get('reference_sequence_identifiers',[])
     result[key].append({'identifier':hit['identifier'],'full_sequence_match':exact_sequence(sequence,actual),'sequence_length':len(actual),'references':refs,'uniprot':ids.get('uniprot_ids',[]),'description':data.get('rcsb_polymer_entity',{}).get('pdbx_description'),'source_organism':data.get('rcsb_entity_source_organism',[]),'metadata':data})
    except Exception as exc:result['errors'].append(hit['identifier']+': '+str(exc))
  except Exception as exc:result['errors'].append(content+': '+str(exc))
 return result

def acquire_prediction(accession,sequence,destination):
 metadata=json.loads(request('https://alphafold.ebi.ac.uk/api/prediction/'+urllib.parse.quote(accession,safe='')));model=select_prediction(metadata,sequence);raw=request(model['pdbUrl'])
 from ..docking.ppi import pdb_ca
 actual=''.join(x['aa'] for x in pdb_ca(raw))
 if not exact_sequence(sequence,actual):raise ValueError('模型坐标残基不完整匹配')
 target=Path(destination);target.mkdir(parents=True,exist_ok=True);file=target/(accession+'_'+digest(raw)[:12]+'.pdb')
 if file.exists() and file.read_bytes()!=raw:raise ValueError('拒绝覆盖结构')
 if not file.exists():file.write_bytes(raw)
 return {'file':str(file),'sha256':digest(raw),'source':model['pdbUrl'],'metadata':model,'sequence':actual,'status':'COORDINATES_VALIDATED'}


def discover_target(target):
 # Name/accession records are candidates only; strain must be resolved from metadata.
 accession=str(target.get('accession') or '').strip()
 if accession:
  data=json.loads(request('https://www.ebi.ac.uk/proteins/api/proteins/'+urllib.parse.quote(accession,safe='')))
  sequence=data['sequence']['sequence'];organisms=[n['value'] for n in data.get('organism',{}).get('names',[])]
  return {'status':'REFERENCE_FOUND','accession':accession,'sequence':sequence,'organisms':organisms,'record':data,'source':'https://www.ebi.ac.uk/proteins/api/proteins/'+accession,'requires_identity_review':not any(str(target.get('organism') or '').casefold() in n.casefold() and str(target.get('strain') or '').casefold() in n.casefold() for n in organisms)}
 query=' AND '.join(x for x in ['organism_name:"'+str(target.get('organism','')).replace('"','')+'"' if target.get('organism') else '', 'gene_exact:'+str(target.get('gene_name','')).replace('"','') if target.get('gene_name') else 'protein_name:"'+str(target.get('target_name','')).replace('"','')+'"'] if x)
 url='https://rest.uniprot.org/uniprotkb/search?format=json&size=10&query='+urllib.parse.quote(query)
 return {'status':'CANDIDATES_REQUIRE_REVIEW','source':url,'matches':json.loads(request(url)).get('results',[])}
