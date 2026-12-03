"""Official RCSB v2 Search and REST Data APIs, bounded retries and verified caching."""
import base64
import email.utils
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from ..utils.core import audit, atomic_view, database, digest, now, records, settings, snapshot, uid, write_new
from .cif import inspect_cif, align
SEARCH="https://search.rcsb.org/rcsbsearch/v2/query"
DATA="https://data.rcsb.org/rest/v1/core"
DOWNLOAD="https://files.rcsb.org/download"

def pdb_identifier(value):
    value=value.upper()
    if not re.fullmatch(r"(?:[1-9][A-Z0-9]{3}|PDB_[A-Z0-9]{8})",value): raise ValueError("Invalid PDB identifier: "+value)
    return value

def http(method,url,body,timeout):
    request=Request(url,data=body,method=method,headers={"User-Agent":"ampdock/0.1.0 (review-first academic pipeline)","Content-Type":"application/json","Accept":"application/json, text/plain, */*"})
    with urlopen(request,timeout=timeout) as response:
        data=response.read(200*1024*1024+1)
        if len(data)>200*1024*1024: raise ValueError("Response exceeds 200 MiB safety bound; download manually")
        return response.status,dict(response.headers),data

class RCSBClient:
    def __init__(self,root,config=None,transport=http,sleeper=time.sleep,clock=time.monotonic):
        self.root=Path(root); self.config=config or settings(root); self.transport=transport; self.sleep=sleeper; self.clock=clock; self.last=None
    def request(self,url,payload=None,validator=None,force=False):
        if not url.startswith((SEARCH,DATA+"/",DOWNLOAD+"/")): raise ValueError("Only official RCSB endpoints allowed")
        body=None if payload is None else json.dumps(payload,sort_keys=True).encode(); method="GET" if body is None else "POST"
        key=digest([method,url,payload]); cache=self.root/"state/cache"/(key+".json")
        if cache.exists() and not force:
            try:
                saved=json.loads(cache.read_text(encoding="utf-8")); content=base64.b64decode(saved["content"],validate=True)
                age=(datetime.now(timezone.utc)-datetime.fromisoformat(saved["fetched_at"])).total_seconds()
                if digest(content)!=saved["sha256"]: raise ValueError("Cache checksum mismatch")
                if validator: validator(content)
                if age<self.config["rcsb_cache_ttl_hours"]*3600:
                    audit(self.root,"rcsb_cache_hit",{"url":url,"key":key}); return content
            except (ValueError,KeyError,TypeError): audit(self.root,"rcsb_cache_invalid",{"key":key})
        last_error=None
        for attempt in range(self.config["rcsb_retries"]+1):
            if self.last is not None:
                wait=self.config["rcsb_min_interval_seconds"]-(self.clock()-self.last)
                if wait>0: self.sleep(wait)
            self.last=self.clock(); retry_after=None
            try:
                try: status,headers,content=self.transport(method,url,body,self.config["rcsb_timeout_seconds"])
                except HTTPError as error: status,headers,content=error.code,dict(error.headers or {}),error.read()
                if status not in {200,204}:
                    retry_after=headers.get("Retry-After") or headers.get("retry-after")
                    if status!=429 and status<500: raise ValueError("Nonretryable HTTP status "+str(status))
                    raise URLError("HTTP "+str(status))
                if status==204: content=b""
                if validator: validator(content)
                envelope={"url":url,"payload":payload,"fetched_at":now(),"sha256":digest(content),"content":base64.b64encode(content).decode()}
                if cache.exists(): write_new(cache.with_name(key+"_"+uid("history")+".json"),cache.read_bytes())
                atomic_view(cache,json.dumps(envelope,ensure_ascii=False))
                audit(self.root,"rcsb_response",{"url":url,"payload":payload,"status":status,"sha256":digest(content),"attempt":attempt})
                return content
            except (OSError,TimeoutError,URLError,ValueError) as error:
                last_error=error; audit(self.root,"rcsb_error",{"url":url,"attempt":attempt,"error":str(error)})
                if "Nonretryable" in str(error) or attempt>=self.config["rcsb_retries"]: break
                delay=min(10,2**attempt)
                if retry_after:
                    try: delay=max(delay,min(60,float(retry_after)))
                    except ValueError:
                        try: delay=max(delay,min(60,(email.utils.parsedate_to_datetime(retry_after)-datetime.now(timezone.utc)).total_seconds()))
                        except (ValueError,TypeError): pass
                self.sleep(delay)
        raise RuntimeError("RCSB request failed after bounded retries: "+str(last_error))
    def json(self,url,payload=None,allow_list=False):
        def validate(raw):
            if raw and not isinstance(json.loads(raw),(dict,list) if allow_list else dict): raise ValueError("Unexpected JSON response shape")
        raw=self.request(url,payload,validate)
        return json.loads(raw) if raw else {}
    def entry(self,pdb): return self.json(DATA+"/entry/"+pdb_identifier(pdb))
    def entity(self,pdb,entity):
        if not str(entity).isdigit(): raise ValueError("Invalid entity ID")
        return self.json(DATA+"/polymer_entity/"+pdb_identifier(pdb)+"/"+str(entity))
    def accession_reference(self,pdb,entity,accession):
        """Use canonical sequence only when the requested UniProt accession matches exactly."""
        response=self.json(DATA+"/uniprot/"+pdb_identifier(pdb)+"/"+str(entity),allow_list=True)
        items=response if isinstance(response,list) else [response]
        for item in items:
            identifiers=item.get("rcsb_uniprot_container_identifiers",{})
            accessions=set(item.get("rcsb_uniprot_accession",[]))|{item.get("rcsb_id",""),identifiers.get("uniprot_id","")}
            if accession.upper() not in {a.upper() for a in accessions if a}: continue
            sequence=item.get("rcsb_uniprot_protein",{}).get("sequence","")
            if sequence:
                return {"sequence":sequence,"source":"RCSB Data API UniProt canonical sequence; exact accession match", "accession":accession,"sha256":digest(sequence.encode())}
        return {"sequence":"","source":"Requested accession/isoform has no confirmed canonical reference in RCSB; supply target_sequence","accession":accession,"sha256":""}
    def search(self,target):
        text_nodes=[{"type":"terminal","service":"full_text","parameters":{"value":'"'+target["target_name"].replace('"','')+'"'}}]
        if target.get("gene_name"): text_nodes.append({"type":"terminal","service":"full_text","parameters":{"value":target["gene_name"]}})
        node=text_nodes[0] if len(text_nodes)==1 else {"type":"group","logical_operator":"or","nodes":text_nodes}
        filters=[node]
        for field,attribute,operator in [("organism","rcsb_entity_source_organism.ncbi_scientific_name","exact_match"),("accession","rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","exact_match")]:
            if target.get(field): filters.append({"type":"terminal","service":"text","parameters":{"attribute":attribute,"operator":operator,"value":target[field]}})
        query={"query":filters[0] if len(filters)==1 else {"type":"group","logical_operator":"and","nodes":filters},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":self.config["rcsb_max_candidates"]},"results_content_type":["experimental"]}}
        result=self.json(SEARCH,query)
        return result,query
    def download(self,pdb):
        pdb=pdb_identifier(pdb)
        def validate(raw):
            report=inspect_cif(raw.decode("utf-8"))
            if report["pdb_id"].upper()!=pdb: raise ValueError("Downloaded structure identifier mismatch")
        raw=self.request(DOWNLOAD+"/"+pdb+".cif",validator=validate)
        output=self.root/"data/structures/downloaded"/(pdb+"_"+digest(raw)[:16]+".cif")
        status="CACHED" if output.exists() else "DOWNLOADED"
        if output.exists():
            if digest(output.read_bytes())!=digest(raw): raise ValueError("Existing structure is corrupt; retained without overwrite")
        else: write_new(output,raw)
        return {"pdb_id":pdb,"path":str(output),"sha256":digest(raw),"downloaded_at":now(),"download_status":status}

def search_targets(root,client=None,target_ids=None):
    client=client or RCSBClient(root); output=[]; queries=[]; errors=[]
    with database(root) as con: targets=records(con,"targets")
    if target_ids is not None: targets=[r for r in targets if r["target_id"] in target_ids]
    for target in targets:
        tid=target["target_id"]
        if target.get("validation_status")=="INVALID":
            errors.append({"target_id":tid,"status":"INVALID_TARGET","error":target.get("validation_errors","")}); continue
        try:
            result,query=client.search(target)
            queries.append({"target_id":tid,"searched_at":now(),"query":query,"total_count":result.get("total_count",0),"retrieved_count":len(result.get("result_set",[])),"candidate_limit":client.config["rcsb_max_candidates"]})
            if not result.get("result_set"): errors.append({"target_id":tid,"status":"NO_RESULTS","error":"No experimental structure candidates returned"})
            for hit in result.get("result_set",[]):
                pdb=pdb_identifier(hit["identifier"])
                try:
                    entry=client.entry(pdb); ids=entry.get("rcsb_entry_container_identifiers",{}).get("polymer_entity_ids",[])
                    if not ids: errors.append({"target_id":tid,"pdb_id":pdb,"status":"NO_POLYMER_ENTITIES","error":"Entry metadata has no polymer entities"})
                    entry_file=Path(root)/"data/structures/candidates"/(pdb+"_"+digest(entry)[:16]+".json")
                    if not entry_file.exists(): write_new(entry_file,json.dumps(entry,ensure_ascii=False,indent=2))
                    for entity_id in ids:
                        entity=client.entity(pdb,entity_id); poly=entity.get("entity_poly",{}); identifiers=entity.get("rcsb_polymer_entity_container_identifiers",{})
                        sources=[s.get("ncbi_scientific_name","") for s in entity.get("rcsb_entity_source_organism",[])]
                        refs=[r.get("database_accession","") for r in identifiers.get("reference_sequence_identifiers",[])]
                        reference={"sequence":target.get("target_sequence",""),"source":"user target_manifest" if target.get("target_sequence") else "reference unavailable","sha256":digest(target["target_sequence"].encode()) if target.get("target_sequence") else ""}
                        reference_error=""
                        if not reference["sequence"] and target.get("accession"):
                            try: reference=client.accession_reference(pdb,entity_id,target["accession"])
                            except Exception as error: reference_error=str(error)
                        if not identifiers.get("asym_ids"):
                            errors.append({"target_id":tid,"pdb_id":pdb,"status":"NO_CHAIN_METADATA","error":"Polymer entity has no chain IDs"})
                        for chain in identifiers.get("asym_ids",[]):
                            risks=["CANDIDATE_ONLY_NOT_APPROVED"]
                            if not target.get("organism"): risks.append("TARGET_ORGANISM_UNKNOWN")
                            elif target["organism"].casefold() not in [s.casefold() for s in sources]: risks.append("CHAIN_ORGANISM_MISMATCH")
                            if not target.get("strain"): risks.append("TARGET_STRAIN_UNKNOWN")
                            else: risks.append("TARGET_STRAIN_NOT_VERIFIED")
                            if not reference["sequence"]: risks.append("NO_REFERENCE_SEQUENCE")
                            if reference_error: risks.append("REFERENCE_LOOKUP_FAILED")
                            resolution=(entry.get("rcsb_entry_info",{}).get("resolution_combined") or [""])[0]
                            output.append({"candidate_structure_id":pdb+":"+chain,"target_id":tid,"pdb_id":pdb,"chain_id":chain,"auth_chain_ids":",".join(identifiers.get("auth_asym_ids",[])),"entity_id":str(entity_id),"entity_sequence":poly.get("pdbx_seq_one_letter_code_can",""),"reference_sequence":reference["sequence"],"reference_source":reference["source"],"reference_sha256":reference["sha256"],"reference_lookup_error":reference_error,**align(reference["sequence"],poly.get("pdbx_seq_one_letter_code_can","")),"polymer_type":poly.get("type",""),"organisms":";".join(sources),"accessions":";".join(refs),"methods":";".join(e.get("method","") for e in entry.get("exptl",[])),"resolution":resolution,"match_basis":"RCSB experimental name/gene search; optional organism/accession filters; identity unconfirmed","search_score":hit.get("score",""),"metadata_path":str(entry_file),"citations":json.dumps(entry.get("rcsb_primary_citation",{}),ensure_ascii=False),"risk_flags":";".join(risks),"user_selection":"","review_status":"NEEDS_REVIEW"})
                except Exception as error: errors.append({"target_id":tid,"pdb_id":pdb,"status":"METADATA_ERROR","error":str(error)})
        except Exception as error: errors.append({"target_id":tid,"status":"SEARCH_ERROR","error":str(error)})
    def rank(row):
        try: resolution=float(row["resolution"])
        except (TypeError,ValueError): resolution=float("inf")
        return (row["target_id"],"MISMATCH" in row["risk_flags"],resolution,row["pdb_id"],row["chain_id"])
    output.sort(key=rank)
    destination=snapshot(root,"structure_qc",{"structure_candidates.csv":(output,list(output[0]) if output else ["target_id","pdb_id","chain_id","review_status"]),"structure_review_queue.csv":(output,list(output[0]) if output else ["target_id","pdb_id","chain_id","review_status"]),"structure_search_errors.csv":(errors,["target_id","pdb_id","status","error"])})
    write_new(destination/"queries.json",json.dumps(queries,ensure_ascii=False,indent=2))
    audit(root,"structures_search",{"snapshot":str(destination),"candidates":len(output),"errors":len(errors)})
    return {"candidates":len(output),"errors":len(errors),"snapshot":str(destination)}

def download_candidates(root,rows,client=None):
    client=client or RCSBClient(root); output=[]
    for pdb in sorted({row["pdb_id"] for row in rows if row.get("pdb_id")}):
        try: output.append(client.download(pdb))
        except Exception as error: output.append({"pdb_id":pdb,"download_status":"FAIL","error":str(error),"downloaded_at":now()})
    destination=snapshot(root,"structure_qc",{"download_manifest.csv":(output,["pdb_id","path","sha256","download_status","downloaded_at","error"])})
    return {"downloaded":sum(r["download_status"]!="FAIL" for r in output),"failed":sum(r["download_status"]=="FAIL" for r in output),"snapshot":str(destination)}
