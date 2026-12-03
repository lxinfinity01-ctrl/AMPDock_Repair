"""Strict CIF 1.1 subset for PDBx coordinate files; unsupported syntax fails explicitly."""
import math
import re
from dataclasses import dataclass
from pathlib import Path

@dataclass
class Token:
    value: str
    quoted: bool=False

def tokens(text):
    i=0; length=len(text)
    while i<length:
        if text[i].isspace(): i+=1; continue
        if text[i]=="#":
            end=text.find("\n",i); i=length if end<0 else end+1; continue
        if text[i]==";" and (i==0 or text[i-1]=="\n"):
            start=i+1; end=text.find("\n;",start)
            if end<0: raise ValueError("Unterminated CIF multiline field")
            yield Token(text[start:end],True); i=end+2; continue
        if text[i] in "\"'":
            quote=text[i]; start=i+1; i=start
            while i<length:
                if text[i]==quote and (i+1==length or text[i+1].isspace()): break
                i+=1
            if i==length: raise ValueError("Unterminated CIF quoted field")
            yield Token(text[start:i],True); i+=1; continue
        start=i
        while i<length and not text[i].isspace(): i+=1
        yield Token(text[start:i])

def parse_cif(text):
    ts=list(tokens(text)); data={}; i=0; blocks=0
    def control(token): return not token.quoted and (token.value.startswith("_") or token.value.lower() in {"loop_","stop_","global_"} or token.value.lower().startswith(("data_","save_")))
    while i<len(ts):
        token=ts[i]; value=token.value; lower=value.lower()
        if not token.quoted and lower.startswith("data_"):
            blocks+=1
            if blocks>1: raise ValueError("Multiple CIF data blocks are unsupported for a structure")
            i+=1; continue
        if blocks!=1: raise ValueError("CIF must begin with a data_ block")
        if lower=="loop_" and not token.quoted:
            i+=1; fields=[]
            while i<len(ts) and not ts[i].quoted and ts[i].value.startswith("_"):
                fields.append(ts[i].value.lower()); i+=1
            if not fields: raise ValueError("CIF loop without fields")
            values=[]
            while i<len(ts) and not control(ts[i]): values.append(ts[i].value); i+=1
            if len(values)%len(fields): raise ValueError("Incomplete CIF loop row")
            if len(set(fields))!=len(fields): raise ValueError("Duplicate CIF loop field")
            for k,field in enumerate(fields):
                if field in data: raise ValueError("Repeated CIF item "+field)
                data[field]=values[k::len(fields)]
            if i<len(ts) and ts[i].value.lower()=="stop_": i+=1
            continue
        if value.startswith("_") and not token.quoted:
            if i+1>=len(ts) or control(ts[i+1]): raise ValueError("CIF item missing value: "+value)
            if lower in data: raise ValueError("Repeated CIF item: "+lower)
            data[lower]=[ts[i+1].value]; i+=2; continue
        raise ValueError("Unsupported or unexpected CIF token: "+value[:60])
    if not blocks: raise ValueError("No CIF data block")
    return data

def category(data, prefix):
    names=[k for k in data if k.startswith(prefix+".")]
    count=max((len(data[k]) for k in names),default=0)
    if any(len(data[k])!=count for k in names): raise ValueError("Inconsistent CIF category: "+prefix)
    return [{name.split(".",1)[1]:data[name][i] for name in names} for i in range(count)]

def first(data,key,default=""): return (data.get(key) or [default])[0]

def inspect_cif(text):
    data=parse_cif(text); atoms=category(data,"_atom_site")
    if not atoms: raise ValueError("No atomic coordinates in mmCIF")
    for atom in atoms:
        for axis in ["cartn_x","cartn_y","cartn_z"]:
            if axis not in atom or not math.isfinite(float(atom[axis])): raise ValueError("Invalid or missing atom coordinates")
    entities={r["entity_id"]:r for r in category(data,"_entity_poly")}
    struct_asym=category(data,"_struct_asym"); chains=[]; flags=[]
    for asym in struct_asym:
        entity=entities.get(asym.get("entity_id"))
        if not entity: continue
        label=asym["id"]; chain_atoms=[r for r in atoms if r.get("label_asym_id")==label]
        seq=entity.get("pdbx_seq_one_letter_code_can",entity.get("pdbx_seq_one_letter_code",""))
        seq=re.sub(r"\([^)]*\)","X",seq); seq=re.sub(r"\s+","",seq).upper()
        seq="" if seq in {".","?"} else seq
        positions={int(r["label_seq_id"]) for r in chain_atoms if r.get("label_seq_id","").isdigit()}
        auth=sorted({r.get("auth_asym_id",label) for r in chain_atoms})
        missing=sorted(set(range(1,len(seq)+1))-positions)
        chains.append({"chain_id":label,"auth_chain_ids":",".join(auth),"entity_id":asym["entity_id"],"polymer_type":entity.get("type",""),"sequence":seq,"sequence_length":len(seq),"observed_residues":len(positions),"coordinate_coverage":len(positions)/len(seq) if seq else "","missing_positions":missing})
    proteins=[r for r in chains if r["polymer_type"].startswith("polypeptide")]
    if not proteins: flags.append("NO_PROTEIN_CHAIN")
    if len(chains)>1: flags.append("MULTICHAIN_COMPLEX")
    if any("ribonucleotide" in r["polymer_type"] for r in chains): flags.append("RNA_PRESENT_PRESERVE_COMPONENTS")
    if any(r["missing_positions"] for r in chains): flags.append("MISSING_RESIDUES")
    if any(not r["sequence"] for r in proteins): flags.append("PROTEIN_SEQUENCE_UNAVAILABLE")
    ligands=sorted({r.get("label_comp_id", "?") for r in atoms if r.get("group_pdb")=="HETATM" and r.get("label_comp_id") not in {"HOH","WAT"}})
    if ligands: flags.append("LIGANDS_OR_COFACTORS_PRESENT")
    return {"pdb_id":first(data,"_entry.id"),"chains":chains,"flags":flags,"ligands":ligands,
      "atom_count":len(atoms),"methods":[r.get("method","") for r in category(data,"_exptl")],
      "resolution":first(data,"_refine.ls_d_res_high",first(data,"_em_3d_reconstruction.resolution")),
      "assemblies":category(data,"_pdbx_struct_assembly"),"assembly_components":category(data,"_pdbx_struct_assembly_gen"),
      "unobserved_residues":category(data,"_pdbx_unobs_or_zero_occ_residues"),
      "citations":category(data,"_citation"),"status":"NO_PROTEIN" if not proteins else "NEEDS_REVIEW"}

def align(target, chain, max_cells=4000000):
    """Global Needleman-Wunsch: +2 match, -1 mismatch, -2 gap; no identity gate."""
    a=re.sub(r"\s+","",target).upper(); b=re.sub(r"\s+","",chain).upper()
    if not a or not b: return {"identity":"","coverage":"","alignment_status":"REFERENCE_SEQUENCE_UNAVAILABLE"}
    n,m=len(a),len(b)
    if n*m>max_cells: return {"identity":"","coverage":"","alignment_status":"ALIGNMENT_RESOURCE_LIMIT_NEEDS_REVIEW"}
    trace=[bytearray(m+1) for _ in range(n+1)]; row=[-2*j for j in range(m+1)]
    for j in range(1,m+1): trace[0][j]=2
    for i in range(1,n+1):
        nxt=[-2*i]+[0]*m; trace[i][0]=1
        for j in range(1,m+1):
            values=[row[j-1]+(2 if a[i-1]==b[j-1] else -1),row[j]-2,nxt[j-1]-2]
            best=max(values); nxt[j]=best; trace[i][j]=values.index(best)
        row=nxt
    i,j=n,m; matches=paired=columns=0
    while i or j:
        direction=trace[i][j]; columns+=1
        if direction==0:
            matches+=a[i-1]==b[j-1] and a[i-1] not in "XBZJUO"; paired+=1; i-=1; j-=1
        elif direction==1: i-=1
        else: j-=1
    return {"identity":round(matches/columns,6),"coverage":round(paired/n,6),"alignment_status":"ALIGNED", "alignment_method":"global_NW_match2_mismatch-1_gap-2;identity=matches/alignment_columns;coverage=paired_target_positions/target_length"}
