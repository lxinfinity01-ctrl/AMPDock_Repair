"""Guided registration. Catalog entries are suggestions, never verified identities."""
from ..utils.core import TARGET_FIELDS, audit, csv_text, database, records, uid, write_new
from ..targets.registry import validate

TARGET_CATALOG = [
    {"key":"gyra","target_name":"DNA gyrase subunit A (GyrA)","label":"GyrA","gene_name":"gyrA","target_class":"PROTEIN","hint":"蛋白质 · 菌种适用性待核对"},
    {"key":"gyrb","target_name":"DNA gyrase subunit B (GyrB)","label":"GyrB","gene_name":"gyrB","target_class":"PROTEIN","hint":"蛋白质 · 菌种适用性待核对"},
    {"key":"ribosome","target_name":"70S ribosome A site","label":"70S 核糖体 A 位点","gene_name":"","target_class":"RNA_PROTEIN_COMPLEX","hint":"含 RNA · 需要单独方案"},
    {"key":"mexb","target_name":"MexB","label":"MexB","gene_name":"mexB","target_class":"PROTEIN","hint":"蛋白质 · 菌种适用性待核对"},
    {"key":"yejm","target_name":"YejM","label":"YejM","gene_name":"yejM","target_class":"PROTEIN","hint":"蛋白质 · 菌种适用性待核对"},
    {"key":"bama","target_name":"BamA","label":"BamA","gene_name":"bamA","target_class":"PROTEIN","hint":"蛋白质 · 菌种适用性待核对"},
    {"key":"lipid_i","target_name":"Lipid I","label":"Lipid I","gene_name":"","target_class":"LIPID","hint":"脂质 · 需要单独方案"},
    {"key":"lipid_ii","target_name":"Lipid II","label":"Lipid II","gene_name":"","target_class":"LIPID","hint":"脂质 · 需要单独方案"},
]

def _text(value, label, required=False):
    if not isinstance(value,str): raise ValueError(label+"格式无效")
    value=value.strip()
    if (required and not value) or len(value)>200 or any(ord(c)<32 for c in value):
        raise ValueError("请填写"+label+"，长度不超过 200 字且不能包含换行")
    return value

def register_targets(root, payload):
    organism=_text(payload.get("organism",""),"目标物种",True)
    strain=_text(payload.get("strain",""),"菌株")
    adopt=payload.get("adopt_unassigned",False)
    if type(adopt) is not bool: raise ValueError("补充已有记录的选项必须为布尔值")
    keys=payload.get("target_keys")
    catalog={r["key"]:r for r in TARGET_CATALOG}
    if not isinstance(keys,list) or not keys or len(keys)>len(catalog) or any(not isinstance(k,str) or k not in catalog for k in keys):
        raise ValueError("请从列表选择至少一个靶点；其他靶点可在完整登记表中添加")
    if len(set(keys))!=len(keys): raise ValueError("同一靶点不能重复选择")
    with database(root) as con: existing=records(con,"targets")
    new=[]; updates=[]; skipped=[]
    for key in keys:
        item=catalog[key]
        matches=[r for r in existing if r.get("organism","").casefold()==organism.casefold()
            and r.get("strain","").casefold()==strain.casefold()
            and (r.get("target_name","").casefold()==item["target_name"].casefold()
                or (item["gene_name"] and r.get("gene_name","").casefold()==item["gene_name"].casefold()))]
        if matches:
            skipped.extend(r["target_id"] for r in matches); continue
        if adopt:
            unassigned=[r for r in existing if not r.get("organism")
                and (not r.get("strain") or r["strain"].casefold()==strain.casefold())
                and (r.get("target_name","").casefold()==item["target_name"].casefold()
                    or (item["gene_name"] and r.get("gene_name","").casefold()==item["gene_name"].casefold()))]
            if len(unassigned)>1:
                raise ValueError(item["label"]+"有多条未填写物种的记录，请在完整登记页逐条确认")
            if unassigned:
                row={k:unassigned[0].get(k,"") for k in TARGET_FIELDS}
                row.update(organism=organism,strain=strain,selected_structure_id="",chain_ids="")
                updates.append(row); continue
        new.append({"target_name":item["target_name"],"organism":organism,"strain":strain,
            "gene_name":item["gene_name"],"target_class":item["target_class"],"site_evidence_level":"UNKNOWN",
            "evidence_source":"用户在引导准备中选择的候选名称，非已验证的直接结合证据",
            "notes":"名称来自候选清单；须核对所选菌种、菌株、靶点身份、结构及位点。未自动批准结构或推断抗菌活性。"})
    result={"new_targets":len(new),"updated_targets":len(updates),"existing_targets":len(set(skipped)),"organism":organism,"strain":strain}
    if new or updates:
        source=write_new(root/"data/raw/incoming"/uid("guided_targets")/"targets.csv",csv_text(new+updates,TARGET_FIELDS))
        result["validation"]=validate(root,source)
    audit(root,"guided_targets_registered",result)
    return result

def searchable_targets(targets):
    return [r for r in targets if r.get("organism") and r.get("target_class") in {"PROTEIN","PROTEIN_COMPLEX"}
        and r.get("validation_status")!="INVALID"]
