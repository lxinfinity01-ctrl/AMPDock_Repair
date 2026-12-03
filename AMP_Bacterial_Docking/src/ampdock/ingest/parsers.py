"""Conservative extraction; original strings and locations always retained."""
import csv
import io
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SUPPORTED={".fasta", ".fa", ".faa", ".txt", ".csv", ".tsv", ".xlsx", ".docx", ".md"}
SEQ_KEYS={"sequence", "seq", "sequence_raw", "amino_acid_sequence", "序列", "氨基酸序列"}
ID_KEYS={"id", "name", "candidate_id", "original_id", "名称", "编号"}
AA=set("ACDEFGHIKLMNPQRSTVWYBXZJUO")

def decode(data):
    if data.startswith((b"\xff\xfe",b"\xfe\xff")): return data.decode("utf-16"), "utf-16"
    for encoding in ("utf-8-sig", "gb18030"):
        try: return data.decode(encoding), encoding
        except UnicodeDecodeError: pass
    raise ValueError("Unsupported or corrupt text encoding (UTF-8/UTF-16/GB18030 tried)")

def clean(value):
    return re.sub(r"\s+", "", value).translate(str.maketrans("abcdefghijklmnopqrstuvwxyz","ABCDEFGHIJKLMNOPQRSTUVWXYZ"))

def record(seq, ident, loc, kind="structured", confidence="explicit", **extra):
    return {"sequence_raw":seq, "original_id":ident, "source_location":loc,
      "source_type":kind, "extraction_confidence":confidence, "source_reference":"",
      "claimed_type":"unknown", "identity_annotation":"", **extra}

def error(loc, message, severity="ERROR"): return {"source_location":loc,"message":message,"severity":severity}

def prose_sequence(text):
    seq=clean(text)
    groups=text.split()
    shaped=len(groups)==1 or (len(groups)>1 and all(len(g)==10 for g in groups[:-1]) and 1<=len(groups[-1])<=10)
    return shaped and len(seq)>=10 and text==text.upper() and set(seq)<=AA and len(set(seq))>=5

def parse_lines(lines, strict_fasta=False):
    output, errors=[],[]; active=None
    for loc, value in lines:
        stripped=value.strip()
        if not stripped:
            if active is not None and active["source_type"]!="fasta":
                output.append(active); active=None
            continue
        if stripped.startswith(("#", chr(96)*3, "~~~", ";")): continue
        if stripped.startswith(">"):
            if active is not None: output.append(active)
            active=record("",stripped[1:].strip(),loc,"fasta")
            if not active["original_id"]: errors.append(error(loc,"FASTA header has no ID; generated identity will be used"))
            continue
        if active is not None:
            groups=stripped.split()
            looks_like_residues=(len(groups)==1 and bool(re.fullmatch(r"[A-Za-z0-9*?.()\[\]+_\-]+",stripped))) or (len(groups)>1 and all(len(g)==10 for g in groups[:-1]) and 1<=len(groups[-1])<=10 and set(clean(stripped))<=AA)
            if strict_fasta or looks_like_residues:
                active["sequence_raw"] += ("\n" if active["sequence_raw"] else "") + value
                continue
            output.append(active); active=None
        labelled=re.match(r"^(?:sequence|seq|序列|氨基酸序列)\s*[:：=]\s*(.*)$", stripped,re.I)
        if labelled:
            row=record(labelled[1],"",loc,"extracted","labelled")
            if labelled[1]: output.append(row)
            else: active=row
            continue
        delimiter="\t" if "\t" in value else ("," if "," in value else None)
        if delimiter:
            fields=next(csv.reader([value],delimiter=delimiter))
            if len(fields)==2 and fields[0].strip().lower() not in ID_KEYS:
                if clean(fields[1]) and re.fullmatch(r"[A-Za-z\s*?.()\[\]+_\-0-9]+",fields[1]):
                    output.append(record(fields[1],fields[0].strip(),loc)); continue
        if prose_sequence(stripped): output.append(record(value,"",loc,"extracted","heuristic_needs_review"))
        else: errors.append(error(loc,"Ignored non-sequence text; use FASTA or an explicit sequence: label if intended", "INFO"))
    if active is not None: output.append(active)
    return output,errors

def parse_rows(rows, prefix):
    output,errors=[],[]; rows=list(rows)
    if not rows: return output,[error(prefix,"Empty table")]
    header=[str(c).strip().lower() for c in rows[0][1]]
    seq_indices=[i for i,v in enumerate(header) if v in SEQ_KEYS]
    if not seq_indices: return parse_lines([(f"{prefix}:row:{n}","\t".join(str(c) for c in cells)) for n,cells in rows])
    seq_index=seq_indices[0]; id_index=next((i for i,v in enumerate(header) if v in ID_KEYS),None)
    for n,cells in rows[1:]:
        if not any(str(c).strip() for c in cells): continue
        loc=f"{prefix}:row:{n}"
        if len(cells)!=len(header): errors.append(error(loc,"Table row width differs from header; extra/missing cells retained in source archive", "WARNING"))
        if seq_index>=len(cells): errors.append(error(loc,"Missing sequence column in row")); continue
        def get(index): return str(cells[index]) if index is not None and index<len(cells) else ""
        extra={name:get(header.index(name)) for name in ["source_reference","claimed_type","identity_annotation"] if name in header}
        output.append(record(get(seq_index),get(id_index),loc,**extra))
    return output,errors

def parse_docx(data):
    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(io.BytesIO(data)) as archive: root=ET.fromstring(archive.read("word/document.xml"))
    body=root.find("w:body",ns)
    if body is None: raise ValueError("DOCX has no document body")
    pending=[]; output=[]; errors=[]; para=0; table=0
    def flush():
        rows,issues=parse_lines(pending); output.extend(rows); errors.extend(issues); pending.clear()
    for block in body:
        if block.tag.endswith("}p"):
            para+=1
            text="".join((node.text or "") if node.tag.endswith("}t") else "\t" if node.tag.endswith("}tab") else "\n" if node.tag.endswith(("}br","}cr")) else "" for node in block.iter())
            for i,line in enumerate(text.splitlines() or [text],1): pending.append((f"paragraph:{para}:line:{i}",line))
        elif block.tag.endswith("}tbl"):
            flush(); table+=1; rows=[]
            for row_no,row in enumerate(block.findall("w:tr",ns),1):
                cells=["".join(t.text or "" for t in cell.findall(".//w:t",ns)) for cell in row.findall("w:tc",ns)]
                rows.append((row_no,cells))
            found,issues=parse_rows(rows,f"table:{table}"); output.extend(found); errors.extend(issues)
    flush()
    return output,errors

def xlsx(data):
    ns={"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    relns="http://schemas.openxmlformats.org/officeDocument/2006/relationships"; output,errors=[],[]
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        shared=[]
        if "xl/sharedStrings.xml" in archive.namelist():
            for si in ET.fromstring(archive.read("xl/sharedStrings.xml")).findall("s:si",ns): shared.append("".join(t.text or "" for t in si.findall(".//s:t",ns)))
        relations={r.attrib["Id"]:r.attrib["Target"] for r in ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
        workbook=ET.fromstring(archive.read("xl/workbook.xml"))
        for sheet in workbook.findall("s:sheets/s:sheet",ns):
            target=relations[sheet.attrib["{"+relns+"}id"]]
            filename=target.lstrip("/") if target.startswith("/") else "xl/"+target
            if ".." in Path(filename).parts: raise ValueError("Unsafe XLSX relationship")
            tree=ET.fromstring(archive.read(filename)); rows=[]
            for n,row in enumerate(tree.findall("s:sheetData/s:row",ns),1):
                row_no=int(row.get("r",n)); cells=[]
                for cell in row.findall("s:c",ns):
                    ref=cell.get("r", "A1"); index=0
                    for letter in re.match(r"[A-Z]+",ref)[0]: index=index*26+ord(letter)-64
                    while len(cells)<index: cells.append("")
                    val=cell.find("s:v",ns); text=(val.text or "") if val is not None else ""
                    if cell.find("s:f",ns) is not None:
                        errors.append(error(f"sheet:{sheet.get('name')}:cell:{ref}","Formula cell is not accepted as an authoritative sequence value")); text=""
                    elif cell.get("t")=="s": text=shared[int(text)]
                    elif cell.get("t")=="inlineStr": text="".join(t.text or "" for t in cell.findall(".//s:t",ns))
                    cells[index-1]=text
                rows.append((row_no,cells))
            found,issues=parse_rows(rows,"sheet:"+sheet.get("name", "?")); output+=found; errors+=issues
    return output,errors

def parse(data, suffix):
    suffix=suffix.lower()
    if suffix not in SUPPORTED: raise ValueError("Unsupported file format: "+suffix)
    if suffix==".xlsx":
        rows,errors=xlsx(data); return rows,errors,"OOXML"
    if suffix==".docx":
        rows,errors=parse_docx(data); return rows,errors,"OOXML"
    text,encoding=decode(data)
    if suffix in {".csv",".tsv"}:
        reader=csv.reader(io.StringIO(text,newline=""),delimiter="\t" if suffix==".tsv" else ","); lines=[]
        for row in reader: lines.append((reader.line_num,row))
        rows,errors=parse_rows(lines,"csv" if suffix==".csv" else "tsv")
    else: rows,errors=parse_lines([(f"line:{i}",line) for i,line in enumerate(text.splitlines(),1)], strict_fasta=suffix in {".fa",".faa",".fasta"})
    return rows,errors,encoding
