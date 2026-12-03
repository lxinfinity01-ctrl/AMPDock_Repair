"""Read the shipped TSV and JSON artifacts without modifying their contents."""

import csv
import json
import math
import re
from pathlib import Path

PAIR_TABLE = "manifest/pairs.tsv"
TASK_TABLE = "manifest/docking_tasklist_batchA_20261123.tsv"
SCORE_TABLE = "prodigy_final_scores.tsv"
ARTIFACTS = {
    "pose": "final_consensus_pose.pdb",
    "qc": "qc_summary.json",
    "stats": "qc_stats.json",
}


def table(root, relative):
    path = root / relative
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def safe_file(root, path):
    file = (root / path).resolve()
    return file if file.is_relative_to(root.resolve()) and file.is_file() else None


def numeric(value):
    try:
        number = float(value)
    except (ValueError, TypeError):
        return None
    return number if math.isfinite(number) else None


def score_rows(root):
    scores = {r["pose_path"].replace("\\", "/"): r for r in table(root, SCORE_TABLE) if r.get("pose_path")}
    records = []
    for folder in sorted(root.glob("haddock_runs/xval_*/consensus_top3")):
        relative = folder.relative_to(root)
        files = {name: safe_file(root, relative / file) for name, file in ARTIFACTS.items()}
        pose = (relative / ARTIFACTS["pose"]).as_posix()
        score = scores.get(pose, {})
        if not files["pose"]:
            continue
        qc = {}
        if files["qc"]:
            try:
                qc = json.loads(files["qc"].read_text(encoding="utf-8-sig"))
            except (OSError, ValueError):
                pass
        match = re.fullmatch(r"xval_(\d+)(aa)?(.+)_seed(\d+)", folder.parent.name)
        pair = f"{match[1]}aa_{match[3]}" if match else folder.parent.name
        seed = int(match[4]) if match else None
        delta_g = numeric(score.get("prodigy_dG_kcal_mol"))
        records.append({
            "id": folder.parent.name,
            "pair": qc.get("complex") or pair,
            "seed": qc.get("seed", seed),
            "delta_g": delta_g,
            "score_failed": score.get("prodigy_dG_kcal_mol") == "FAIL",
            "kd": numeric(score.get("pred_KD_M")),
            "contacts": numeric(score.get("intermolecular_contacts")),
            "jaccard": numeric(qc.get("final_post_refine_jaccard")),
            "verdict": qc.get("verdict"),
            **{name: path.relative_to(root.resolve()).as_posix() if path else None
               for name, path in files.items()},
        })
    return sorted(records, key=lambda row: (row["delta_g"] is None, row["delta_g"], row["pair"]))


def dashboard(root):
    return {
        "results": score_rows(root),
        "pairs": [{key: row.get(key, "") for key in
                   ("pair_id", "candidate", "aa", "target", "preparation", "admission", "execution", "closeout")}
                  for row in table(root, PAIR_TABLE)],
        "tasks": [{key: row.get(key, "") for key in
                   ("pair_id", "amp", "protein", "sample", "strand", "species")}
                  for row in table(root, TASK_TABLE)],
    }


def structure_points(file: Path):
    """Return the first model's C-alpha and phosphorus atoms for preview."""
    chains = {}
    with file.open(encoding="ascii", errors="replace") as stream:
        for line in stream:
            if line.startswith("ENDMDL"):
                break
            if line[:6] not in ("ATOM  ", "HETATM") or line[16:17] not in (" ", "A"):
                continue
            if line[12:16].strip() not in {"CA", "P"}:
                continue
            try:
                point = [float(line[i:i + 8]) for i in (30, 38, 46)]
            except ValueError:
                continue
            if all(math.isfinite(x) for x in point):
                chains.setdefault(line[21].strip() or "?", []).append(point)
    total = sum(map(len, chains.values()))
    if total > 12000:
        stride = math.ceil(total / 12000)
        chains = {chain: points[::stride] for chain, points in chains.items()}
    return {"chains": chains, "total": total}
