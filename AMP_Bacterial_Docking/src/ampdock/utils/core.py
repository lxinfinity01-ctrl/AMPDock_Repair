"""Project boundaries, immutable snapshots, configuration and audit logging."""
import csv
import hashlib
import io
import json
import os
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

# Complex structure reports contain JSON fields larger than the stdlib 128 KiB
# default. Keep a finite process-wide bound, set once to avoid request races.
CSV_FIELD_LIMIT=32*1024*1024
csv.field_size_limit(CSV_FIELD_LIMIT)

DEFAULTS = {
    "peptide_hint_max_length": 50, "protein_hint_min_length": 100,
    "near_duplicate_identity": 0.95, "near_duplicate_min_length_ratio": 0.9,
    "rcsb_timeout_seconds": 20, "rcsb_retries": 2,
    "rcsb_min_interval_seconds": 0.4, "rcsb_max_candidates": 10,
    "rcsb_cache_ttl_hours": 168, "replicates": 1, "max_workers": 1,
    "threads_per_task": 1, "engines": {},
}
DIRECTORIES = [
    "config", "data/raw/incoming", "data/raw/archive", "data/processed/sequences",
    "data/targets", "data/structures/downloaded", "data/structures/candidates",
    "data/structures/approved", "data/structures/prepared", "runs",
    "results/sequence_qc", "results/structure_qc", "results/docking",
    "results/interface_analysis", "results/reports", "logs", "state/cache", "docs",
]
TARGET_FIELDS = ["target_id", "target_name", "organism", "strain", "gene_name", "accession",
    "target_sequence", "target_class", "subcellular_location", "known_site_evidence",
    "site_evidence_level", "function", "evidence_source", "notes", "selected_structure_id", "chain_ids"]

def now():
    return datetime.now(timezone.utc).isoformat()

def uid(prefix):
    return prefix + "_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S") + "_" + uuid4().hex[:10]

def digest(value):
    if not isinstance(value, bytes):
        value = json.dumps(value, sort_keys=True, ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(value).hexdigest()

def write_new(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(data.encode("utf-8") if isinstance(data, str) else data)
    return path

def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def csv_text(rows, fields=None):
    rows = list(rows)
    fields = fields or list(dict.fromkeys(k for row in rows for k in row)) or ["status"]
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()

def atomic_view(path, data):
    """Only convenience views are replaced; historical snapshots are never overwritten."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + "." + uuid4().hex + ".tmp")
    write_new(temporary, data)
    os.replace(temporary, path)

def snapshot(root, stage, tables, extra=None):
    destination = Path(root) / "results" / stage / uid(stage)
    destination.mkdir(parents=True)
    for name, value in tables.items():
        text = csv_text(*value) if isinstance(value, tuple) else csv_text(value)
        write_new(destination / name, text)
        atomic_view(Path(root) / "results" / name, text)
    write_new(destination / "snapshot.json", json.dumps({"created_at": now(), **(extra or {})}, ensure_ascii=False, indent=2))
    return destination

def initialize(root, allow_existing=False):
    root = Path(root).resolve()
    if root.exists() and any(root.iterdir()) and not allow_existing:
        raise ValueError("Project directory already exists and is not empty; choose a new directory")
    root.mkdir(parents=True, exist_ok=True)
    for directory in DIRECTORIES:
        (root / directory).mkdir(parents=True, exist_ok=True)
    for name, text in {
        "config/settings.yaml": json.dumps(DEFAULTS, indent=2) + "\n",
        "config/target_manifest_template.csv": csv_text([], TARGET_FIELDS),
        "data/raw/pasted_sequences.txt": "# Paste FASTA, ID<TAB>sequence, or explicit sequence: blocks here.\n",
        "data/raw/paste_sequences.txt": "# Alternative paste entry. Prefer pasted_sequences.txt.\n",
        "data/raw/sequences_template.fasta": ">REPLACE_WITH_YOUR_ID\n# Replace this comment with your amino acid sequence.\n",
        ".ampdock-project": "ampdock 0.2.0 P0-P3 local UI\n",
    }.items():
        if not (root / name).exists():
            write_new(root / name, text)
    with database(root):
        pass
    return root

def require_project(root):
    root = Path(root).resolve()
    if not (root / ".ampdock-project").is_file():
        raise ValueError("Not an initialized ampdock project; run init first")
    return root

def settings(root, file=None):
    file = Path(file) if file else Path(root) / "config/settings.yaml"
    if not file.is_absolute():
        file = Path(root) / file
    # JSON is a strict YAML 1.2 subset; avoids an installation for configuration parsing.
    try:
        supplied = json.loads(file.read_text(encoding="utf-8-sig"))
    except json.JSONDecodeError as error:
        raise ValueError("settings.yaml uses JSON-compatible YAML 1.2; keep braces and quoted keys") from error
    if not isinstance(supplied, dict):
        raise ValueError("Configuration must be an object")
    unknown = set(supplied) - set(DEFAULTS)
    if unknown:
        raise ValueError("Unknown configuration keys: " + ", ".join(sorted(unknown)))
    result = {**DEFAULTS, **supplied}
    for key in ["peptide_hint_max_length", "protein_hint_min_length", "replicates", "max_workers", "threads_per_task", "rcsb_max_candidates"]:
        if type(result[key]) is not int or result[key] < 1:
            raise ValueError(key + " must be a positive integer")
    for key in ["near_duplicate_identity", "near_duplicate_min_length_ratio"]:
        if not 0 < result[key] <= 1:
            raise ValueError(key + " must be in (0, 1]")
    if result["rcsb_max_candidates"] > 10000:
        raise ValueError("rcsb_max_candidates must not exceed the official per-page limit 10000")
    if result["protein_hint_min_length"] <= result["peptide_hint_max_length"]:
        raise ValueError("protein length hint must exceed peptide hint")
    if type(result["rcsb_retries"]) is not int or result["rcsb_retries"] < 0:
        raise ValueError("rcsb_retries must be nonnegative")
    for key in ["rcsb_timeout_seconds", "rcsb_cache_ttl_hours"]:
        if result[key] <= 0:
            raise ValueError(key + " must be positive")
    if result["rcsb_min_interval_seconds"] < 0 or not isinstance(result["engines"], dict):
        raise ValueError("Invalid request interval or engines")
    return result

class ManagedConnection(sqlite3.Connection):
    def __exit__(self, exc_type, exc_value, traceback):
        try:
            return super().__exit__(exc_type, exc_value, traceback)
        finally:
            self.close()

def database(root):
    con = sqlite3.connect(Path(root) / "state/task_status.sqlite", timeout=30, factory=ManagedConnection)
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA foreign_keys=ON")
    con.executescript("""
    CREATE TABLE IF NOT EXISTS candidates(candidate_id TEXT PRIMARY KEY, data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS imports(import_id TEXT PRIMARY KEY, data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS errors(error_id TEXT PRIMARY KEY, data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS targets(target_id TEXT PRIMARY KEY, data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS annotations(candidate_id TEXT PRIMARY KEY REFERENCES candidates(candidate_id), data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS approvals(target_id TEXT PRIMARY KEY REFERENCES targets(target_id), data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS audit(id INTEGER PRIMARY KEY, time TEXT, action TEXT, data TEXT);
    CREATE TABLE IF NOT EXISTS tasks(task_id TEXT PRIMARY KEY, data TEXT NOT NULL);
    CREATE TABLE IF NOT EXISTS attempts(attempt_id TEXT PRIMARY KEY, task_id TEXT REFERENCES tasks(task_id),
      run_id TEXT, status TEXT, started_at TEXT, ended_at TEXT, exit_code INTEGER, error TEXT,
      elapsed_seconds REAL, resources TEXT, UNIQUE(run_id,task_id));
    CREATE TABLE IF NOT EXISTS events(id INTEGER PRIMARY KEY, attempt_id TEXT REFERENCES attempts(attempt_id), time TEXT, old_status TEXT, new_status TEXT, reason TEXT);
    """)
    return con

def records(con, table):
    if table not in {"candidates", "imports", "errors", "targets", "annotations", "approvals", "tasks"}:
        raise ValueError("Invalid table")
    return [json.loads(row[0]) for row in con.execute("SELECT data FROM " + table + " ORDER BY rowid")]

def save(con, table, key, data, replace=False):
    keys = {"candidates":"candidate_id", "imports":"import_id", "errors":"error_id", "targets":"target_id", "annotations":"candidate_id", "approvals":"target_id", "tasks":"task_id"}
    column = keys[table]
    sql = "INSERT INTO " + table + " (" + column + ",data) VALUES (?,?) ON CONFLICT(" + column + ") " + ("DO UPDATE SET data=excluded.data" if replace else "DO NOTHING")
    con.execute(sql, (key, json.dumps(data, ensure_ascii=False)))

def audit(root, action, data, con=None):
    entry = {"time": now(), "action": action, "data": data}
    with (Path(root) / "logs/events.jsonl").open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(entry, ensure_ascii=False) + "\n")
    if con is not None:
        con.execute("INSERT INTO audit(time,action,data) VALUES (?,?,?)", (entry["time"], action, json.dumps(data, ensure_ascii=False)))
