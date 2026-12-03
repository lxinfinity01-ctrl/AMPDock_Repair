"""Browser intake for existing scientific review and single-model QC records."""
import base64
import binascii
import json
import os
import subprocess
from pathlib import Path

from ..analysis.profile import checked_structure_bytes
from ..science.service import submit
from ..utils.core import digest, uid, write_new


def _attachment(root, item, kind):
    if not isinstance(item, dict) or not isinstance(item.get('name'), str):
        raise ValueError('请选择证据文件')
    suffix = Path(item['name']).suffix.lower()
    extensions = {'.txt', '.md', '.csv', '.tsv', '.json', '.pdf', '.docx', '.pdb', '.cif', '.faa', '.fasta'}
    if suffix not in ({'.json'} if kind == 'MATURE_QC' else extensions):
        raise ValueError('证据文件格式不受支持')
    try:
        raw = base64.b64decode(item.get('content_base64', ''), validate=True)
    except (binascii.Error, TypeError, ValueError) as error:
        raise ValueError('证据文件编码无效') from error
    if not raw or len(raw) > 8 * 1024 * 1024:
        raise ValueError('每份证据文件须介于 1 字节和 8 MiB 之间')
    sha = digest(raw)
    relative = Path('state/scientific_admission/attachments') / (sha + suffix)
    file = Path(root) / relative
    try:
        write_new(file, raw)
    except FileExistsError:
        if file.read_bytes() != raw:
            raise ValueError('已归档证据与新文件不一致')
    return {'kind': kind, 'sha256': sha, 'path': relative.as_posix()}


def _qc_reports(root, sha):
    return sorted((Path(root) / 'results' / 'input_mature_qc' / sha).glob('*/molprobity.json'),
                  key=lambda file: (file.stat().st_mtime_ns, file.parent.name), reverse=True)


def _saved_qc(root, input_id):
    row, _ = checked_structure_bytes(root, input_id)
    for file in _qc_reports(root, row['sha256']):
        raw = file.read_bytes()
        value = json.loads(raw)
        if value.get('status') == 'COMPLETED' and value.get('input_sha256') == row['sha256']:
            return {'path': file.relative_to(root).as_posix(), 'sha256': digest(raw), 'kind': 'MATURE_QC'}
    raise ValueError('未找到此版本的完整单体质控报告，请运行质控或上传对应的 MolProbity JSON')


def record(root, payload):
    action = payload.get('operation')
    if action not in {'identity', 'structure', 'hypothesis'} or not isinstance(payload.get('data'), dict):
        raise ValueError('审查记录类型无效')
    kind = payload.get('evidence_kind')
    if kind not in {'SOURCE', 'DATABASE', 'EXPERIMENT', 'STRUCTURE_REVIEW'}:
        raise ValueError('请选择证据类别')
    evidence = _attachment(root, payload.get('evidence_file'), kind)
    data = {**payload['data'], 'evidence': [evidence]}
    if action == 'structure' and data.get('decision') == 'ADMITTED':
        qc_file = payload.get('qc_file')
        data['qc_evidence'] = _attachment(root, qc_file, 'MATURE_QC') if qc_file else _saved_qc(root, payload.get('input_id'))
        if data.get('uncertainty_resolution'):
            data['uncertainty_resolution'] = {**data['uncertainty_resolution'], 'evidence': [evidence]}
    return submit(root, {**payload, 'data': data})


def run_input_qc(root, runtime, input_id):
    from ..analysis.model_qc import QC_PYTHON
    from ..docking.engines.haddock_wsl import DISTRO, linux_path

    row, raw = checked_structure_bytes(root, input_id)
    work = Path(root) / 'results' / 'input_mature_qc' / row['sha256'] / uid('qc')
    source = write_new(work / 'structure.pdb', raw)
    destination = work / 'molprobity.json'
    script = Path(runtime) / 'scripts' / 'haddock_molprobity.py'
    if not script.is_file():
        raise ValueError('本机缺少单体质控脚本')
    windows = os.name == 'nt'
    on_host = linux_path if windows else str
    prefix = ['C:/Windows/System32/wsl.exe', '-d', DISTRO, '-u', 'ampdock', '--exec'] if windows else []
    command = [*prefix, QC_PYTHON, '-B', on_host(script), '--file', on_host(source), '--output', on_host(destination)]
    try:
        with (work / 'worker.log').open('wb') as log:
            result = subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT, timeout=300,
                                    creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    except (OSError, subprocess.TimeoutExpired) as error:
        raise ValueError(f'单体质控无法完成，请检查本机 MolProbity 环境：{error}') from error
    if not destination.is_file():
        raise ValueError(f'单体质控无报告（退出码 {result.returncode}），日志：{work.relative_to(root).as_posix()}/worker.log')
    report = json.loads(destination.read_bytes())
    result = {'input_id': input_id, 'status': report.get('status'), 'report_file': destination.relative_to(root).as_posix()}
    if report.get('input_sha256') != row['sha256'] or report.get('input_unchanged') is not True:
        raise ValueError('质控报告与当前结构版本不一致')
    if result['status'] != 'COMPLETED':
        result['warning'] = '未取得完整质控：' + str(report.get('reason') or result['status'])
    return result
