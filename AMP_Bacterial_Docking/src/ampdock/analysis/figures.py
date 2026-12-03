"""Generic, traceable PyMOL figures for a checked analysis pose.

Rendering changes display only. Source PDBs are read-only, and atom identities,
serials, order and coordinates are checked before and after scene creation.
"""
import argparse
import copy
import json
import math
import os
import re
import subprocess
import sys
import time
import zipfile
from pathlib import Path
from .quality import atoms, residue_key
from .service import checked_analysis, model_view
from ..utils.core import digest, now, require_project, uid, write_new, atomic_view

INSTALLATION_ROOT = Path(__file__).resolve().parents[3]
WSL_DISTRIBUTION = 'AMP_Docking_Ubuntu_2204'
WSL_PYTHON = '/opt/ampdock-lightdock/bin/python'
SCOPE = 'Exploratory docking pose; not a validated binding structure or activity prediction.'


def local_path(value):
    """Accept host paths and WSL-mounted Windows drive paths on either host."""
    text = str(value)
    if os.name == 'nt':
        match = re.fullmatch(r'/mnt/([a-zA-Z])/(.*)', text)
        if match: text = match[1].upper() + ':/' + match[2]
    elif re.match(r'^[a-zA-Z]:[/\\]', text):
        text = wsl_path(text)
    return Path(text).expanduser().resolve()


def wsl_path(value):
    text = str(value).replace('\\', '/')
    match = re.fullmatch(r'([a-zA-Z]):/(.*)', text)
    if match: return '/mnt/' + match[1].lower() + '/' + match[2]
    if text.startswith('/'): return text
    raise ValueError('WSL execution requires an absolute path')


def checked_output(study_root, output=None, *, existing=False):
    root = require_project(local_path(study_root))
    parent = (root / 'results/ppi_figures').resolve()
    if not parent.is_relative_to(root): raise ValueError('出图目录超出当前研究路径')
    destination = local_path(output) if output is not None else parent / uid('figure')
    if destination.parent != parent or destination == parent:
        raise ValueError('出图位置必须是当前研究 results/ppi_figures 内的新目录')
    if existing:
        if not destination.is_dir(): raise ValueError('出图目录不存在')
    elif destination.exists():
        raise FileExistsError('出图目录已存在；请选择新目录以保留历史文件')
    return destination


def figure_standard():
    file = Path(__file__).resolve().parents[1] / 'web/static/molecular-figure-standard.js'
    text = file.read_text(encoding='utf-8')
    match = re.fullmatch(r'\s*const\s+MOLECULAR_FIGURE_STANDARD\s*=\s*(\{.*\})\s*;?\s*', text, re.S)
    if not match: raise ValueError('分子出图规范格式无效')
    return json.loads(match[1])


def _molecule(metadata, pdb):
    parsed = atoms(pdb.encode('ascii'))
    identity = metadata.get('reference_identity') or {}
    original_label = str(metadata.get('label') or '')
    label = original_label.strip()
    # Historical prepared inputs sometimes used a database row ID as the label.
    # Prefer the recorded source filename in that case; infer no biological name.
    source_name = str(metadata.get('name') or metadata.get('path') or '')
    source_stem = Path(source_name.replace('\\','/')).stem
    opaque = re.fullmatch(r'(?:[CT]_[0-9a-fA-F]{8,}|PPIINPUT_[A-Za-z0-9_]+)',label)
    display_name = (source_stem if not label or opaque else label) or label or str(metadata.get('input_id') or 'Unnamed molecule')
    return {'input_id': metadata.get('input_id', ''),
        'name': display_name, 'original_label': original_label,
        'organism': str(metadata.get('organism') or identity.get('organism') or ''),
        'strain': str(metadata.get('strain') or identity.get('strain') or ''),
        'accession': str(metadata.get('accession') or identity.get('accession') or ''),
        'residues': len({(a['chain'], a['residue']) for a in parsed}),
        'declared_sequence_length': metadata.get('sequence_length'),
        'atom_count': len(parsed)}


def _figure_source(study_root, analysis_id, pose_id):
    root = require_project(local_path(study_root))
    if not isinstance(pose_id, str) or not re.fullmatch(r'(?:s[0-9]+-p[0-9]+|h[0-9]+)', pose_id):
        raise ValueError('构象编号无效')
    directory, report = checked_analysis(root, analysis_id)
    data = model_view(root, analysis_id, pose_id)
    source_report = directory / 'source_report.json'
    if report.get('source_report_sha256'):
        if not source_report.is_file() or digest(source_report.read_bytes()) != report['source_report_sha256']:
            raise ValueError('原运行报告校验失败')
    return root, directory, report, data


def figure_metadata(study_root, analysis_id, pose_id):
    root, directory, report, data = _figure_source(study_root, analysis_id, pose_id)
    model = data['model']; geometry = copy.deepcopy(model['interface'])
    contact_labels = [f"R:{c['receptor']} – L:{c['candidate']} ({float(c['distance']):.3f} Å)"
        for c in geometry.get('contacts', [])]
    return {'schema': 'ampdock-formal-figure-v2', 'status': 'PREPARING', 'created_at': now(),
        'analysis_id': analysis_id, 'run_id': data['run_id'], 'pose_id': pose_id,
        'model_sha256': model['sha256'], 'model_file': model['file'],
        'analysis_report_sha256': digest((directory / 'analysis.json').read_bytes()),
        'source_files': report['source_files'], 'source_report_sha256': report.get('source_report_sha256'),
        'input_sha256': report.get('input_sha256', {}),
        'molecules': {role: _molecule(report.get('inputs', {}).get(role, {}), data[role + '_pdb'])
            for role in ('receptor', 'candidate')},
        'geometry': geometry, 'contact_labels': contact_labels,
        'interpretation': data['interpretation'], 'interpretation_standard': data['interpretation_standard']['version'],
        'cluster_id': model.get('cluster_id'), 'rank': model.get('rank'), 'dfire_score': model.get('dfire_score'), 'native_score':model.get('native_score'), 'native_score_spec':model.get('native_score_spec'), 'engine_id':report.get('engine_id','lightdock_wsl'),
        'scope': SCOPE, 'standard': figure_standard(), 'renderer': 'PyMOL',
        'distance_line_meaning': 'Geometric VdW overlap checks; not confirmed hydrogen bonds.',
        'source_coordinates_changed': False, 'images': {}}


def verify_atom_correspondence(source, imported):
    if len(source) != len(imported): raise ValueError('PyMOL atom count mismatch')
    for index, (left, right) in enumerate(zip(source, imported), 1):
        if (left['name'], left['resname'], left['residue'], left['chain']) != (right.name, right.resn, right.resi, right.chain or '_'):
            raise ValueError(f'PyMOL atom identity mismatch at atom {index}')
        if len(right.coord) != 3 or any(not math.isfinite(x) or abs(x-y) >= .001 for x,y in zip(right.coord, left['xyz'])):
            raise ValueError(f'PyMOL atom coordinate mismatch at atom {index}')
        if right.index != index: raise ValueError(f'PyMOL atom index mismatch at atom {index}')
        if int(left['line'][6:11]) != right.id: raise ValueError(f'PyMOL atom serial mismatch at atom {index}')
    return len(source)


def _cancelled(cancel):
    if cancel and cancel.is_set(): raise InterruptedError('正式出图已停止')


def _progress(progress, message):
    if progress: progress({'message': message, 'seconds': 0, 'stage': 'molecular_figure'})


def _load_pymol(runtime_root=None):
    runtime = local_path(runtime_root or INSTALLATION_ROOT)
    extracted = runtime / '.runtime/pymol-linux/extracted'
    if extracted.is_dir(): sys.path.insert(0, str(extracted))
    try:
        import pymol2
    except (ImportError, OSError) as error:
        raise RuntimeError('正式出图需要现有 PyMOL 无界面运行环境。请检查 .runtime/pymol-linux/extracted 和 WSL 的 /opt/ampdock-lightdock/bin/python；无需重算对接。详情：' + str(error)) from error
    return pymol2


def render_raw_figures(study_root, analysis_id, pose_id, *, output=None, runtime_root=None,
                       cancel=None, progress=None, verify_only=False):
    root, directory, report, data = _figure_source(study_root, analysis_id, pose_id)
    metadata = figure_metadata(root, analysis_id, pose_id)
    destination = checked_output(root, output)
    pymol2 = _load_pymol(runtime_root)
    _cancelled(cancel)
    # Retain source bytes for a final integrity check after rendering.
    source_before = digest((root / metadata['model_file']).read_bytes())
    standard = metadata['standard']; geometry = metadata['geometry']
    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.set('retain_order', 1)
        cmd.set('max_threads', 2)
        parsed = {}
        verified = {}
        for obj, role in [('receptor', 'receptor'), ('ligand', 'candidate')]:
            pdb = data[role + '_pdb']; parsed[obj] = atoms(pdb.encode('ascii'))
            cmd.read_pdbstr(pdb, obj)
            verified[obj] = verify_atom_correspondence(parsed[obj], cmd.get_model(obj).atom)
        metadata['verified_atom_correspondence'] = verified
        metadata['renderer_version'] = list(cmd.get_version())
        if verify_only:
            metadata['status'] = 'VERIFIED'
            return metadata
        destination.mkdir(parents=True, exist_ok=False)
        metadata['figure_id'] = destination.name
        metadata_file = destination / 'figure-metadata.json'
        write_new(metadata_file, json.dumps(metadata, ensure_ascii=False, indent=2))
        try:
            cmd.dss('receptor or ligand')
            for obj, role in [('receptor', 'receptor'), ('ligand', 'candidate')]:
                color = standard['colors'][role]
                cmd.set_color(obj + '_color', [int(color[i:i+2], 16)/255 for i in (1, 3, 5)])
                cmd.color(obj + '_color', obj)
            color = standard['colors']['clash']
            cmd.set_color('overlap_red', [int(color[i:i+2], 16)/255 for i in (1, 3, 5)])
            cmd.bg_color(standard['background'])
            for key, value in {'orthoscopic':1,'ray_opaque_background':1,'ray_shadows':0,'antialias':1,
                'specular':.2,'shininess':30,'cartoon_fancy_helices':1,'cartoon_flat_sheets':1,
                'cartoon_smooth_loops':1,'cartoon_sampling':14,'cartoon_loop_radius':.22,
                'stick_radius':.16,'ray_trace_mode':0}.items(): cmd.set(key, value)
            raw_height = round(standard['height'] * 5/6)
            cmd.viewport(standard['width'], raw_height)
            cmd.hide('everything', 'all'); cmd.show('cartoon', 'receptor or ligand')
            cmd.orient('receptor or ligand'); cmd.turn('y', -20); cmd.turn('x', 10); cmd.zoom('receptor or ligand', 1)
            overview_view = list(cmd.get_view())
            for obj, key in [('receptor','receptor_residues'), ('ligand','candidate_residues')]:
                keys = set(geometry.get(key, []))
                indices = [str(i+1) for i,a in enumerate(parsed[obj]) if residue_key(a) in keys]
                cmd.select(obj + '_interface', obj + ' and index ' + '+'.join(indices) if indices else 'none')
            cmd.select('interface', 'receptor_interface or ligand_interface')
            for detail, name in [(False, 'overview'), (True, 'interface')]:
                _cancelled(cancel); _progress(progress, '正在渲染' + ('界面放大图' if detail else '整体丝带图'))
                cmd.hide('sticks', 'all'); cmd.set('cartoon_transparency', .55 if detail else 0)
                if detail and cmd.count_atoms('interface'):
                    cmd.show('sticks','interface'); cmd.zoom('interface', 7)
                    for i, contact in enumerate(geometry.get('clashes', [])):
                        cmd.pseudoatom('_overlap_a', pos=contact['start']); cmd.pseudoatom('_overlap_b', pos=contact['end'])
                        cmd.distance('vdw_overlap_' + str(i), '_overlap_a', '_overlap_b')
                        cmd.delete('_overlap_a'); cmd.delete('_overlap_b')
                    cmd.set('dash_color', 'overlap_red'); cmd.set('dash_width', 3); cmd.set('dash_gap', .12)
                    cmd.hide('labels', 'all')
                else: cmd.set_view(overview_view)
                # Verify again after DSS/display operations before retaining scenes.
                for obj in parsed: verify_atom_correspondence(parsed[obj], cmd.get_model(obj).atom)
                scene = destination / (name + '.pse'); raw = destination / (name + '-raw.png')
                cmd.save(str(scene))
                cmd.png(str(raw), width=standard['width'], height=raw_height, dpi=standard['dpi'], ray=1, quiet=1)
                if not raw.is_file() or not raw.stat().st_size: raise RuntimeError('PyMOL 未生成图片')
                metadata['images'][name] = {'raw_file':raw.name,'raw_sha256':digest(raw.read_bytes()),
                    'scene_file':scene.name,'scene_sha256':digest(scene.read_bytes()),'view':list(cmd.get_view()),
                    'representation':standard['representations'][name],
                    'secondary_structure_ca_counts':{obj:{kind:cmd.count_atoms(f'{obj} and name CA and ss {kind}')
                        for kind in ('H','S','L')} for obj in parsed}}
            _cancelled(cancel)
            # Re-read through the checked service to detect source changes during a long ray job.
            current = figure_metadata(root, analysis_id, pose_id)
            if source_before != current['model_sha256'] or metadata['analysis_report_sha256'] != current['analysis_report_sha256']:
                raise ValueError('出图期间源报告或构象发生变化；不能交付混合来源图片')
            metadata.update(status='RENDERED', raw_source_unchanged=True)
            atomic_view(metadata_file, json.dumps(metadata, ensure_ascii=False, indent=2))
        except BaseException as error:
            metadata.update(status='CANCELLED' if isinstance(error, InterruptedError) else 'FAILED', error=str(error))
            atomic_view(metadata_file, json.dumps(metadata, ensure_ascii=False, indent=2))
            raise
    return metadata


def _font(size):
    from PIL import ImageFont
    candidates = [os.environ.get('AMPDOCK_FIGURE_FONT', ''), 'C:/Windows/Fonts/msyh.ttc',
        '/mnt/c/Windows/Fonts/msyh.ttc', '/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc',
        '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf', 'DejaVuSans.ttf']
    for candidate in candidates:
        if not candidate: continue
        try: return ImageFont.truetype(candidate, size)
        except (OSError, ValueError): continue
    try: return ImageFont.load_default(size=size)
    except TypeError: return ImageFont.load_default()


def _font_supports_cjk(font):
    """Use actual glyphs, so a Latin font override gets readable English captions."""
    try:
        missing = font.getmask(chr(0x10ffff))
        for character in '构图体':
            glyph = font.getmask(character)
            if not glyph.getbbox() or (glyph.size == missing.size and bytes(glyph) == bytes(missing)):
                return False
        return True
    except (AttributeError,OSError,UnicodeError):
        return False


def compose_figures(study_root, analysis_id, pose_id, *, output, cancel=None, progress=None):
    """Compose checked raw renders and retain reproducibility files in an archive."""
    from PIL import Image, ImageDraw, ImageChops, ImageOps
    root = require_project(local_path(study_root))
    destination = checked_output(root, output, existing=True)
    metadata_file = destination / 'figure-metadata.json'
    metadata = json.loads(metadata_file.read_text(encoding='utf-8'))
    current = figure_metadata(root, analysis_id, pose_id)
    if metadata.get('status') != 'RENDERED': raise ValueError('仅可排版已完成且尚未交付的原始渲染')
    for key in ('analysis_id','pose_id','model_sha256','analysis_report_sha256'):
        if metadata.get(key) != current[key]: raise ValueError('排版来源与当前已校验构象不一致')
    standard = metadata['standard']; width, height = standard['width'], standard['height']
    caption_font = _font(24)
    metadata['caption_font'] = str(getattr(caption_font,'path','Pillow default'))
    cjk = _font_supports_cjk(caption_font)
    metadata['caption_language'] = 'zh-CN' if cjk else 'en'
    exports = []
    # Check every raw image and scene before writing any formal exports.
    for item in metadata['images'].values():
        for prefix in ('raw','scene'):
            file = (destination / item[prefix+'_file']).resolve()
            if file.parent != destination or digest(file.read_bytes()) != item.get(prefix+'_sha256'):
                raise ValueError('原始图片或场景校验失败')
    for name, label in [('overview','整体丝带图'), ('interface','界面放大图')]:
        _cancelled(cancel); _progress(progress, '正在排版' + label)
        item = metadata['images'][name]
        raw_path = destination / item['raw_file']
        if raw_path.parent != destination: raise ValueError('原始图片路径异常')
        with Image.open(raw_path) as source: raw = source.convert('RGB')
        if raw.width != width or raw.height != round(height * 5/6): raise ValueError('渲染尺寸与统一规范不一致')
        canvas = Image.new('RGB', (width, height), standard['background'])
        bounds = ImageChops.difference(raw, Image.new('RGB', raw.size, standard['background'])).getbbox()
        if not bounds: raise ValueError('渲染结构为空')
        pad = 35; crop = (max(0,bounds[0]-pad), max(0,bounds[1]-pad), min(raw.width,bounds[2]+pad), min(raw.height,bounds[3]+pad))
        rendered = ImageOps.contain(raw.crop(crop), (width-140, height-465), Image.Resampling.LANCZOS)
        location = ((width-rendered.width)//2, 260 + (height-465-rendered.height)//2)
        canvas.paste(rendered, location)
        item['layout'] = {'raw_crop':crop,'pasted_at':location,'pasted_dimensions':rendered.size,'uniform_scale':True}
        draw = ImageDraw.Draw(canvas)
        def text(x, y, value, size=28, color='#203c42', max_width=None):
            font = _font(size)
            available = max_width or width-x-65
            while size > 16 and draw.textlength(value,font=font) > available:
                size -= 1; font = _font(size)
            while len(value)>1 and draw.textlength(value,font=font)>available:
                value = value[:-2] + '…'
            draw.text((x,y),value,font=font,fill=color)
        receptor = metadata['molecules']['receptor']; ligand = metadata['molecules']['candidate']
        figure_label = label if cjk else ('Overview ribbon' if name == 'overview' else 'Interface close-up')
        text(65,20,ligand['name'] + ' – ' + receptor['name'] + ' | ' + figure_label,43)
        subtitle = ('构象 ' + pose_id + ' | 簇 ' + str(metadata['cluster_id']) + ' | PyMOL 丝带 / 光线追踪' if cjk else
            'Pose ' + pose_id + ' | Cluster ' + str(metadata['cluster_id']) + ' | PyMOL Cartoon / Ray')
        text(65,82,subtitle,27)
        def identity(molecule):
            return molecule['name'] + ': ' + str(molecule['residues']) + ' aa' + (' | ' + molecule['accession'] if molecule['accession'] else '')
        text(65,128,('受体  ' if cjk else 'R  ') + identity(receptor),27,standard['colors']['receptor'],max_width=width//2-90)
        text(width//2,128,('候选配体  ' if cjk else 'L  ') + identity(ligand),27,standard['colors']['candidate'],max_width=width//2-65)
        roles = [('受体' if cjk else 'R',receptor),('配体' if cjk else 'L',ligand)]
        species = ' | '.join(role + ': ' + ' / '.join(filter(None,[m['organism'],m['strain']]))
            for role,m in roles if m['organism'] or m['strain'])
        unknown_species = '源输入记录未提供物种 / 菌株' if cjk else 'Species / strain not recorded in source input metadata'
        text(65,171,species or unknown_species,23,'#586971')
        draw.line((65,209,width-65,209),fill='#d9e3e6',width=2)
        if name == 'interface':
            no_contact = '报告阈值内无残基接触；此处显示整体复合物。' if cjk else 'No residue contacts within report cutoff; whole complex shown.'
            contact = '; '.join(metadata['contact_labels'][:2])
            contact = ('接触位置（R：受体，L：配体）：' + contact if cjk else contact) if contact else no_contact
            text(65,219,contact,24,'#975225')
        geometry = metadata['geometry']
        if cjk:
            summary = ('探索性构象，尚未验证可靠结合；范德华重叠 ' + str(geometry['vdw_overlap_pairs']) +
                ' 对，<2 Å 严重重叠 ' + str(geometry['severe_pairs_below_2_angstrom']) +
                ' 对，接触残基 ' + str(geometry['residue_contact_count']) + ' 对。')
            legend = '蓝色：受体 | 橙色：候选配体 | 红色虚线：原子重叠检查，不表示已确认氢键。'
            source_note = '源文件 SHA256 ' + metadata['model_sha256'] + ' | 两幅图使用同一原始坐标。'
        else:
            summary = ('Exploratory pose; binding unvalidated. VdW overlaps: ' + str(geometry['vdw_overlap_pairs']) +
                '; heavy-atom pairs <2 Å: ' + str(geometry['severe_pairs_below_2_angstrom']) +
                '; residue contact pairs: ' + str(geometry['residue_contact_count']))
            legend = 'Blue: receptor | Orange: candidate | Red dashes: geometric overlap checks; not confirmed hydrogen bonds.'
            source_note = 'Source SHA256 ' + metadata['model_sha256'] + ' | Same source coordinates in both views.'
        text(65,height-150,summary,27,'#975225')
        text(65,height-103,legend,24,'#586971')
        text(65,height-61,source_note,21,'#586971')
        output_file = destination / (name + '-standard.png')
        if output_file.exists(): raise FileExistsError('正式图片已存在，不能覆盖')
        canvas.save(output_file, dpi=(standard['dpi'], standard['dpi']))
        exports.append({'file':output_file.relative_to(root).as_posix(),'label':label,'sha256':digest(output_file.read_bytes()),
            'dimensions':[width,height],'dpi':standard['dpi']})
    _cancelled(cancel)
    metadata.update(status='COMPLETED', ended_at=now(), exports=exports,
        metadata_file=metadata_file.relative_to(root).as_posix(),
        bundle_file=(destination / 'figures.zip').relative_to(root).as_posix())
    metadata['scene_exports'] = [{'file':(destination / (name+'.pse')).relative_to(root).as_posix(),
        'sha256':digest((destination / (name+'.pse')).read_bytes())} for name in ('overview','interface')]
    # Keep the on-disk state RENDERED until a complete archive has been committed.
    # Reuse identical serialized bytes inside the ZIP and in the final metadata.
    completed_json = json.dumps(metadata,ensure_ascii=False,indent=2)
    archive = destination / 'figures.zip'
    temporary_archive = destination / 'figures.zip.tmp'
    temporary_created = False
    try:
        if archive.exists(): raise FileExistsError('正式图压缩包已存在，不能覆盖')
        with zipfile.ZipFile(temporary_archive,'x',zipfile.ZIP_DEFLATED) as bundle:
            temporary_created = True
            bundle.writestr(metadata_file.name,completed_json.encode('utf-8'))
            for item in exports + metadata['scene_exports']:
                _cancelled(cancel)
                file = root/item['file']; bundle.write(file,file.name)
        with zipfile.ZipFile(temporary_archive) as bundle:
            if bundle.testzip() is not None: raise ValueError('正式图压缩包完整性校验失败')
        _cancelled(cancel)
        os.replace(temporary_archive,archive)
        atomic_view(metadata_file,completed_json)
    except BaseException as error:
        if temporary_created: temporary_archive.unlink(missing_ok=True)
        metadata.update(status='CANCELLED' if isinstance(error,InterruptedError) else 'FAILED',error=str(error))
        atomic_view(metadata_file,json.dumps(metadata,ensure_ascii=False,indent=2))
        raise
    return metadata


def export_figure_bundle(study_root, analysis_id, pose_id, *, output=None, runtime_root=None, cancel=None, progress=None):
    """Background-job entry point. Return study-relative downloadable artifact paths."""
    root = require_project(local_path(study_root))
    # Validate source and destination before launching a process or writing output.
    figure_metadata(root, analysis_id, pose_id)
    destination = checked_output(root, output)
    runtime = local_path(runtime_root or INSTALLATION_ROOT)
    _cancelled(cancel)
    if os.name == 'nt':
        cancel_file = root / 'logs' / (destination.name + '-figure.cancel')
        args = ['wsl.exe','-d',WSL_DISTRIBUTION,'-u','ampdock','--exec',WSL_PYTHON,
            wsl_path(runtime/'tools/render_standard_molecule.py'), '--study-root',wsl_path(root),
            '--analysis',analysis_id,'--pose',pose_id,'--output',wsl_path(destination),
            '--runtime-root',wsl_path(runtime),'--raw-only','--cancel-file',wsl_path(cancel_file)]
        _progress(progress,'正在调用 PyMOL 无界面渲染环境')
        # A file captures logs without a full subprocess pipe that can block ray jobs.
        log_path = root / 'logs' / (destination.name + '-figure-render.log')
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open('xb') as log:
            try:
                process = subprocess.Popen(args, cwd=runtime, stdout=log, stderr=subprocess.STDOUT,
                    creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            except OSError as error:
                raise RuntimeError('无法启动 WSL PyMOL；请检查已配置的 AMP_Docking_Ubuntu_2204。详情：' + str(error)) from error
            cancel_pending = False
            while process.poll() is None:
                if cancel and cancel.is_set():
                    if not cancel_file.exists(): write_new(cancel_file,'cancel requested')
                    # Cooperatively stop this worker after its current CPU ray pass.
                    # Never terminate a WSL distribution or another job's process.
                    if not cancel_pending: _progress(progress,'正在停止正式出图，等待当前渲染步骤结束')
                    cancel_pending = True
                time.sleep(.2)
        _cancelled(cancel)
        if process.returncode:
            detail = log_path.read_bytes()
            detail = detail.decode('utf-16le' if b'\x00' in detail else 'utf-8',errors='replace')[-4000:]
            raise RuntimeError('PyMOL 正式出图失败；请检查现有 WSL/PyMOL 环境。日志：' + log_path.name + '\n' + detail)
    else:
        render_raw_figures(root,analysis_id,pose_id,output=destination,runtime_root=runtime,cancel=cancel,progress=progress)
    return compose_figures(root,analysis_id,pose_id,output=destination,cancel=cancel,progress=progress)


def figure_list(study_root, analysis_id=None, pose_id=None):
    root = require_project(local_path(study_root)); result = []
    parent = root/'results/ppi_figures'
    for file in sorted(parent.glob('*/figure-metadata.json'), reverse=True):
        try:
            metadata = json.loads(file.read_text(encoding='utf-8'))
            if metadata.get('status') != 'COMPLETED': continue
            if analysis_id is not None and metadata.get('analysis_id') != analysis_id: continue
            if pose_id is not None and metadata.get('pose_id') != pose_id: continue
            # Do not expose arbitrary paths from an edited or invalid record.
            expected = file.parent.resolve()
            if not expected.is_relative_to(parent.resolve()): continue
            entries = metadata.get('exports', []) + metadata.get('scene_exports', [])
            if any((root/e['file']).resolve().parent != expected or not (root/e['file']).is_file()
                or digest((root/e['file']).read_bytes()) != e['sha256'] for e in entries): continue
            archive = (root/metadata['bundle_file']).resolve()
            if not entries or archive.parent != expected or not archive.is_file(): continue
            # A truncated/unfinished ZIP must never appear as a completed download.
            # CRC-check all members once at creation; listing checks the directory
            # and the final metadata identity without decompressing every scene.
            with zipfile.ZipFile(archive) as bundle:
                required_names = {file.name} | {Path(item['file']).name for item in entries}
                if set(bundle.namelist()) != required_names or bundle.read(file.name) != file.read_bytes(): continue
            result.append(metadata)
        except (OSError,ValueError,KeyError,TypeError,zipfile.BadZipFile): continue
    return result


def main(argv=None, *, compose_only=False):
    parser = argparse.ArgumentParser(description='Render formal molecular figures from a checked report pose')
    parser.add_argument('--study-root',required=True)
    parser.add_argument('--analysis',required=True)
    parser.add_argument('--pose',required=True)
    parser.add_argument('--output',required=True)
    parser.add_argument('--runtime-root',default=str(INSTALLATION_ROOT))
    parser.add_argument('--verify-only',action='store_true')
    parser.add_argument('--cancel-file',help=argparse.SUPPRESS)
    parser.add_argument('--raw-only',action='store_true',help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    cancel = None
    if args.cancel_file:
        cancel_path = local_path(args.cancel_file)
        if cancel_path.parent != local_path(args.study_root)/'logs': raise ValueError('取消标记路径无效')
        class FileCancel:
            def is_set(self): return cancel_path.is_file()
        cancel = FileCancel()
    if compose_only:
        result = compose_figures(args.study_root,args.analysis,args.pose,output=args.output)
    elif args.raw_only or args.verify_only:
        result = render_raw_figures(args.study_root,args.analysis,args.pose,output=args.output,
            runtime_root=args.runtime_root,verify_only=args.verify_only,cancel=cancel)
    else:
        result = export_figure_bundle(args.study_root,args.analysis,args.pose,output=args.output,runtime_root=args.runtime_root)
    print(json.dumps({key:result[key] for key in ('status','figure_id','analysis_id','pose_id','model_sha256',
        'verified_atom_correspondence','exports','metadata_file','bundle_file') if key in result},ensure_ascii=True))
    return result
