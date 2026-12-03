#!/usr/bin/env python3
"""Jaccard 共识筛选 + HADDOCK 精修 — 标准后处理步骤（已在 3 个复合物上验证）

在 README 正式流程（LightDock 模拟 -> 导出 -> QC）之后运行，替代原"步骤 8 按 QC
排序挑单个候选 + 步骤 9 单 pose 精修"的做法。

验证记录 (seed 917):
  148_GyrA  final emref_4  J=0.411  cross-chain bo=0   (原中位 41)
  170_GyrA  final emref_1  J=0.366  cross-chain bo=5   (原中位 42)
  148_GyrB  final emref_5  J=0.418  cross-chain bo=2   (原中位 43)

用法 (在 Docking/AMPDock 下):
  # 子命令可单独跑，也可 end-to-end:
  micromamba activate ampdock-haddock3
  python3 consensus_refine.py all --target 170_GyrA --seed 917 \
      --receptor structures/targets/GyrA/run_input_GyrA.pdb \
      --ligand structures/candidates/170aa/run_input_candidate.pdb

子命令:
  prep       拆链+segid+Kabsch 种子化+AIR 表+contact lib
  rigid      HADDOCK constrained 主运行 (rigidbody->emref)
  consensus  emref 姿态 vs LightDock 库 Jaccard 打分 -> top3
  refine     top3 再精修
  qc         reduce+probe QC + post-refine Jaccard -> final pose + 报告
"""
import argparse, glob, json, os, re, shutil, subprocess, sys
import numpy as np
from scipy.spatial import cKDTree

BASE = os.path.dirname(os.path.abspath(__file__))
REDUCE = os.path.expanduser('~/.local/opt/reduce/bin/reduce')
PROBE = os.path.expanduser('~/.local/opt/probe-bin/probe')

# ---------------- 接触计算 (与验证代码逐字同逻辑) ----------------

def contacts_segid(pdb, cut=5.0):
    """HADDOCK 输出按 segid(A/B) 拆链, 残基级 5Å 接触。返回 (rec_set, lig_set)"""
    R, L, rs, ls = [], [], [], []
    for l in open(pdb):
        if l.startswith('ATOM'):
            c = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            r = int(l[22:26])
            if l[72:76].strip() == 'A':
                R.append(c); rs.append(r)
            else:
                L.append(c); ls.append(r)
    R = np.array(R); L = np.array(L)
    rr, ll = set(), set()
    t = cKDTree(L)
    for i, neigh in enumerate(t.query_ball_tree(cKDTree(R), cut)):
        if neigh: ll.add(ls[i])
    t2 = cKDTree(R)
    for i, neigh in enumerate(t2.query_ball_tree(cKDTree(L), cut)):
        if neigh: rr.add(rs[i])
    return rr, ll


# 肽链残基(标准氨基酸 + 常见修饰/组氨酸变体): 用于区分配体肽与受体辅因子(LIG)
_STD_AA = frozenset('''ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE
PRO SER THR TRP TYR VAL MSE ASX GLX HSD HSE HSP SEC PYL'''.split())


def split_chains(pdb):
    """LightDock complex.pdb 两段同为链 A, 按残号回绕点拆分;
    脂质受体(LIG HETATM)也纳入, 按链 ID 变化或残号回绕拆分。
    容错: 个别 run 把整个 complex 写了两遍(L-A-L-A), 检测第三段与第一段
    签名相同则视为重复, 只保留一个周期, 避免重复段污染受体/配体分类。"""
    recs = []
    for l in open(pdb):
        if l.startswith(('ATOM', 'HETATM')):
            recs.append((int(l[22:26]), l[17:20],
                         float(l[30:38]), float(l[38:46]), float(l[46:54]),
                         l[21]))
    bnds = [0] + [i for i in range(1, len(recs))
                  if recs[i][5] != recs[i-1][5] or recs[i][0] < recs[i-1][0] - 100]
    segs = [recs[bnds[k]:(bnds[k+1] if k+1 < len(bnds) else len(recs))]
            for k in range(len(bnds))]

    def sig(s):
        return (s[0][5], frozenset(r[0] for r in s), len(s))
    # 整分子重复(ABAB...): 第三段与第一段签名相同 -> 截断为一个周期
    if len(segs) >= 3 and sig(segs[0]) == sig(segs[2]):
        segs = segs[:2]
    assert len(segs) >= 2, pdb
    return segs[0], [r for s in segs[1:] for r in s]


def contacts_lightdock(pdb, cut=5.0):
    rec, lig = split_chains(pdb)
    R = np.array([(r[2], r[3], r[4]) for r in rec])
    L = np.array([(r[2], r[3], r[4]) for r in lig])
    pairs = cKDTree(R).query_ball_tree(cKDTree(L), cut)
    rc, lc = set(), set()
    for i, js in enumerate(pairs):
        if js:
            rc.add(rec[i][0])
            for j in js: lc.add(lig[j][0])
    return rc, lc


def best_jaccard(rc, lc, lib):
    best = (0.0, '')
    for pid, v in lib.items():
        r2, l2 = set(v['receptor']), set(v['ligand'])
        u = len(rc & r2) + len(lc & l2)
        i = len(rc | r2) + len(lc | l2)
        j = u / i if i else 0.0
        if j > best[0]: best = (j, pid)
    return best

# ---------------- 子命令 ----------------

def xdir(target, seed):
    # 步骤5结果统一放在 haddock_runs/ 下: 148_GyrB -> haddock_runs/xval_148GyrB_seed917
    return os.path.join(BASE, 'haddock_runs', f'xval_{target.replace("_", "")}_seed{seed}')


def cmd_prep(a):
    """拆链+segid -> Kabsch 种子化(按 resname+atomname 配对) -> contact lib -> 共识中心种子参考"""
    import collections
    XV = xdir(a.target, a.seed)
    os.makedirs(f'{XV}/input', exist_ok=True)
    poses_dir = f'{BASE}/complexes/current/{a.target}/seed_{a.seed}'

    # 1) contact lib (LightDock 姿态库)
    lib = {}
    rec_union = set()
    for p in sorted(glob.glob(f'{poses_dir}/EXP_*')):
        pid = os.path.basename(p)
        try:
            rc, lc = contacts_lightdock(f'{p}/complex.pdb', cut=a.cut)
        except Exception as e:
            print('SKIP', pid, e); continue
        lib[pid] = {'receptor': sorted(rc), 'ligand': sorted(lc)}
        rec_union |= rc
    json.dump(lib, open(f'{XV}/lightdock_contact_lib.json', 'w'))
    print(f'contact lib: {len(lib)} poses, 受体接触残基并集 {len(rec_union)}')

    # 2) 共识中心 pose (与所有其他 pose 平均 Jaccard 最高) 作为种子参考
    if len(lib) < 2:
        raise SystemExit(f'contact lib 仅 {len(lib)} 个姿态, 无法做共识 (检查库完整性/拆链)')
    jsum = []
    for pid, v in lib.items():
        s = set(v['receptor']) | set(v['ligand'])
        tot = 0.0
        for pid2, v2 in lib.items():
            if pid2 == pid: continue
            s2 = set(v2['receptor']) | set(v2['ligand'])
            uni = len(s | s2)
            tot += len(s & s2) / uni if uni else 0.0
        jsum.append((tot / (len(lib) - 1), pid))
    jsum.sort(reverse=True)
    seed_ref = jsum[0][1]
    open(f'{XV}/seed_reference.txt', 'w').write(seed_ref)
    print(f'共识中心参考: {seed_ref} (avg J={jsum[0][0]:.3f})')

    # 3) 拆链 + segid
    def rechain(src, dst, ch):
        out = []
        for l in open(src):
            if l.startswith(('ATOM', 'HETATM')):
                l = l[:21] + ch + l[22:]
                l = l[:72].ljust(72) + ch.ljust(4) + l[76:]
                out.append(l)
        open(dst, 'w').write('\n'.join(out) + '\n')
        return sum(1 for l in out if True)
    nr = rechain(a.receptor, f'{XV}/input/receptor.pdb', 'A')
    nl = rechain(a.ligand, f'{XV}/input/ligand.pdb', 'B')
    print(f'receptor {nr} atoms / ligand {nl} atoms')

    # 4) Kabsch 种子化 (按 resid+resname+atomname 配对; LightDock 输出丢 C 端 OXT)
    pose_pdb = f'{poses_dir}/{seed_ref}/complex.pdb'
    recs, _lig = split_chains(pose_pdb)
    all_recs = [l for l in open(pose_pdb) if l.startswith('ATOM')]
    pose_lig_lines = all_recs[len(recs):]
    pq2 = {}
    for l in pose_lig_lines:
        pq2[(int(l[22:26]), l[17:20], l[12:16].strip())] = (
            float(l[30:38]), float(l[38:46]), float(l[46:54]))
    inp = [l for l in open(f'{XV}/input/ligand.pdb') if l.startswith('ATOM')]
    P, Q = [], []
    for l in inp:
        key = (int(l[22:26]), l[17:20], l[12:16].strip())
        if key in pq2:
            P.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            Q.append(pq2[key])
    P = np.array(P); Q = np.array(Q)
    assert len(P) >= len(inp) - 2, f'Kabsch 配对过少 {len(P)}/{len(inp)}'
    Pc = P - P.mean(0); Qc = Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    T = Q.mean(0) - P.mean(0) @ R
    rmsd = np.sqrt((((P @ R + T) - Q) ** 2).sum(1).mean())
    print(f'Kabsch 对齐 RMSD {rmsd:.3f} Å ({len(P)} 对)')
    out = []
    i = 0
    for l in inp:
        key = (int(l[22:26]), l[17:20], l[12:16].strip())
        if key in pq2:
            x, y, z = P[i] @ R + T; i += 1
            l = l[:30] + '%8.3f%8.3f%8.3f' % (x, y, z) + l[54:]
        out.append(l)
    open(f'{XV}/input/ligand_seeded.pdb', 'w').write('\n'.join(out) + '\n')

    # 5) AIR 表 (与 pilot 逐字同构: rec passive 与 lig active 各均分 10 块一一配对,
    #    多行续写每行 <120 字符; 否则 CNS 静默 0 restraint)
    lig_act = sorted(set(r for v in lib.values() for r in v['ligand']))
    rec_pas = sorted(rec_union)
    NCHUNK = a.air_chunks

    def chunks(lst, n):
        k, m = divmod(len(lst), n)
        out, i = [], 0
        for c in range(n):
            size = k + (1 if c < m else 0)
            out.append(lst[i:i+size]); i += size
        return out

    def wrap_assign(seg, resids):
        """生成多行 assign 文本块, 每行 <120 字符"""
        toks = [f'resi {r}' for r in resids]
        head = f'assign (segid {seg} and ('
        lines, cur = [], head
        ind = '   '
        for t in toks:
            piece = (t if cur.endswith('(') else ' or ' + t)
            if len(cur + piece) >= 118:
                lines.append(cur); cur = ind + piece
            else:
                cur += piece
        lines.append(cur + '))')
        return lines

    lines = ['! AIR receptor passive x ligand active']
    lig_chunks = chunks(lig_act, NCHUNK)
    rec_chunks = chunks(rec_pas, NCHUNK)
    # 受体接触残基很少时(如脂质=1 残基), 不拆分受体, 让每个配体块对全受体,
    # 避免产生空选择 assign (segid A and ()) 导致 CNS %SELRPN-ERR 中止
    rec_full = len(rec_pas) < NCHUNK
    for rc_, lc_ in zip(rec_chunks, lig_chunks):
        rsel = rec_pas if rec_full else rc_
        if not rsel or not lc_:
            continue
        lines += wrap_assign('A', rsel)
        # 配体块: ((segid B and (...))) 2.0 2.0 0.0
        ltoks = [f'resi {r}' for r in lc_]
        cur = '       ((segid B and ('
        llines = []
        for t in ltoks:
            piece = (t if cur.endswith('(') else ' or ' + t)
            if len(cur + piece) >= 118:
                llines.append(cur); cur = '   ' + piece
            else:
                cur += piece
        llines.append(cur + '))) 2.0 2.0 0.0')
        lines += llines
    open(f'{XV}/input/ambig.tbl', 'w').write('\n'.join(lines) + '\n')
    print(f'AIR assigns: {sum(1 for l in lines if l.startswith("assign"))} '
          f'(rec passive {len(rec_pas)} / lig active {len(lig_act)})')

    # 6) 主 workflow.cfg
    # 外部拓扑(P3): topoaa 段需 autotoppar=false + 拓扑文件; rigidbody 段
    # 只需拓扑文件(autotoppar 是 topoaa 专属参数, 放进 rigidbody 会报
    # "do not match expected parameters")。
    ext = ext_mod = ''
    cmrest = ''
    if getattr(a, 'ext_top', None):
        _tp = (f'ligand_top_fname = "{os.path.abspath(a.ext_top)}"\n'
               f'ligand_param_fname = "{os.path.abspath(a.ext_param)}"\n')
        ext = 'autotoppar = false\n' + _tp   # topoaa
        ext_mod = _tp                        # rigidbody
        cmrest = 'cmrest = false\n'          # 审计脂质配置, 仅外部拓扑时启用
    open(f'{XV}/workflow_constrained.cfg', 'w').write(f'''run_dir = "{XV}/rigid_constrained3/native"
molecules = ["{XV}/input/receptor.pdb", "{XV}/input/ligand_seeded.pdb"]
mode = "local"
ncores = {a.ncores}
clean = false

[topoaa]
{ext}
[rigidbody]
{ext_mod}{cmrest}ambig_fname = "{XV}/input/ambig.tbl"
npart = {a.npartitions}   # HADDOCK3 v2026 起参数名由 npartitions 改为 npart
sampling = {a.sampling}
[seletop]
select = {a.select}
[emref]
{ext_mod}ambig_fname = "{XV}/input/ambig.tbl"
nemsteps = {a.nemsteps}
''')
    print(f'已写 {XV}/workflow_constrained.cfg (sampling={a.sampling}, '
          f'nemsteps={a.nemsteps}, ncores={a.ncores})')


def cmd_rigid(a):
    XV = xdir(a.target, a.seed)
    log = f'{XV}/rigid_constrained.log'
    cmd = f'haddock3 --restart 0 {XV}/workflow_constrained.cfg > {log} 2>&1'
    print('运行:', cmd)
    rc = subprocess.run(cmd, shell=True).returncode
    if rc != 0:
        sys.exit(f'HADDOCK 主运行失败 exit={rc}, 见 {log}')
    native = f'{XV}/rigid_constrained3/native'
    emrefs = glob.glob(f'{native}/*_emref/*.pdb')
    warns = sum(1 for l in open(log) if 'WARNING' in l)
    print(f'完成: {len(emrefs)} emref poses, WARNING 行 {warns}')
    print('emref 目录:', sorted(set(os.path.dirname(p) for p in emrefs)))


def cmd_consensus(a):
    XV = xdir(a.target, a.seed)
    lib = json.load(open(f'{XV}/lightdock_contact_lib.json'))
    native = f'{XV}/rigid_constrained3/native'
    emref_dir = next(d for d in sorted(glob.glob(f'{native}/*_emref'))
                     if glob.glob(d + '/*.pdb'))
    os.makedirs(f'{XV}/consensus', exist_ok=True)
    scores = {}
    for pdb in sorted(glob.glob(emref_dir + '/emref_*.pdb')):
        pid = os.path.basename(pdb)[:-4]
        rc, lc = contacts_segid(pdb, cut=a.cut)
        j, ref = best_jaccard(rc, lc, lib)
        scores[pid] = {'jaccard': round(j, 3), 'best_ref': ref}
        print(f'{pid:10s} J={j:.3f}  {ref}')
    json.dump(scores, open(f'{XV}/consensus/jaccard_scores.json', 'w'), indent=1)
    topn = sorted(scores, key=lambda k: -scores[k]['jaccard'])[:a.topn]
    open(f'{XV}/consensus/top3.txt', 'w').write('\n'.join(topn))
    print(f'TOP{len(topn)}:', topn)


def cmd_refine(a):
    XV = xdir(a.target, a.seed)
    top3 = open(f'{XV}/consensus/top3.txt').read().split()
    native = f'{XV}/rigid_constrained3/native'
    emref_dir = next(d for d in sorted(glob.glob(f'{native}/*_emref'))
                     if glob.glob(d + '/*.pdb'))
    ext = ext_mod = ''
    if getattr(a, 'ext_top', None):
        _tp = (f'ligand_top_fname = "{os.path.abspath(a.ext_top)}"\n'
               f'ligand_param_fname = "{os.path.abspath(a.ext_param)}"\n')
        ext = 'autotoppar = false\n' + _tp   # topoaa
        ext_mod = _tp                        # emref (无 autotoppar)
    tmpl = '''run_dir = "native"
molecules = ["staged_receptor.pdb", "staged_ligand.pdb"]
mode = "local"
ncores = 6
clean = false
[topoaa]
{EXT}[emref]
{EXTM}nemsteps = {NEM}
sampling_factor = 1
contactairs = true
'''.replace('{NEM}', str(a.nemsteps)).replace('{EXT}', ext).replace('{EXTM}', ext_mod)
    for p in top3:
        d = f'{XV}/consensus_top3/refine_{p}'
        os.makedirs(d, exist_ok=True)
        src = f'{emref_dir}/{p}.pdb'
        shutil.copy(src, d + '/derived.pdb')
        rec, lig = [], []
        for l in open(src):
            if l.startswith(('ATOM', 'HETATM')):
                (rec if l[72:76].strip() == 'A' else lig).append(l)
        open(d + '/staged_receptor.pdb', 'w').write(''.join(rec))
        open(d + '/staged_ligand.pdb', 'w').write(''.join(lig))
        open(d + '/workflow.cfg', 'w').write(tmpl)
        print(f'{p}: rec {len(rec)} / lig {len(lig)} atoms')
        r = subprocess.run(f'cd {d} && haddock3 --restart 0 workflow.cfg > run.log 2>&1',
                           shell=True).returncode
        if r != 0:
            sys.exit(f'{p} 精修失败, 见 {d}/run.log')
        print(f'{p} 精修完成')


def cmd_qc(a):
    XV = xdir(a.target, a.seed)
    lib = json.load(open(f'{XV}/lightdock_contact_lib.json'))
    top3 = open(f'{XV}/consensus/top3.txt').read().split()

    def probe_qc(pdb):
        rh = subprocess.run([REDUCE, '-quiet', '-BUILD', '-NOFLIP', pdb],
                            capture_output=True, text=True)
        out = rh.stdout
        nH = sum(1 for l in out.splitlines() if l.startswith(('ATOM', 'HETATM')))
        pr = subprocess.run([PROBE, '-u', '-q', '-mc', '-het', '-once',
                             '-CON', 'ogt1 not water', 'ogt1', '-'],
                            input=out, capture_output=True, text=True)
        bo = cross = hh = 0
        for l in pr.stdout.splitlines():
            if ':bo:' in l:
                bo += 1
                m = re.findall(r'\b([AB])\s+(\d+)\s+\w{3}\b', l)
                if len(m) >= 2:
                    if m[0][0] != m[1][0]: cross += 1
                    else: hh += 1
        open(pdb.replace('.pdb', '_probe.txt'), 'w').write(pr.stdout)
        return 1000.0 * bo / nH if nH else 0.0, cross, hh

    stats = []
    for p in top3:
        base = f'{XV}/consensus_top3/refine_{p}'
        post = f'{base}/native/1_emref/emref_1.pdb'
        cs0, c0, h0 = probe_qc(base + '/derived.pdb')
        cs1, c1, h1 = probe_qc(post)
        rc, lc = contacts_segid(post, cut=a.cut)
        j, ref = best_jaccard(rc, lc, lib)
        stats.append({'pose': p, 'pre_cs': round(cs0, 2), 'post_cs': round(cs1, 2),
                      'pre_cross': c0, 'post_cross': c1,
                      'post_heavy_heavy': h1, 'post_jaccard': round(j, 3)})
        print(f'{p}: cs {cs0:.2f}->{cs1:.2f}  cross {c0}->{c1}  hh->{h1}  J={j:.3f}')

    os.makedirs(f'{XV}/consensus_top3', exist_ok=True)
    json.dump(stats, open(f'{XV}/consensus_top3/qc_stats.json', 'w'), indent=1)
    best = max(stats, key=lambda s: s['post_jaccard'])
    shutil.copy(f"{XV}/consensus_top3/refine_{best['pose']}/native/1_emref/emref_1.pdb",
                f'{XV}/consensus_top3/final_consensus_pose.pdb')
    print(f"FINAL = {best['pose']}  J={best['post_jaccard']}  cross={best['post_cross']}")

    # 原流水线基线
    orig = {'poses': 0}
    cs_l, cross_l = [], []
    for rj in glob.glob(f'{BASE}/complexes/current/{a.target}/seed_{a.seed}/*/result.json'):
        try:
            pj = json.load(open(rj.replace('result.json', 'probe.json')))
        except Exception:
            continue
        if pj.get('status') == 'COMPLETED':
            orig['poses'] += 1
            cs_l.append(pj['whole_complex_clashscore'])
            cross_l.append(pj.get('cross_chain_bad_contact_count'))
    if cs_l:
        orig.update({'clashscore_median': round(float(np.median(cs_l)), 2),
                     'clashscore_min': round(min(cs_l), 2),
                     'cross_median': int(np.median(cross_l)),
                     'cross_min': min(cross_l)})

    summary = {'complex': a.target, 'seed': a.seed,
               'method': 'Jaccard-consensus + HADDOCK constrained refine',
               'refined_poses': stats, 'final_pose': best['pose'],
               'final_post_refine_jaccard': best['post_jaccard'],
               'final_qc': {'post_cs': best['post_cs'],
                            'post_cross_chain_bo': best['post_cross'],
                            'post_heavy_heavy': best['post_heavy_heavy'],
                            'note': 'cs 含 CNS 加氢假象, 判据用 heavy/cross-chain'},
               'original_pipeline': orig,
               'verdict': (f"final cross={best['post_cross']} vs 原中位 "
                           f"{orig.get('cross_median')}/min {orig.get('cross_min')}")}
    json.dump(summary, open(f'{XV}/consensus_top3/qc_summary.json', 'w'),
              indent=1, ensure_ascii=False)
    print('已写 qc_summary.json | final: consensus_top3/final_consensus_pose.pdb')


# ---------------- 方法B基线 (原 LightDock 输出逐姿态 QC, 抽样 probe) ----------------

def _baseline_pose_qc(pdb, n_lig_res):
    """对单姿态跑 reduce(-BUILD)+probe, 统计跨界面坏接触。
    分类优先用 split_chains 的两段 (resid,resname) 集合精确判定(返回顺序
    = 受体段, 配体段): 仅属配体段->L, 仅属受体段->R。split_chains 已去除整分子
    重复(L-A-L-A), 故脂质受体段不再混入配体集。仅当集合歧义(蛋白/脂质编号重叠)时
    兜底: 非标准残基(LIG/辅因子)必属受体->R, 否则按 resid<=n_lig_res。
    返回 (clashscore, cross_bo, heavy_heavy)"""
    try:
        _rec_seg, _lig_seg = split_chains(pdb)
        rec_set = {(r[0], r[1]) for r in _rec_seg}
        lig_set = {(r[0], r[1]) for r in _lig_seg}
    except Exception:
        rec_set = lig_set = None

    def classify(resid, resname):
        if rec_set is not None:
            key = (resid, resname)
            in_l, in_r = key in lig_set, key in rec_set
            if in_l and not in_r:
                return 'L'
            if in_r and not in_l:
                return 'R'
            if resname not in _STD_AA:
                return 'R'                              # 歧义辅因子(LIG)=受体
        return 'L' if resid <= n_lig_res else 'R'       # 兜底: 旧 resid 规则

    rh = subprocess.run([REDUCE, '-quiet', '-BUILD', '-NOFLIP', pdb],
                        capture_output=True, text=True)
    out = rh.stdout
    nH = sum(1 for l in out.splitlines() if l.startswith(('ATOM', 'HETATM')))
    pr = subprocess.run([PROBE, '-u', '-q', '-mc', '-het', '-once',
                         '-CON', 'ogt1 not water', 'ogt1', '-'],
                        input=out, capture_output=True, text=True)
    bo = cross = hh = 0
    for l in pr.stdout.splitlines():
        if ':bo:' in l:
            bo += 1
            m = re.findall(r'\b([A-Za-z0-9])\s+(\d+)\s+(\w{3})\b', l)
            if len(m) >= 2:
                ch = [classify(int(x[1]), x[2]) for x in m[:2]]
                if ch[0] != ch[1]: cross += 1
                else: hh += 1
    return (1000.0 * bo / nH if nH else 0.0), cross, hh


def cmd_baseline(a):
    """方法B基线: 均匀抽样姿态做 reduce+probe QC, 统计落盘 -> 可删 EXP 库"""
    XV = xdir(a.target, a.seed)
    poses_dir = f'{BASE}/complexes/current/{a.target}/seed_{a.seed}'
    exp = sorted(glob.glob(f'{poses_dir}/EXP_*'))
    n_tot = len(exp)
    if not n_tot:
        print(f'{a.target}: 无姿态库, 跳过 baseline'); return
    # 配体残基数: LightDock pose 前部是配体原子(全链名 A), 分界用配体残基数
    ligpdb = f'{BASE}/runs/{a.target}/seed_917_work/lightdock_ligand.pdb'
    lig_res = set()
    for l in open(ligpdb):
        if l.startswith(('ATOM', 'HETATM')):
            lig_res.add(int(l[22:26]))
    n_lig_res = max(lig_res)
    # 均匀抽样
    n = min(a.baseline_n, n_tot)
    stride = max(1, n_tot // n)
    sample = exp[::stride][:n]
    os.makedirs(XV, exist_ok=True)
    print(f'{a.target}: 姿态库 {n_tot}, 均匀抽样 {len(sample)} (stride={stride})')
    rows = []
    for i, p in enumerate(sample):
        pid = os.path.basename(p)
        try:
            cs, cross, hh = _baseline_pose_qc(f'{p}/complex.pdb', n_lig_res)
        except Exception as e:
            print('SKIP', pid, e); continue
        rows.append({'pose': pid, 'clashscore': round(cs, 2),
                     'cross_bo': cross, 'heavy_heavy': hh})
        if (i + 1) % 50 == 0:
            print(f'  {i+1}/{len(sample)}')
    cs_l = [r['clashscore'] for r in rows]
    cr_l = [r['cross_bo'] for r in rows]
    summary = {'complex': a.target, 'seed': a.seed,
               'method': 'Method B: LightDock raw poses + sampled reduce/probe QC',
               'n_poses_total': n_tot, 'n_sampled': len(rows),
               'sampling_stride': stride,
               'clashscore_median': round(float(np.median(cs_l)), 2) if cs_l else None,
               'clashscore_min': round(min(cs_l), 2) if cs_l else None,
               'cross_median': int(np.median(cr_l)) if cr_l else None,
               'cross_min': min(cr_l) if cr_l else None,
               'poses': rows,
               'verdict': '全抽样姿态 formal_validation=NOT_ASSESSED_NOT_PASS'}
    json.dump(summary, open(f'{XV}/lightdock_baseline_qc.json', 'w'),
              indent=1, ensure_ascii=False)
    print(f"baseline: cs中位 {summary['clashscore_median']} (min {summary['clashscore_min']})  "
          f"cross中位 {summary['cross_median']} (min {summary['cross_min']})"
          f" -> {XV}/lightdock_baseline_qc.json")


def cleanup_swarms(a):
    """删除 runs/<target>/seed_<seed>_work/swarm_*/lightdock_*.pdb 聚类前构象,
    以及 gso 中间快照 (gso_0~90.out, 即步数小于最大步数的 gso_*.out)。
    下游真正消费的是 cluster.repr 代表 -> EXP 库 -> lightdock_contact_lib.json,
    这些已固化在 haddock_runs/xval_*/ 中; 采样/导出/聚类均只读最高步数 gso,
    故中间快照在 step5 完成后无用。保留最高步 gso(如 gso_100.out, 断点续算
    判据+可重导出) / cluster.repr / init / setup.json。--keep-swarms 可跳过。"""
    if getattr(a, 'keep_swarms', False):
        print(f'[{a.target}] --keep-swarms: 保留 swarm lightdock_*.pdb'); return False
    rd = f'{BASE}/runs/{a.target}/seed_{a.seed}_work'
    if not os.path.isdir(rd):
        return False
    files = glob.glob(f'{rd}/swarm_*/lightdock_*.pdb')
    # 每个 swarm 只保留步数最大的 gso, 其余为中间快照
    stale_gsos = []
    for d in glob.glob(f'{rd}/swarm_*/'):
        gsos = sorted(glob.glob(d + 'gso_*.out'),
                      key=lambda p: int(re.search(r'gso_(\d+)', p).group(1)))
        stale_gsos.extend(gsos[:-1])   # 最后一个(最高步)保留
    n = len(files); sz = sum(os.path.getsize(f) for f in files)
    ng = len(stale_gsos); szg = sum(os.path.getsize(f) for f in stale_gsos)
    # 双保险: 仅删 swarm_ 目录下 lightdock_ 前缀的 pdb 与非最高步 gso
    for f in files:
        if '/swarm_' in f and os.path.basename(f).startswith('lightdock_'):
            os.remove(f)
    for f in stale_gsos:
        if '/swarm_' in f and re.match(r'gso_\d+\.out$', os.path.basename(f)):
            os.remove(f)
    if n or ng:
        print(f'[{a.target}] 已删 swarm 构象 {n} 个 lightdock_*.pdb '
              f'({sz/1073741824:.1f}G) + {ng} 个 gso 中间快照 ({szg/1048576:.0f}M), '
              f'保留最高步 gso/cluster.repr/init 可重导出')
    return bool(n or ng)


def cleanup_current(a):
    """验证步骤5+方法B产物齐全后删除 complexes/current/<target>(EXP 姿态库)
    及 runs/<target>/seed_<seed>_work/swarm_*/lightdock_*.pdb 聚类前构象。
    gso_100.out / cluster.repr / init 等采样源保留, 姿态可重导出"""
    XV = xdir(a.target, a.seed)
    poses_dir = f'{BASE}/complexes/current/{a.target}/seed_{a.seed}'
    required = [f'{XV}/lightdock_contact_lib.json',
                f'{XV}/seed_reference.txt',
                f'{XV}/consensus_top3/qc_summary.json',
                f'{XV}/consensus_top3/final_consensus_pose.pdb',
                f'{XV}/lightdock_baseline_qc.json']
    missing = [p for p in required if not (os.path.exists(p) and os.path.getsize(p) > 0)]
    if missing:
        print(f'[{a.target}] 清理跳过: 缺产物 {missing}'); return False
    du = subprocess.run(['du', '-sh', poses_dir], capture_output=True, text=True)
    shutil.rmtree(poses_dir)
    # 空父目录一并清理
    try: os.rmdir(os.path.dirname(poses_dir))
    except OSError: pass
    print(f"[{a.target}] 已删姿态库 {poses_dir} ({du.stdout.split()[0] if du.stdout else '?'})")
    # 姿态库删完后, swarm 里的聚类前构象也不再需要, 一并清理
    cleanup_swarms(a)
    return True


def cmd_all(a):
    cmd_prep(a); cmd_rigid(a); cmd_consensus(a); cmd_refine(a); cmd_qc(a)
    cmd_baseline(a)
    if a.keep_poses:
        print(f'[{a.target}] --keep-poses: 保留姿态库, 不清理')
    else:
        cleanup_current(a)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ['prep', 'rigid', 'consensus', 'refine', 'qc', 'baseline', 'all']:
        s = sub.add_parser(name)
        s.add_argument('--target', required=True, help='如 170_GyrA / 148_GyrB')
        s.add_argument('--seed', type=int, default=917,
                       help='随机种子, 同时决定 complexes 目录 seed_N, 默认 917')
        if name in ('prep', 'all'):
            s.add_argument('--receptor', required=True, help='受体 PDB 路径(输入)')
            s.add_argument('--ligand', required=True, help='配体 PDB 路径(输入)')
        if name in ('prep', 'rigid', 'refine', 'all'):
            s.add_argument('--ext-top', dest='ext_top', default=None,
                           help='外部 CNS 拓扑(LIG/RNA 等非标准残基), 如 lipid.top')
            s.add_argument('--ext-param', dest='ext_param', default=None,
                           help='外部 CNS 参数, 如 lipid.param')
        if name in ('baseline', 'all'):
            s.add_argument('--baseline-n', type=int, default=300, dest='baseline_n',
                           help='方法B基线抽样姿态数, 默认 300')
        if name in ('baseline', 'qc'):
            s.add_argument('--keep-swarms', action='store_true', dest='keep_swarms',
                           help='清理时保留 swarm lightdock_*.pdb (默认清)')
        if name == 'all':
            s.add_argument('--keep-poses', action='store_true', dest='keep_poses',
                           help='完成后保留 complexes/current 姿态库(默认验证产物后自动删除)')
        # ---- 可调参数(所有子命令通用, 默认值=已验证配置, 不传即复现) ----
        s.add_argument('--sampling', type=int, default=100,
                       help='rigidbody 采样姿态数, 默认 100')
        s.add_argument('--nemsteps', type=int, default=200,
                       help='emref 精修 MD 步数, 默认 200')
        s.add_argument('--ncores', type=int, default=20, help='HADDOCK 主运行核心数')
        s.add_argument('--npartitions', type=int, default=10,
                       help='rigidbody 分区数, 默认 10')
        s.add_argument('--select', type=int, default=10,
                       help='seletop 保留姿态数(进 emref), 默认 10')
        s.add_argument('--topn', type=int, default=3,
                       help='Jaccard 共识入选姿态数, 默认 3')
        s.add_argument('--cut', type=float, default=5.0,
                       help='界面接触距离阈值 Å, 默认 5.0')
        s.add_argument('--air-chunks', type=int, default=10,
                       help='AIR 表均分块数, 默认 10(保持每行<120字符即可)')
        s.set_defaults(func=globals()[f'cmd_{name}'])
    a = ap.parse_args()
    a.func(a)


if __name__ == '__main__':
    main()
