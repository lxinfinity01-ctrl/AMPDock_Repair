#!/usr/bin/env python3
"""PRODIGY 结合亲和力评估 — 最终复合物的"Vina 式"公认分数。

用法:
  micromamba activate ampdock-haddock3   # 需要 prodigy-prot (已装 2.3.0)
  python3 prodigy_score.py [paths...]    # 不带参数则扫 haddock_runs/xval_*/consensus_top3/final_consensus_pose.pdb

输出: prodigy_final_scores.tsv (complex, dG kcal/mol, 预测 KD, 分子间接触数, 路径)
ΔG 越负结合越强; KD 供报告引用。注意 PRODIGY 基于界面接触统计回归,
适合同批姿态/组合间排序与报告引用,不是物理能量。

v2: 链数防护 — PRODIGY 校准域是 2 链蛋白-蛋白复合物;检测非 2 链时告警
(结果仅供参考),单条运行失败记 FAIL 行而非中断整批。
"""
import argparse, subprocess, glob, re, csv, sys, os

ap = argparse.ArgumentParser(description='PRODIGY ΔG 终评')
ap.add_argument('paths', nargs='*',
                help='待评分复合物 PDB; 缺省扫 haddock_runs/xval_*/consensus_top3/final_consensus_pose.pdb')
ap.add_argument('-o', '--output', default='prodigy_final_scores.tsv',
                help='输出 TSV 路径, 默认 prodigy_final_scores.tsv')
args = ap.parse_args()
paths = args.paths or sorted(glob.glob('haddock_runs/xval_*/consensus_top3/final_consensus_pose.pdb'))


def name_of(p):
    """从路径取复合物名: haddock_runs/xval_170GyrA_seed917/... -> xval_170GyrA_seed917"""
    parts = str(p).split('/')
    for i, s in enumerate(parts):
        if s.startswith('xval_'):
            return '/'.join(parts[:i + 1])
    return parts[0] if len(parts) > 1 else p


rows = []
for p in paths:
    if not os.path.exists(p):
        print(f"WARN 文件不存在, 记 FAIL {p}")
        rows.append([name_of(p), 'FAIL', '', -1, str(p)])
        continue
    chains = {l[21] for l in open(p) if l.startswith(('ATOM', 'HETATM')) and len(l) > 21}
    if len(chains) != 2:
        print(f"WARN {p}: 检测到 {len(chains)} 条链 {sorted(chains)}, "
              f"PRODIGY 校准域为 2 链复合物, 结果仅供参考")
    try:
        out = subprocess.run(['prodigy', p], capture_output=True, text=True).stdout
    except Exception as e:
        print(f"WARN 运行失败({e}), 记 FAIL {p}"); out = ''
    dg = re.search(r'binding affinity \(kcal\.mol-1\):\s+(-?[\d.]+)', out)
    kd = re.search(r'constant \(M\) at [\d.]+˚C:\s+([\d.eE+-]+)', out)
    nc = re.search(r'intermolecular contacts:\s+(\d+)', out)
    if not dg:
        rows.append([name_of(p), 'FAIL', '', -1, p]); continue
    rows.append([name_of(p), float(dg.group(1)),
                 kd.group(1) if kd else '', int(nc.group(1)) if nc else -1, p])
rows.sort(key=lambda r: r[1] if isinstance(r[1], float) else float('inf'))
with open(args.output, 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['complex', 'prodigy_dG_kcal_mol', 'pred_KD_M', 'intermolecular_contacts', 'pose_path'])
    w.writerows(rows)
print(f"{'complex':32s} {'dG':>7s} {'KD':>10s} {'ncon':>5s}")
for t, d, k, n, _ in rows:
    ds = f"{d:7.2f}" if isinstance(d, float) else f"{d:>7s}"
    print(f"{t:26s} {ds} {k:>10s} {n:5d}")
print(f'已写 {args.output}')
