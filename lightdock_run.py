#!/usr/bin/env python3
"""LightDock 采样/导出/聚类 — 参数化包装(替代 README 中的内联 bash 循环)。

在 run 工作目录(含 setup.json receptor.pdb ligand.pdb init/)内分批运行 GSO,
导出每 swarm 代表构象并做 BSAS 聚类。分批执行可断点续算(已完成的 swarm
批次产物保留,重复运行会跳过已存在 gso_<steps>.out 的 swarm)。

用法 (micromamba activate ampdock-lightdock-094):
  # 标准蛋白-肽 (fastdfire), ALL_SURFACE 组合照抄 native_commands.json:
  python3 lightdock_run.py sample --run-dir runs/148_GyrA/seed_917_work \
      --steps 100 --swarms 0:1047 --scoring fastdfire -c 4 --gso-seed 917
  # 非标准分子 (LIG/RNA, 需先打 P1 补丁):
  python3 lightdock_run.py sample --run-dir runs/Lipid_I_vdw_work \
      --steps 100 --swarms 0 --scoring vdw
  # 导出 + 聚类:
  python3 lightdock_run.py export --run-dir runs/148_GyrA/seed_917_work \
      --top 8
  python3 lightdock_run.py cluster --run-dir runs/148_GyrA/seed_917_work
  # 分发代表构象到 complexes 目录:
  python3 lightdock_run.py collect --run-dir runs/148_GyrA/seed_917_work \
      --dest complexes/current/148_GyrA/seed_917 --run-id EXP_99c0abc0925fe0dab30535a7_seed917
"""
import argparse, glob, json, os, re, shutil, subprocess, sys


def swarm_list(spec):
    """"0:1047" 区间(右开) / "0,1,5" 枚举 / "1047" 个数(0..n-1) 三种写法"""
    if ':' in spec:
        a, b = spec.split(':'); return list(range(int(a), int(b)))
    if ',' in spec:
        return [int(x) for x in spec.split(',')]
    return list(range(int(spec)))


def cmd_setup(a):
    """新靶点初始化: 复制输入 PDB 到 --out-dir, 调 lightdock3_setup.py 生成 setup 产物.
    参数默认值照抄已验证 seed_917 原件 native_commands.json 的 setup argv."""
    rd = a.out_dir
    if os.path.exists(f'{rd}/setup.json') and not a.force:
        sys.exit(f'{rd}/setup.json 已存在 — 若要重跑加 --force (会先清空目录)')
    if a.force:
        shutil.rmtree(rd, ignore_errors=True)
    os.makedirs(rd, exist_ok=True)
    for src, dst in ((a.receptor, 'receptor.pdb'), (a.ligand, 'ligand.pdb')):
        if not os.path.exists(src):
            sys.exit(f'输入不存在: {src}')
        shutil.copy(src, os.path.join(rd, dst))
    cmd = (f'lightdock3_setup.py receptor.pdb ligand.pdb --noxt --noh --now '
           f'--seed_points {a.seed_points} -g {a.glowworms} -sd {a.sd} -sr {a.sr}')
    print(f'==== setup @ {rd} ====', cmd, sep='\n')
    r = subprocess.run(cmd, shell=True, cwd=rd)
    if r.returncode != 0:
        sys.exit(f'setup 失败 (exit={r.returncode}); 含 LIG/RNA 时先打 P1 补丁再用 --scoring vdw 采样')
    print(f'完成: {rd}/setup.json init/ swarm_N/ — 之后 sample/export/cluster/collect 以此为 --run-dir')


def cmd_sample(a):
    rd = a.run_dir
    if not os.path.exists(f'{rd}/setup.json'):
        sys.exit(f'缺 {rd}/setup.json — 新靶点先跑 setup 子命令')
    os.makedirs(f'{rd}/swarm_0', exist_ok=True)   # 被清掉后必须重建
    swarms = swarm_list(a.swarms)
    todo = [s for s in swarms
            if not os.path.exists(f'{rd}/swarm_{s}/gso_{a.steps}.out')]
    print(f'共 {len(swarms)} swarm, 待跑 {len(todo)} (已完成的跳过)')
    for start in range(0, len(todo), a.batch):
        batch = todo[start:start + a.batch]
        lst = ' '.join(str(s) for s in batch)
        print(f'==== batch swarms {batch[0]}..{batch[-1]} ====')
        cmd = (f'lightdock3.py setup.json {a.steps} -s {a.scoring} '
               f'-c {a.cpus} -sg {a.gso_seed} -l {lst}')
        print('  ', cmd)
        r = subprocess.run(cmd, shell=True, cwd=rd).returncode
        if r != 0:
            sys.exit(f'swarm 批次失败 exit={r}, 目录 {rd}; 修复后重跑同一命令续算')
    print('采样完成')


def cmd_export(a):
    rd = os.path.abspath(a.run_dir)
    n = 0
    for d in sorted(glob.glob(f'{rd}/swarm_*/')):
        if not glob.glob(d + 'gso_*.out'):
            continue
        sel = None
        for cand in ('selection_bounded_final.out', 'selection_early.out'):
            if os.path.exists(d + cand):
                sel = cand; break
        if sel is None:
            gso = sorted(glob.glob(d + 'gso_*.out'),
                         key=lambda p: int(re.search(r'gso_(\d+)', p).group(1)))
            sel = os.path.basename(gso[-1]) if gso else None
        if sel is None:
            continue
        # gso_*.out 每行一个 glowworm; lgd_cluster_bsas 会对全部姿态找
        # lightdock_<i>.pdb, 因此 top 必须覆盖 setup.json 的 glowworms 数
        n_gw = 0
        setup_p = os.path.join(rd, 'setup.json')
        if os.path.exists(setup_p):
            try:
                n_gw = int(json.load(open(setup_p)).get('glowworms', 0))
            except Exception:
                pass
        if n_gw and a.top < n_gw:
            print(f'  [提示] top={a.top} < glowworms={n_gw}, '
                  f'自动导出全部 {n_gw} 以便 cluster 可用')
            a.top = n_gw
        # lgd_generate_conformations.py 不接受绝对路径,必须在 swarm 目录内
        # 以相对路径调用
        rel = os.path.relpath(rd, d)
        subprocess.run(['lgd_generate_conformations.py', f'{rel}/receptor.pdb',
                        f'{rel}/ligand.pdb', sel, str(a.top),
                        '--setup', f'{rel}/setup.json'], cwd=d, check=True)
        n += 1
    print(f'导出完成: {n} swarms × top{a.top}')


def cmd_cluster(a):
    for d in sorted(glob.glob(f'{a.run_dir}/swarm_*/')):
        gsos = sorted(glob.glob(d + 'gso_*.out'))
        if not gsos:
            continue
        gso = os.path.basename(gsos[-1])
        # lgd_cluster_bsas 会对 gso 中每条姿态找 lightdock_<i>.pdb,
        # 因此聚类前必须已按相同 top 导出全部被引用的构象
        subprocess.run(['lgd_cluster_bsas.py', gso], cwd=d, check=True)
    print('BSAS 聚类完成')


def cmd_collect(a):
    os.makedirs(a.dest, exist_ok=True)
    n = 0
    for d in sorted(glob.glob(f'{a.run_dir}/swarm_*/'),
                    key=lambda p: int(re.search(r'swarm_(\d+)', p).group(1))):
        s = re.search(r'swarm_(\d+)', d).group(1)
        files = []
        if getattr(a, 'repr', False):
            # 只取聚类代表: cluster.repr 每行末列形如 lightdock_186.pdb
            rp = d + 'cluster.repr'
            if os.path.exists(rp):
                for line in open(rp):
                    parts = line.strip().split(':')
                    if parts and parts[-1]:
                        f = d + parts[-1]
                        if os.path.exists(f):
                            files.append(f)
                files.sort()
        else:
            files = sorted(glob.glob(d + 'lightdock_*.pdb'))
        i = 0
        for f in files:
            pid = f'{a.run_id}_s{s}_p{i}'
            dd = os.path.join(a.dest, pid)
            os.makedirs(dd, exist_ok=True)
            shutil.copy(f, os.path.join(dd, 'complex.pdb'))
            i += 1; n += 1
    print(f'分发完成: {n} 个姿态 -> {a.dest}')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)

    p = sub.add_parser('setup', help='新靶点初始化(生成 setup.json/init/swarm_N)')
    p.add_argument('--receptor', required=True, help='受体 PDB(标准氨基酸, 链名勿与配体重复)')
    p.add_argument('--ligand', required=True, help='配体 PDB')
    p.add_argument('--out-dir', required=True, help='run 工作目录, 如 runs/新靶点/seed_917')
    p.add_argument('--seed-points', type=int, default=917, help='--seed_points 起始姿态随机种子(非 swarm 数; swarm 数由受体表面积/sd 决定)')
    p.add_argument('--glowworms', type=int, default=200, help='-g, 每 swarm glowworm 数')
    p.add_argument('--sd', type=int, default=50, help='-sd 随机点生成种子')
    p.add_argument('--sr', type=int, default=10, help='-sr 刚体最大位移步长')
    p.add_argument('--force', action='store_true', help='out-dir 已有 setup.json 时强制重跑(先清空)')

    p = sub.add_parser('sample', help='分批 GSO 模拟(断点续算)')
    p.add_argument('--run-dir', required=True, help='工作目录(含 setup.json)')
    p.add_argument('--steps', type=int, default=100, help='GSO 步数, 默认 100')
    p.add_argument('--swarms', default='0:1',
                   help='swarm 范围 "0:1047" / 枚举 "0,1,5" / 个数 "15", 默认 0:1')
    p.add_argument('--scoring', default='fastdfire', choices=['fastdfire', 'vdw', 'dfire'],
                   help='评分函数; 非标准分子(LIG/RNA)必须 vdw 且先打 P1 补丁')
    p.add_argument('-c', '--cpus', type=int, default=4)
    p.add_argument('--gso-seed', type=int, default=917, help='-sg 随机种子')
    p.add_argument('--batch', type=int, default=16, help='每批 swarm 数(控内存), 默认 16')

    for name, help_ in [('export', '导出代表构象'), ('cluster', 'BSAS 聚类')]:
        q = sub.add_parser(name, help=help_)
        q.add_argument('--run-dir', required=True)
    sub.choices['export'].add_argument('--top', type=int, default=8,
                                       help='每 swarm 导出前 N 姿态, 默认 8')

    q = sub.add_parser('collect', help='分发代表构象到 complexes')
    q.add_argument('--run-dir', required=True)
    q.add_argument('--dest', required=True, help='目标目录, 如 complexes/current/148_GyrA/seed_917')
    q.add_argument('--run-id', required=True, help='姿态 ID 前缀, 如 EXP_xxx_seed917')
    q.add_argument('--repr', action='store_true',
                   help='只收集 cluster.repr 里的聚类代表(推荐, 库规模缩小 ~10 倍)')

    a = ap.parse_args()
    {'setup': cmd_setup, 'sample': cmd_sample, 'export': cmd_export,
     'cluster': cmd_cluster, 'collect': cmd_collect}[a.cmd](a)


if __name__ == '__main__':
    main()
