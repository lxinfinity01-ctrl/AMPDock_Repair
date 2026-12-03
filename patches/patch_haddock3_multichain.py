#!/usr/bin/env python3
"""haddock3 多链受体 mol_fix_origin_N 缺陷补丁(可重放,幂等)。

背景: haddock3 Python 端只按**分子数**扩展 CNS 变量 mol_fix_origin_1..2 /
mol_shape_1..2,而 CNS 模板按**链数** (ncomponents = 受体总链数+配体链数)
循环引用这些变量。受体为多链 (如 BamA 6 链 → ncomponents=7) 时 CNS 引用
mol_fix_origin_3..7 未定义 → Symbol-not-found 中止。用户 cfg 显式补
mol_fix_origin_3.. 又被 schema 拒绝 (超出分子数)。

补丁: 在每个模块 CNS 的 `evaluate ($data.ncomponents=$ncomponents)` 之后
插入初始化循环,为超出分子数的链默认 mol_fix_origin_N=false /
mol_shape_N=false。已被 BamA (6 链受体) rigidbody 20/20 模型实测验证。

覆盖模块: rigidbody / emref / flexref / mdref (refinement+sampling 常用四模块;
其余 cgtoaa/separate/rotation180 等如报同类错,把模块名加进 MODULES 即可)。

用法(在 ampdock-haddock3 激活后):
    python3 software/patch_haddock3_multichain.py

重建 conda/micromamba 环境后需重跑本脚本。原版备份 *.bak(已存在则不覆盖)。
建议上游报 issue: haddock3 变量扩展应按 ncomponents 而非分子数。
"""
import os
import haddock

MARK = "! PATCH(blocker-audit): default mol_fix_origin_N / mol_shape_N for chains beyond molecule count"
INJECT = f"""{MARK}
evaluate ($mfoc = 2)
while ($mfoc < $data.ncomponents) loop initmfo
    evaluate ($mfoc = $mfoc + 1)
    eval($mol_fix_origin_$mfoc = false)
    eval($mol_shape_$mfoc = false)
end loop initmfo"""

ANCHOR = "evaluate ($data.ncomponents=$ncomponents)"
MODULES = [
    "modules/sampling/rigidbody/cns/rigidbody.cns",
    "modules/refinement/emref/cns/emref.cns",
    "modules/refinement/flexref/cns/flexref.cns",
    "modules/refinement/mdref/cns/mdref.cns",
]

base = os.path.dirname(haddock.__file__)
for rel in MODULES:
    p = os.path.join(base, rel)
    src = open(p).read()
    if MARK in src:
        print(f"already patched: {p}")
        continue
    if ANCHOR not in src:
        raise SystemExit(f"FATAL: 插入点不存在, haddock3 版本可能不同, 请人工核对 {p}")
    bak = p + ".bak"
    if not os.path.exists(bak):
        open(bak, "w").write(src)  # 只保留最初原件
    open(p, "w").write(src.replace(ANCHOR, ANCHOR + "\n\n" + INJECT, 1))
    print(f"patched: {p}\nbackup : {bak}")
