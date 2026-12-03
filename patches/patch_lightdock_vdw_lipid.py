#!/usr/bin/env python3
"""LightDock vdw scorer 脂质支持 patch(可重放,幂等)。

背景: fastdfire/dfire 硬编码拒非标准残基(LIG),LightDock 自带 vdw scorer
的 amber 类型表同样查不到 `LIG-*` → KeyError。本脚本给 vdw/driver.py 加
元素回退: atom_id 不在 amber 表时按元素映射 amber 类型(C→CT, N→N, O→OH,
P→P, S→SH, H→HC, 卤素→CT), charge=0。标准蛋白路径不受影响(fallback 仅
在表 miss 时触发)。

用法(在 ampdock-lightdock-094 激活后):
    python3 software/patch_lightdock_vdw_lipid.py

重建 conda/micromamba 环境后需重跑本脚本。原版备份为 driver.py.bak
(若已存在则不再覆盖,保留最初原件)。
"""
import os
import lightdock
import lightdock.scoring.vdw.driver as drv

p = drv.__file__
src = open(p).read()
MARK = "PATCH(lipid-support)"
if MARK in src:
    print(f"already patched: {p}")
    raise SystemExit(0)

OLD = '''            atom_id = "%s-%s" % (res_name, atom_name)
            atom.amber_type = amber.amber_types[atom_id]
            atom.charge = amber.charges[atom_id]
            atom.mass = amber.masses[atom.amber_type]
            atom.vdw_energy = vdw.vdw_energy[atom.amber_type]
            atom.vdw_radius = vdw.vdw_radii[atom.amber_type]'''

NEW = '''            atom_id = "%s-%s" % (res_name, atom_name)
            if atom_id in amber.amber_types:
                atom.amber_type = amber.amber_types[atom_id]
                atom.charge = amber.charges[atom_id]
            else:
                # PATCH(lipid-support): element-based fallback for non-standard
                # residues (e.g. LIG) so vdw scoring works on any molecule
                nm = atom.name.strip().upper()
                elem = nm[:2] if nm[:2] in ("CL", "BR") else nm[0]
                elem_map = {
                    "C": "CT", "N": "N", "O": "OH", "P": "P", "S": "SH",
                    "H": "HC", "F": "CT", "CL": "CT", "BR": "CT", "I": "CT",
                }
                atom.amber_type = elem_map.get(elem, "CT")
                atom.charge = 0.0
            atom.mass = amber.masses.get(atom.amber_type, 12.0)
            atom.vdw_energy = vdw.vdw_energy[atom.amber_type]
            atom.vdw_radius = vdw.vdw_radii[atom.amber_type]'''

if OLD not in src:
    raise SystemExit(f"FATAL: 原代码块不匹配,lightdock 版本可能不同,请人工核对 {p}")

bak = p + ".bak"
if not os.path.exists(bak):
    open(bak, "w").write(src)  # 只保留最初原件
open(p, "w").write(src.replace(OLD, NEW))
print(f"patched: {p}\nbackup : {bak}")
