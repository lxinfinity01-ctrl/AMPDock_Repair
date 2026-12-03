#!/usr/bin/env bash
# LightDock 0.9.4 环境安装 + 自检
#
# 用法:
#   micromamba activate ampdock-lightdock-094
#   bash software/install_lightdock.sh
#
# 输出: 逐步 [n/N] 进度 + 每步 ✔/✘ 结果 + 末尾汇总表
# 退出码: 0 = 全部通过, 1 = 某步失败(会打印失败步骤名与日志尾部)
set -euo pipefail
cd "$(dirname "$0")"

# ---------- 输出辅助 ----------
if [ -t 1 ]; then B=$'\e[1m'; G=$'\e[32m'; R=$'\e[31m'; C=$'\e[36m'; N=$'\e[0m'
else B=""; G=""; R=""; C=""; N=""; fi

LOG="$(mktemp)"; trap 'rm -f "$LOG"' EXIT
TOTAL=6; CUR=0
step() { CUR=$((CUR+1)); printf '\n%s▶ [%d/%d] %s%s\n' "$B" "$CUR" "$TOTAL" "$1" "$N"; }
ok()   { printf '  %s✔%s %s\n' "$G" "$N" "$1"; }
bad()  { printf '  %s✘ %s 失败%s\n' "$R" "$1" "$N"
         echo "  ---- 命令输出尾部 ----"
         sed 's/^/  | /' "$LOG" | tail -15
         echo "  ----------------------"
         printf '%s安装未完成,请修复上面错误后重跑。%s\n' "$R" "$N"
         exit 1; }
run()  { local d="$1"; shift; if ! "$@" >"$LOG" 2>&1; then bad "$d"; fi; }
ver()  { python -c "from importlib.metadata import version; print(version('$1'))" 2>/dev/null || echo "?"; }

printf '%s== LightDock 0.9.4 安装自检 ==%s\n' "$B" "$N"
printf '   环境: %s | Python: %s\n' "${CONDA_DEFAULT_ENV:-${MAMBA_DEFAULT_ENV:-未激活}}" "$(python -V 2>&1)"

# ---------- 1. Python 版本 ----------
step "检查 Python 版本 (要求 3.10)"
run "Python 版本检查" python -c \
  'import sys; assert sys.version_info[:2]==(3,10), "需要 Python 3.10; 请先 micromamba activate ampdock-lightdock-094"'
ok "$(python -V 2>&1)"

# ---------- 2. pinned 依赖 ----------
step "安装 pinned 依赖 (requirements-lightdock.txt)"
run "pip install -r requirements-lightdock.txt" \
  python -m pip install --no-build-isolation -r requirements-lightdock.txt
ok "numpy $(ver numpy) / scipy $(ver scipy) / ProDy $(ver ProDy) / biopython $(ver biopython) / freesasa $(ver freesasa)"

# ---------- 3. lightdock 本体 ----------
step "安装 lightdock==0.9.4"
run "pip install lightdock==0.9.4" \
  python -m pip install --no-build-isolation 'lightdock==0.9.4'
ok "lightdock $(ver lightdock)"

# ---------- 4. 依赖一致性 ----------
step "pip 依赖一致性检查"
run "pip check" python -m pip check
ok "$(python -m pip check 2>&1 | tail -1)"

# ---------- 5. 命令行入口 ----------
step "命令行入口自检"
run "lightdock3_setup.py --help" lightdock3_setup.py --help
run "lightdock3.py --help" lightdock3.py --help
ok "lightdock3_setup.py / lightdock3.py 可执行"

# ---------- 6. 评分函数 ----------
step "评分函数自检 (fastdfire/DFIRE)"
run "导入 DFIRE" python -c \
  'from lightdock.scoring.fastdfire.driver import DFIRE; import lightdock.scoring.dfire'
ok "DFIRE 评分模块可导入"

# ---------- 汇总 ----------
printf '\n%s════════ 全部通过 (%d/%d) ════════%s\n' "$G" "$TOTAL" "$TOTAL" "$N"
printf '%s%-14s %s%s\n' "$C" "组件" "版本" "$N"
printf '%-14s %s\n' "lightdock" "$(ver lightdock)"
printf '%-14s %s\n' "python" "$(python -c 'import sys;print(".".join(map(str,sys.version_info[:3])))')"
printf '%-14s %s\n' "numpy" "$(ver numpy)"
printf '%-14s %s\n' "scipy" "$(ver scipy)"
printf '%-14s %s\n' "ProDy" "$(ver ProDy)"
printf '%-14s %s\n' "biopython" "$(ver biopython)"
printf '%-14s %s\n' "freesasa" "$(ver freesasa)"
printf '\n下一步: 按 README 运行 lightdock3_setup.py / lightdock3.py 对接流程。\n'
