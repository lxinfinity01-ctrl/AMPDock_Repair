#!/usr/bin/env bash
set -eu

micro="$HOME/.local/bin/micromamba"
if [ ! -x "$micro" ]; then
  echo "缺少可执行文件 $micro" >&2
  exit 1
fi

read -r -d '' check_commands <<'EOF' || true
for tool in "$@"; do
  if ! command -v "$tool" >/dev/null; then
    echo "缺少命令 $tool" >&2
    exit 1
  fi
done
EOF

"$micro" run -n ampdock-lightdock-094 bash -c "$check_commands" check \
  python3 lightdock3_setup.py lightdock3.py lgd_generate_conformations.py lgd_cluster_bsas.py
echo "LightDock 命令可用"
"$micro" run -n ampdock-haddock3 bash -c "$check_commands" check python3 haddock3 prodigy
"$micro" run -n ampdock-haddock3 python3 -c 'import numpy; from scipy.spatial import cKDTree'
echo "HADDOCK、PRODIGY 及 Python 依赖可用"

for tool in "$HOME/.local/opt/reduce/bin/reduce" "$HOME/.local/opt/probe-bin/probe"; do
  if [ ! -x "$tool" ]; then
    echo "缺少可执行文件 $tool" >&2
    exit 1
  fi
done
echo "Reduce 和 Probe 可用"
