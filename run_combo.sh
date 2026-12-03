#!/bin/bash
# 单组合串行驱动: 步骤1~6 (LightDock 采样 -> 导出 -> 聚类 -> 分发 -> consensus_refine all)
# 方法A = consensus_refine (Jaccard 共识+HADDOCK 精修), 方法B = baseline 300 姿态 QC
# 完成后 consensus_refine 自动清理 swarm 中间文件, 避免磁盘堆积
# 用法: bash run_combo.sh <pair>          # pair 如 170aa_YejM
#       bash run_combo.sh                 # 不带参数 = 串行跑全部待跑组合
set -u
cd "$(dirname "$0")"
LOGD=logs/combo_20261117; mkdir -p "$LOGD"
MICRO=$HOME/.local/bin/micromamba
AUD=runs/blocker_audit_20261112

rec_for() {
  case "$1" in
    MexB) echo "$AUD/haddock_MexB/receptor.pdb";;
    YejM) echo "$AUD/YejM/receptor.pdb";;
    *) echo "UNKNOWN_TARGET"; return 1;;
  esac
}

cand_for() {
  case "$1" in
    170aa_*) echo 170aa_A0A174V0N9;;
    286aa_*) echo 286aa_A6L8X9;;
    148aa_*) echo 148aa_A6KYH6;;
  esac
}

run_one() {
  local pair=$1 T=${1#*aa_} REC LIG work NS RID
  REC=$(rec_for "$T") || { echo "[$pair] 未知靶点 $T"; return 1; }
  LIG="structures/candidates/$(cand_for "$pair")/run_input_candidate.pdb"
  work="runs/$pair/seed_917_work"

  echo "[$pair] ==== start $(date +%F' '%T)"
  # 步骤1: setup (幂等: 已有 setup.json 则跳过)
  if [ ! -f "$work/setup.json" ]; then
    mkdir -p "runs/$pair"
    $MICRO run -n ampdock-lightdock-094 \
      python3 lightdock_run.py setup --receptor "$REC" --ligand "$LIG" \
      --out-dir "$work" > "$LOGD/$pair.setup.log" 2>&1 \
      || { echo "[$pair] SETUP FAIL (见 $LOGD/$pair.setup.log)"; return 1; }
  fi
  NS=$(ls -d "$work"/swarm_* 2>/dev/null | wc -l)
  echo "[$pair] swarms=$NS 已完成=$(find "$work"/swarm_* -name gso_100.out 2>/dev/null | wc -l)"

  # 步骤2: 采样 (断点续算, 已完成 swarm 自动跳过)
  $MICRO run -n ampdock-lightdock-094 \
    python3 lightdock_run.py sample --run-dir "$work" \
    --steps 100 --swarms "0:$NS" --scoring fastdfire -c 4 --gso-seed 917 \
    > "$LOGD/$pair.sample.log" 2>&1 \
    || { echo "[$pair] SAMPLE FAIL (见 $LOGD/$pair.sample.log)"; return 1; }

  # 步骤3: 导出 + 聚类
  $MICRO run -n ampdock-lightdock-094 \
    python3 lightdock_run.py export --run-dir "$work" --top 8 \
    > "$LOGD/$pair.export.log" 2>&1 \
    || { echo "[$pair] EXPORT FAIL"; return 1; }
  $MICRO run -n ampdock-lightdock-094 \
    python3 lightdock_run.py cluster --run-dir "$work" \
    > "$LOGD/$pair.cluster.log" 2>&1 \
    || { echo "[$pair] CLUSTER FAIL"; return 1; }

  # 步骤4: 分发代表构象
  RID="EXP_$(echo -n "$pair" | md5sum | cut -c1-16)_seed917"
  $MICRO run -n ampdock-lightdock-094 \
    python3 lightdock_run.py collect --run-dir "$work" \
    --dest "complexes/current/$pair/seed_917" --run-id "$RID" --repr \
    > "$LOGD/$pair.collect.log" 2>&1 \
    || { echo "[$pair] COLLECT FAIL"; return 1; }

  # 步骤5~6: 方法A(共识+精修) + 方法B(baseline), 完成后自动清 swarm
  $MICRO run -n ampdock-haddock3 \
    python3 consensus_refine.py all --target "$pair" --seed 917 \
    --receptor "$REC" --ligand "$LIG" \
    > "$LOGD/$pair.step5.log" 2>&1 \
    || { echo "[$pair] STEP5 FAIL (见 $LOGD/$pair.step5.log)"; return 1; }

  # 终评 PRODIGY
  $MICRO run -n ampdock-haddock3 python3 prodigy_score.py \
    >> "$LOGD/prodigy_all.log" 2>&1 || echo "[$pair] PRODIGY FAIL (不影响后续)"

  echo "[$pair] ==== ALL DONE $(date +%F' '%T)"
}

COMBOS=(170aa_YejM 170aa_MexB 286aa_YejM 286aa_MexB)
if [ $# -ge 1 ]; then
  run_one "$1"
else
  for pair in "${COMBOS[@]}"; do
    run_one "$pair"
  done
  echo "==== 全部队列完成 $(date +%F' '%T)"
fi
