#!/bin/bash
# Reproduce all experiments of the paper: 9 benchmark functions (F1-F9) and
# 5 WSN multi-target localization problems, each repeated for 25 independent runs.
#
# Usage:  scripts/run_all.sh [parallel_jobs] [runs]
#   parallel_jobs : number of runs executed concurrently (default 4)
#   runs          : independent runs per problem (default 25)
# Env:    EIGEN_INC  path to the Eigen headers if they are not on the include path
#         RESULTS    results directory (default results)
#
# Raw logs go to results/raw/{benchmark,wsn}/ (one file per run, same format as
# the program's normal output). Finished runs are skipped on re-launch, so the
# script can be resumed. Summarize with: python3 scripts/summarize.py
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
JOBS="${1:-4}"
RUNS="${2:-25}"

INC=""
if [ -n "${EIGEN_INC:-}" ]; then INC="-I $EIGEN_INC"; fi
for d in /opt/homebrew/include/eigen3 /usr/include/eigen3 /usr/local/include/eigen3; do
    if [ -z "$INC" ] && [ -d "$d" ]; then INC="-I $d"; fi
done

cd "$ROOT/main"
g++ -std=c++11 -O2 $INC CCSA_DES.cpp ../Benchmarks/Benchmarks.cpp ../Benchmarks/WSN_Benchmarks.cpp -o ccsa_des
g++ -std=c++11 -O2 $INC CCSA_DES_wsn.cpp ../Benchmarks/WSN_Benchmarks.cpp ../Benchmarks/Benchmarks.cpp -o ccsa_des_wsn

RAW="$ROOT/${RESULTS:-results}/raw"
mkdir -p "$RAW/benchmark" "$RAW/wsn" "$RAW/stdout"

BENCH="F1 F2 F3 F4 F5 F6 F7 F8 F9"
WSN="WSN_location_RSS_3d_16s_10t WSN_location_RSS_3d_16s_20t WSN_location_RSS_3d_16s_30t WSN_location_RSS_3d_16s_40t WSN_location_RSS_3d_16s_50t"

run_one() {   # prog exid problem run seed outdir
    local prog=$1 exid=$2 f=$3 r=$4 seed=$5 out=$6
    local done="$out/${f}_${r}.done"
    [ -f "$done" ] && return 0
    rm -f "$out/${exid}_CCSA-DES_${f}_${r}" "$out/${exid}_CCSA-DES_${f}_${r}_res"
    if ./"$prog" "$f" "$r" "$seed" "$out" > "$RAW/stdout/${f}_${r}.txt" 2>&1; then
        touch "$done"
    else
        echo "FAILED $f run $r" >&2
    fi
}
export -f run_one
export RAW

{
    i=0
    for f in $BENCH; do
        i=$((i+1))
        for ((r=0; r<RUNS; r++)); do echo "ccsa_des ex01 $f $r $((1000*i+r)) $RAW/benchmark"; done
    done
    i=0
    for w in $WSN; do
        i=$((i+1))
        for ((r=0; r<RUNS; r++)); do echo "ccsa_des_wsn ex02 $w $r $((100000+1000*i+r)) $RAW/wsn"; done
    done
} | xargs -P "$JOBS" -L 1 bash -c 'run_one "$@"' _

echo "all runs finished"
