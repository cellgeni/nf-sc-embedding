#!/usr/bin/env bash
# Every test on the Sanger farm, as LSF jobs: the test data from iRODS first (fetch_data.bsub), then the CPU nf-tests
# in shards (run_tests.bsub), the GPU tests (run_gpu_tests.bsub) and the Python tests (run_pytest.bsub), and a summary
# once they have all ended. Run from the repository root:
#
#   tests/scripts/run_tests.sh
#
# Logs and JUnit reports go to tests/logs/<date-time>/, and summary.txt there has a line per report. Environment:
#   SHARDS     CPU jobs (default 6)
#   GPU_QUEUE  the GPU job's queue (default cub22-inference); tiger22-inference and cub22-inference need COSTCODE
#   COSTCODE   their cost code (default s4690); the gpu queue takes none
#   UPDATE     1: update the snapshots and copy those that changed back into the repository
set -euo pipefail

[[ -f main.nf && -d tests/scripts ]] || { echo "run from the repository root" >&2; exit 1; }
shards=${SHARDS:-6}
gpu_queue=${GPU_QUEUE:-cub22-inference}
costcode=${COSTCODE:-s4690}
run=$(date +%Y%m%d-%H%M%S)
logs=tests/logs/$run
mkdir -p "$logs"

submit() {  # bsub's job id
    bsub "$@" | sed -n 's/^Job <\([0-9]*\)>.*/\1/p'
}
account=()
[[ "$gpu_queue" == gpu ]] || account=(-G "$costcode")

fetch=$(submit -J "nft-fetch-$run" -o "$logs/fetch.%J.log" < tests/scripts/fetch_data.bsub)
# -ti: a job waiting on a failed fetch ends at once instead of pending for ever
cpu=$(submit -J "nft-cpu-$run[1-$shards]" -o "$logs/cpu.%J.%I.log" -env "all, N=$shards, LOGS=$logs" \
    -w "done($fetch)" -ti < tests/scripts/run_tests.bsub)
gpu=$(submit -J "nft-gpu-$run" -o "$logs/gpu.%J.log" -q "$gpu_queue" "${account[@]}" -env "all, LOGS=$logs" \
    -w "done($fetch)" -ti < tests/scripts/run_gpu_tests.bsub)
py=$(submit -J "nft-pytest-$run" -o "$logs/pytest.%J.log" -env "all, LOGS=$logs" < tests/scripts/run_pytest.bsub)
summary=$(submit -J "nft-summary-$run" -o "$logs/summary.%J.out" -q normal -n 1 -M 1G -R "select[mem>1G] rusage[mem=1G]" \
    -w "ended($cpu) && ended($gpu) && ended($py)" "python3 tests/scripts/summary.py $logs > $logs/summary.txt")

echo "fetch $fetch, CPU shards $cpu[1-$shards], GPU $gpu ($gpu_queue), pytest $py, summary $summary"
echo "logs in $logs; when job $summary ends: cat $logs/summary.txt"
