#!/usr/bin/env bash
set -euo pipefail

study=$(cd "$(dirname "$0")" && pwd)
archive=$(realpath "$1")
instrument=$(realpath "$2")
shift 2
backend=$1
variant=$2
label=$3
mode=$4

export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export JULIA_LOAD_PATH="@:$instrument:@stdlib"
export AOS_PREFIX_VARIANT="$variant"
export AOS_SAVE_FIELDS="${AOS_SAVE_FIELDS:-0}"
mkdir "$archive/$label"
export AOS_RUN_DIRECTORY="$archive/$label"
run="$AOS_RUN_DIRECTORY"

case "$backend" in
  cuda) env_backend=cuda; core=4 ;;
  amdgpu)
    env_backend=amd; core=6
    export HSA_OVERRIDE_GFX_VERSION=10.3.0
    export LD_LIBRARY_PATH=/opt/rocm/lib
    ;;
  cpu) env_backend=cpu; core=6 ;;
esac

julia_command=(julia --startup-file=no --project="$archive/$variant-$env_backend-env"
  "$study/replay.jl" "$backend" "$archive/simulations")
case "$mode" in
  cpu) command=("${julia_command[@]}") ;;
  timing) command=("${julia_command[@]}" timing "$5") ;;
  trace)
    if [[ $backend == cuda ]]; then
      command=(nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none
        --cuda-graph-trace=node --capture-range=cudaProfilerApi --capture-range-end=stop
        -o "$run/device" "${julia_command[@]}" trace)
    else
      command=(rocprofv3 --hip-trace --kernel-trace --marker-trace
        --selected-regions --output-format csv --output-directory "$run" --output-file device
        -- "${julia_command[@]}" trace)
    fi
    ;;
esac

{
  date -u +'%FT%T start'
  printf 'variant=%q cores=%q JULIA_LOAD_PATH=%q ' "$variant" "$core" "$JULIA_LOAD_PATH"
  printf '%q ' "${command[@]}"
  printf '\n'
} > "$run/order.log"
status=0
taskset -c "$core" "${command[@]}" > "$run/run.toml" 2> "$run/run.log" || status=$?
printf '%s exit=%d\n' "$(date -u +'%FT%T')" "$status" >> "$run/order.log"
exit "$status"
