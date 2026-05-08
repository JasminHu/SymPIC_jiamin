#!/usr/bin/env bash
# run_cpu.sh — 运行 SymPIC 仿真并执行后处理对比
#
# 用法:
#   ./run_cpu.sh [ranks]
#
# 参数:
#   ranks   MPI 进程数，默认为 1（单进程）
#
# 环境变量（均可选，有默认值）:
#   SYMPIC_BIN   sympic 可执行文件路径，默认 ../../sympic
#   CASE_FILE    输入 case 文件名，默认 test.ss
#   LOG_FILE     日志输出路径，默认 run.log（与本脚本同目录）
#   STDLIB       Scheme 标准库路径，默认 ../../stdlib.scm
#   OMP_NUM_THREADS  OpenMP 线程数，默认 1
#   REF_DIR      merge_and_compare.py 使用的参考数据目录，
#                默认 /home/xiasy/codes/symPIC/SymPIC_PSCMC-my/ibw_fast_test_ref/post
#
# 行为:
#   1. 检查 sympic 二进制和 STDLIB 是否存在
#   2. 运行仿真，stdout/stderr 同时输出到终端和 run.log
#   3. 仿真完成后自动执行 merge_and_compare.py，结果追加到 run.log
#   4. 若仿真失败则以仿真退出码退出，否则以 merge_and_compare.py 退出码退出
#
# 示例:
#   ./run_cpu.sh                          # 单进程，默认参数
#   ./run_cpu.sh 4                        # 4 个 MPI 进程
#   CASE_FILE=cyclone.ss ./run_cpu.sh     # 指定 case 文件
#   OMP_NUM_THREADS=4 ./run_cpu.sh 2      # 2 MPI 进程 × 4 OMP 线程
#   SYMPIC_BIN=/path/to/sympic ./run_cpu.sh
#
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "$here/../.." && pwd)"

sympic_bin="${SYMPIC_BIN:-$repo_root/sympic}"
case_file="${CASE_FILE:-test.ss}"
log_file="${LOG_FILE:-$here/run.log}"

ranks="${1:-1}"
omp_threads="${OMP_NUM_THREADS:-1}"

# ---------- environment variables ----------
export STDLIB="${STDLIB:-$repo_root/stdlib.scm}"
export OMP_NUM_THREADS="$omp_threads"

# Optional: SCMC runtime paths (used when sympic invokes the compiler)
if [[ -d "$repo_root/third_party/PSCMC/source" ]]; then
  export SCMC_ROOT="${SCMC_ROOT:-$repo_root/third_party/PSCMC/source/runtime_passes}"
  export SCMC_COMPILE_ROOT="${SCMC_COMPILE_ROOT:-$repo_root/third_party/PSCMC/source}"
fi
# ------------------------------------------

if [[ ! -x "$sympic_bin" ]]; then
  echo "Error: sympic binary not found or not executable: $sympic_bin" >&2
  echo "Hint: build it in repo root, or set SYMPIC_BIN=/path/to/sympic" >&2
  exit 2
fi

if [[ ! -f "$STDLIB" ]]; then
  echo "Error: STDLIB does not exist: $STDLIB" >&2
  echo "Hint: export STDLIB=/absolute/path/to/stdlib.scm" >&2
  exit 2
fi

if [[ ! -f "$here/$case_file" ]]; then
  echo "Error: case file not found: $here/$case_file" >&2
  echo "Hint: set CASE_FILE=... or run from runCases/test/ directory" >&2
  exit 2
fi

cd "$here"

echo "=== run_test.sh ==="
echo "  sympic : $sympic_bin"
echo "  case   : $case_file"
echo "  STDLIB : $STDLIB"
echo "  ranks  : $ranks"
echo "  OMP    : $OMP_NUM_THREADS"
echo "==================="

run_and_log() {
  "$@" 2>&1 | tee "$log_file"
  return "${PIPESTATUS[0]}"
}

run_post() {
  local sim_exit=$1
  echo "" | tee -a "$log_file"
  echo "=== merge_and_compare.py ===" | tee -a "$log_file"
  python3 "$here/merge_and_compare.py" 2>&1 | tee -a "$log_file"
  local post_exit=${PIPESTATUS[0]}
  if (( sim_exit != 0 )); then exit $sim_exit; fi
  exit $post_exit
}

if (( ranks <= 1 )); then
  run_and_log "$sympic_bin" "$case_file"
  run_post $?
fi

if command -v mpirun >/dev/null 2>&1; then
  if [[ "${OMPI_ALLOW_RUN_AS_ROOT:-}" != "1" && "$(id -u)" == "0" ]]; then
    export OMPI_ALLOW_RUN_AS_ROOT=1
    export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
  fi
  run_and_log mpirun -n "$ranks" "$sympic_bin" "$case_file"
  run_post $?
fi

if command -v mpiexec >/dev/null 2>&1; then
  run_and_log mpiexec -n "$ranks" "$sympic_bin" "$case_file"
  run_post $?
fi

echo "Error: ranks=$ranks but neither mpirun nor mpiexec found in PATH." >&2
echo "Hint: install an MPI runtime, or run with ranks=1." >&2
exit 2
