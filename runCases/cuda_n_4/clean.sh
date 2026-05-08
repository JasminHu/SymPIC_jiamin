#!/usr/bin/env bash
# clean.sh — 清理计算输出文件和子文件夹，仅保留 .ss / .sh / .py 文件
#
# 用法:
#   ./clean.sh          # 预览将删除的内容（dry-run，不实际删除）
#   ./clean.sh --force  # 确认删除
#
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

dry_run=true
if [[ "${1:-}" == "--force" ]]; then
  dry_run=false
fi

mapfile -t files_to_delete < <(
  find "$here" -maxdepth 1 -type f \
    ! -name "*.ss" \
    ! -name "*.sh" \
    ! -name "*.py"
)

mapfile -t dirs_to_delete < <(
  find "$here" -maxdepth 1 -mindepth 1 -type d
)

if [[ ${#files_to_delete[@]} -eq 0 && ${#dirs_to_delete[@]} -eq 0 ]]; then
  echo "Nothing to clean."
  exit 0
fi

if [[ ${#files_to_delete[@]} -gt 0 ]]; then
  echo "Files to be removed:"
  for f in "${files_to_delete[@]}"; do
    echo "  $(basename "$f")"
  done
fi

if [[ ${#dirs_to_delete[@]} -gt 0 ]]; then
  echo "Directories to be removed:"
  for d in "${dirs_to_delete[@]}"; do
    echo "  $(basename "$d")/"
  done
fi

if $dry_run; then
  echo ""
  echo "Dry-run mode. Run with --force to actually delete."
else
  echo ""
  for f in "${files_to_delete[@]}"; do
    rm -f "$f"
    echo "Removed: $(basename "$f")"
  done
  for d in "${dirs_to_delete[@]}"; do
    rm -rf "$d"
    echo "Removed: $(basename "$d")/"
  done
  echo "Done."
fi
