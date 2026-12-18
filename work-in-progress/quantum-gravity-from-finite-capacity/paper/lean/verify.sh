#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

cd "$REPO_ROOT/tools/lean"

echo "=== 1. Compiling QuantumGravityFromArithmetic.lean (Lean 4.36.0 + Mathlib) ==="
lake env lean -R "$SCRIPT_DIR" -o "$OUT/QuantumGravityFromArithmetic.olean" \
  "$SCRIPT_DIR/QuantumGravityFromArithmetic.lean"

echo "=== 2. Kernel replay with leanchecker ==="
LEAN_PATH="$OUT:$(lake env printenv LEAN_PATH)" \
  lake env leanchecker QuantumGravityFromArithmetic

echo "=== 3. Running #print axioms and #epoch5_audit ==="
LEAN_PATH="$OUT:$(lake env printenv LEAN_PATH)" \
  lake env lean -R "$SCRIPT_DIR" "$SCRIPT_DIR/Audit.lean"

echo "=== ALL CHECKS PASSED ==="
