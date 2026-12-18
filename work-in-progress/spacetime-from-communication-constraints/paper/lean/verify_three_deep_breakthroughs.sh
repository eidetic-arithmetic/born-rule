#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"
BUILD_DIR="$SCRIPT_DIR/.build"
mkdir -p "$BUILD_DIR"

cd "$REPO_ROOT/tools/lean"

echo "=== 1. Compiling ThreeDeepBreakthroughs.lean (Lean 4.36.0 + Mathlib) ==="
TMP_OLEAN="$BUILD_DIR/ThreeDeepBreakthroughs.olean.tmp.$$"
lake env lean -R "$SCRIPT_DIR" -o "$TMP_OLEAN" "$SCRIPT_DIR/ThreeDeepBreakthroughs.lean"
mv -f "$TMP_OLEAN" "$BUILD_DIR/ThreeDeepBreakthroughs.olean"

echo "=== 2. Kernel replay with leanchecker ==="
LEAN_PATH="$BUILD_DIR:$(lake env printenv LEAN_PATH)" \
  lake env leanchecker ThreeDeepBreakthroughs

echo "=== 3. Running #print axioms and #epoch5_audit ==="
LEAN_PATH="$BUILD_DIR:$(lake env printenv LEAN_PATH)" \
  lake env lean -R "$SCRIPT_DIR" "$SCRIPT_DIR/AuditThreeDeepBreakthroughs.lean"

touch "$BUILD_DIR/ThreeDeepBreakthroughs.verified"
echo "=== ALL THREE DEEP BREAKTHROUGHS CHECKS PASSED ==="
