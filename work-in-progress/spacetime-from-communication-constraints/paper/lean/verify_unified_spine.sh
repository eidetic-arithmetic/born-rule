#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"
BUILD_DIR="$SCRIPT_DIR/.build"
mkdir -p "$BUILD_DIR"

cd "$REPO_ROOT/tools/lean"

echo "=== 1. Compiling UnifiedSpine.lean (Lean 4.36.0 + Mathlib) ==="
TMP_OLEAN="$BUILD_DIR/UnifiedSpine.olean.tmp.$$"
lake env lean -R "$SCRIPT_DIR" -o "$TMP_OLEAN" "$SCRIPT_DIR/UnifiedSpine.lean"
mv -f "$TMP_OLEAN" "$BUILD_DIR/UnifiedSpine.olean"

echo "=== 2. Kernel replay with leanchecker ==="
LEAN_PATH="$BUILD_DIR:$(lake env printenv LEAN_PATH)" \
  lake env leanchecker UnifiedSpine

echo "=== 3. Running #print axioms and #epoch5_audit ==="
LEAN_PATH="$BUILD_DIR:$(lake env printenv LEAN_PATH)" \
  lake env lean -R "$SCRIPT_DIR" "$SCRIPT_DIR/AuditUnifiedSpine.lean"

touch "$BUILD_DIR/UnifiedSpine.verified"
echo "=== ALL UNIFIED SPINE CHECKS PASSED ==="
