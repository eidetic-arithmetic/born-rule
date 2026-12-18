#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="$SCRIPT_DIR/.build"
mkdir -p "$BUILD_DIR"

verify_if_stale() {
  local mod="$1"
  local script="$2"
  local src="$SCRIPT_DIR/$mod.lean"
  local stamp="$BUILD_DIR/$mod.verified"
  local olean="$BUILD_DIR/$mod.olean"
  if [[ -f "$stamp" && -f "$olean" && "$stamp" -nt "$src" && "${FORCE_REBUILD:-0}" != "1" ]]; then
    echo "=== [CACHED] $mod is up-to-date ($stamp) ==="
  else
    bash "$SCRIPT_DIR/$script"
  fi
}

verify_if_stale SpacetimeFromCommunication verify.sh
verify_if_stale ThreeDeepBreakthroughs verify_three_deep_breakthroughs.sh
verify_if_stale AdelicMongeAmpereUnification verify_adelic_monge_ampere.sh
verify_if_stale UnifiedSpine verify_unified_spine.sh

echo "=== ALL 82 PAPER 25 DECLARATIONS VERIFIED ==="
