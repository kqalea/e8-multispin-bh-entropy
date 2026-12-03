#!/usr/bin/env bash
# Lean 4 verification gate for the Paper 3B formal subset.
#
#   1. lake build with 0 error / 0 warning
#   2. no forbidden tokens in the Lean sources (sorry / admit / custom axiom / native_decide)
#   3. every audited theorem's #print axioms output lies inside the whitelist
#      {propext, Classical.choice, Quot.sound}
#
# The gate exists because Paper 3B claims a closed formalisation. A build that passes but emits
# sorryAx, or that reaches a theorem through a custom axiom, would make that claim false while
# still looking green, so both are checked separately from the build.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FORMAL="$ROOT/formal"
LOG_DIR="${TMPDIR:-/tmp}"
BUILD_LOG="$LOG_DIR/verify_lean_build.log"
AUDIT_LOG="$LOG_DIR/verify_lean_audit.log"
FORBIDDEN='\b(sorry|admit|axiom|native_decide|trustCompiler|ofReduceBool)\b'
ALLOWED="propext Classical.choice Quot.sound"

if ! command -v lake >/dev/null 2>&1; then
  for cand in "${ELAN_HOME:-}/bin" "$HOME/.elan/bin" "$ROOT/../.lean/elan/bin"; do
    if [ -x "$cand/lake" ]; then
      export PATH="$cand:$PATH"
      break
    fi
  done
fi
command -v lake >/dev/null 2>&1 || { echo "ERROR: lake not found (install elan first)" >&2; exit 1; }

cd "$FORMAL"
FAIL=0

echo "== [1/3] lake build =="
lake build > "$BUILD_LOG" 2>&1 || FAIL=1
grep -qE "error" "$BUILD_LOG" && FAIL=1
grep -qE "warning:" "$BUILD_LOG" && FAIL=1
tail -2 "$BUILD_LOG" || true
if [ "$FAIL" -eq 0 ]; then echo "   build: 0 error / 0 warning"; else echo "   build: FAILED"; fi

echo "== [2/3] forbidden tokens =="
HITS=$(grep -rnE "$FORBIDDEN" E8Core/ E8Core.lean 2>/dev/null | grep -v '^\s*--' || true)
if [ -n "$HITS" ]; then
  echo "   FORBIDDEN tokens found:"
  echo "$HITS" | head -20 | sed 's/^/     /'
  FAIL=1
else
  echo "   none"
fi

echo "== [3/3] axiom whitelist =="
lake env lean E8Core/Audit.lean > "$AUDIT_LOG" 2>&1 || true
BAD=$(grep -oE "\[[^]]*\]" "$AUDIT_LOG" | tr -d '[]' | tr ',' '\n' | sed 's/^ *//;s/ *$//' | sort -u | grep -v '^$' | grep -vE "^($(echo "$ALLOWED" | tr ' ' '|'))$" || true)
if [ -n "$BAD" ]; then
  echo "   axioms outside the whitelist:"
  echo "$BAD" | sort -u | sed 's/^/     /'
  FAIL=1
else
  echo "   all audited theorems rest on {propext, Classical.choice, Quot.sound} only"
fi
if grep -q "sorryAx" "$AUDIT_LOG" 2>/dev/null; then
  echo "   sorryAx present -- the formalisation is not closed"
  FAIL=1
fi

echo
if [ "$FAIL" -eq 0 ]; then
  echo "verify_lean: PASS"
else
  echo "verify_lean: FAIL"
fi
exit "$FAIL"
