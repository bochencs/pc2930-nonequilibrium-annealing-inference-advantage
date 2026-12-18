#!/bin/sh
set -eu
LEAN_FILE="PC2930.lean"
if [ -n "${MATHLIB_CACHE_DIR:-}" ] && [ -d "$MATHLIB_CACHE_DIR/.lake" ]; then
  ABS_FILE="$(cd "$(dirname "$LEAN_FILE")" && pwd)/$(basename "$LEAN_FILE")"
  (cd "$MATHLIB_CACHE_DIR" && lake env lean -DwarningAsError=true "$ABS_FILE")
else
  lake env lean -DwarningAsError=true "$LEAN_FILE"
fi
