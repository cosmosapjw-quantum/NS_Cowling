#!/usr/bin/env bash
set -euo pipefail
if [[ "$#" != 2 ]]; then
  printf '%s\n' 'usage: run-generator.sh REQUEST_NML OUTPUT_DIRECTORY' >&2
  exit 2
fi
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
if [[ -n "${COMPOSE_EOS_NATIVE_BUILD_DIR:-}" ]]; then
  BUILD="$COMPOSE_EOS_NATIVE_BUILD_DIR"
  bash "$ROOT/fortran_eos/build.sh" --ensure "$BUILD" >&2
  exec "$BUILD/compose_eos_generate" "$1" "$2"
fi
BINARIES="$("${COMPOSE_EOS_BUILD_PYTHON:-python3}" "$ROOT/fortran_eos/build_support.py" ensure eos --root "$ROOT")"
GENERATOR="$(printf '%s\n' "$BINARIES" | tail -1)"
exec "$GENERATOR" "$1" "$2"
