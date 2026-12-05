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
GENERATOR=""
while IFS= read -r BINARY; do
  if [[ "${BINARY##*/}" == "compose_eos_generate" ]]; then
    if [[ -n "$GENERATOR" ]]; then
      printf '%s\n' 'native build returned multiple compose_eos_generate executables' >&2
      exit 1
    fi
    GENERATOR="$BINARY"
  fi
done <<< "$BINARIES"
if [[ -z "$GENERATOR" || ! -f "$GENERATOR" || ! -x "$GENERATOR" ]]; then
  printf '%s\n' 'native build did not return an executable compose_eos_generate' >&2
  exit 1
fi
exec "$GENERATOR" "$1" "$2"
