#!/usr/bin/env bash
# ============================================================
# test.sh — run the syntax checks and the portable-math self-test.
#
# Uses Node.js when installed, otherwise the `jsc` shell that ships with
# macOS (no install needed). selftest.js checks directives, parses the script
# and tests the math block. It does not prove the GUI or process calls work.
#
# Usage:  tools/test.sh
# ============================================================
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT}"

JSC="/System/Library/Frameworks/JavaScriptCore.framework/Versions/Current/Helpers/jsc"

if command -v node >/dev/null 2>&1; then
   echo "runtime: node $(node --version)"
   node tools/selftest.js
elif [ -x "${JSC}" ]; then
   echo "runtime: macOS jsc"
   "${JSC}" tools/selftest.js
else
   echo "No JavaScript runtime found: install Node.js, or run on macOS (jsc)." >&2
   exit 2
fi
