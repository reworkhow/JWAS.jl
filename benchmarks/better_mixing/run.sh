#!/bin/bash
# From the directory containing this script run ./run.sh release|candidate <project> <new-output-folder>
set -euo pipefail
arm="$1"
project="$(cd "$2" && pwd)"
dest="$3"
: "${JBIN:=julia}"
export OPENBLAS_NUM_THREADS=1 JULIA_PKG_OFFLINE=true
test ! -e "$dest"
"$JBIN" --project="$project" --startup-file=no -t 1 run.jl "$arm" "$dest"
