#!/usr/bin/env bash
set -euo pipefail
input=$(realpath "$1")
output=$(realpath -m "$2")
cd "$(dirname "$(realpath "$0")")"
if [[ ! -x ./treebuild ]]; then ./build.sh; fi
exec ./treebuild "$input" "$output" "$3"
