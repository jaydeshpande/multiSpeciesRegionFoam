#!/bin/bash
# run_cases.sh <spec dir> <cases dir> <nparallel>
TOOLS=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$2"
ls "$1"/*.json | grep -v doe_table | xargs -P "$3" -I{} bash "$TOOLS/one_case.sh" {} "$2"
