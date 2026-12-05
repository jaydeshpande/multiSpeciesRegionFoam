#!/bin/bash
# one_case.sh <spec.json> <cases dir> : generate, run and post-process one unit-cell case
TOOLS=$(cd "$(dirname "$0")" && pwd); export MSRF_TOOLS=$TOOLS
[ -f "$HOME/work/env.sh" ] && source "$HOME/work/env.sh"
spec=$(readlink -f "$1"); dir=$(readlink -f "$2"); n=$(basename "$spec" .json)
cd "$dir" && rm -rf "$n" && python3 "$TOOLS/ucgen.py" "$spec" && cd "$n" && ./Allrun > log.Allrun 2>&1
python3 "$TOOLS/post.py" "$dir/$n" > "$dir/$n/log.post" 2>&1
echo "$n finished $(date +%T) $(tail -1 $dir/$n/log.post)"
