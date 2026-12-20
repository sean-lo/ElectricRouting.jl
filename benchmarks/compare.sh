#!/usr/bin/env bash
# Time a previous commit (BASE) against the working tree (NEW), alternating the
# two so that drift in machine speed affects both alike.
#
#   benchmarks/compare.sh [-r REF] [-n ROUNDS] [-t SECONDS] [-l] METHODS INSTANCE...
#
#   -r REF      commit to compare against (default HEAD)
#   -n ROUNDS   number of BASE/NEW rounds, one run of each per round (default 2)
#   -t SECONDS  time limit per instance (default 600)
#   -l          nonlinear charging (default linear)
#
# Example: benchmarks/compare.sh subpath,path_monodirectional 016_08_big_01 032_08_small_01
#
# REF's src/, Project.toml and Manifest.toml are extracted to
# $TMPDIR/ElectricRouting-<sha> and reused on later calls; the first call
# precompiles the package there, which takes a minute or two. REF must accept
# the keyword arguments used in benchmarks/timing.jl. If REF predates the
# renaming of methods "monodirectional" and "bidirectional" to
# "path_monodirectional" and "path_bidirectional", BASE runs them under their
# old names, and its lines show the new ones.
set -euo pipefail

ref=HEAD
rounds=2
time_limit=600
nonlinear=()
while getopts "r:n:t:l" opt; do
    case $opt in
        r) ref=$OPTARG ;;
        n) rounds=$OPTARG ;;
        t) time_limit=$OPTARG ;;
        l) nonlinear=(--nonlinear) ;;
        *) sed -n '2,20p' "$0"; exit 1 ;;
    esac
done
shift $((OPTIND - 1))
if [ $# -lt 2 ]; then
    sed -n '2,20p' "$0"
    exit 1
fi

repo=$(cd "$(dirname "$0")/.." && pwd)
sha=$(git -C "$repo" rev-parse --short "$ref")
base="${TMPDIR:-/tmp}/ElectricRouting-$sha"
if [ ! -d "$base/src" ]; then
    mkdir -p "$base"
    git -C "$repo" archive "$sha" src Project.toml Manifest.toml | tar -x -C "$base"
fi
echo "BASE = $ref ($sha) in $base"
echo "NEW  = working tree in $repo"

# Method names for BASE: the old names of the path-based methods if BASE
# predates their renaming
methods=$1
shift
base_methods=$methods
if ! grep -q '"path_monodirectional"' "$base/src/path_formulation.jl"; then
    base_methods=$(echo "$methods" | sed -E 's/(^|,)path_(monodirectional|bidirectional)/\1\2/g')
fi

run() {  # label project round METHODS INSTANCE...
    local label=$1 project=$2 round=$3
    shift 3
    # The old names are 5 characters shorter: the 5 spaces after them keep the
    # columns aligned with the new names
    julia --project="$project" "$repo/benchmarks/timing.jl" \
        --reps 1 --first-run "$round" --time-limit "$time_limit" ${nonlinear[@]+"${nonlinear[@]}"} "$@" 2>&1 |
        grep -E '^[0-9]{3}_[0-9]{2}_(small|big)_[0-9]{2}/|ERROR' |
        sed -E "s#/(monodirectional|bidirectional)     #/path_\1#; s/^/$label /"
}

for ((r = 1; r <= rounds; r++)); do
    run BASE "$base" "$r" "$base_methods" "$@"
    run "NEW " "$repo" "$r" "$methods" "$@"
done
