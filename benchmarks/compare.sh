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
# Example: benchmarks/compare.sh subpath_monodirectional,path_monodirectional 016_08_big_01 032_08_small_01
#
# REF's src/, Project.toml and Manifest.toml are extracted to
# $TMPDIR/ElectricRouting-<sha> and reused on later calls; the first call
# precompiles the package there, which takes a minute or two. REF must accept
# the keyword arguments used in benchmarks/timing.jl. If REF predates the
# renaming of methods "subpath" to "subpath_monodirectional", or of
# "monodirectional" and "bidirectional" to "path_monodirectional" and
# "path_bidirectional", BASE runs them under their old names, and its lines
# show the new ones.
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
        *) sed -n '2,21p' "$0"; exit 1 ;;
    esac
done
shift $((OPTIND - 1))
if [ $# -lt 2 ]; then
    sed -n '2,21p' "$0"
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

# Method names for BASE: the old names of the methods that BASE predates the
# renaming of
methods=$1
shift
base_methods=$methods
if ! grep -q '"subpath_monodirectional"' "$base/src/path_formulation.jl"; then
    base_methods=$(echo "$base_methods" | sed -E 's/(^|,)subpath_monodirectional(,|$)/\1subpath\2/g')
fi
if ! grep -q '"path_monodirectional"' "$base/src/path_formulation.jl"; then
    base_methods=$(echo "$base_methods" | sed -E 's/(^|,)path_(monodirectional|bidirectional)/\1\2/g')
fi

run() {  # label project round METHODS INSTANCE...
    local label=$1 project=$2 round=$3
    shift 3
    # The old names are 16 ("subpath") and 5 characters shorter: as many of
    # the spaces after them keep the columns aligned with the new names
    julia --project="$project" "$repo/benchmarks/timing.jl" \
        --reps 1 --first-run "$round" --time-limit "$time_limit" ${nonlinear[@]+"${nonlinear[@]}"} "$@" 2>&1 |
        grep -E '^[0-9]{3}_[0-9]{2}_(small|big)_[0-9]{2}/|ERROR' |
        sed -E "s#/subpath {16}#/subpath_monodirectional#; s#/(monodirectional|bidirectional) {5}#/path_\1#; s/^/$label /"
}

for ((r = 1; r <= rounds; r++)); do
    run BASE "$base" "$r" "$base_methods" "$@"
    run "NEW " "$repo" "$r" "$methods" "$@"
done
