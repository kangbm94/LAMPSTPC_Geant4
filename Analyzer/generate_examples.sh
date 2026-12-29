#!/usr/bin/env bash
# Run from the project root or the configured build directory.
set -euo pipefail

events=${1-5}
if [[ $# -gt 1 || ! $events =~ ^[1-9][0-9]*$ ]]; then
    echo "Usage: $0 [positive-event-count]" >&2
    exit 2
fi

analyzer=$(cd "$(dirname "$0")" && pwd -P)
project=$(dirname "$analyzer")
if [[ ! -x ./LAMPSMC ]]; then
    cd "$project/build"
fi
if [[ ! -x ./LAMPSMC ]]; then
    echo "Build LAMPSMC before generating examples." >&2
    exit 1
fi
for tool in TPCTrack HitDisplay ClusterDisplay EventDisplay; do
    [[ -x $analyzer/bin/$tool ]] || { echo "Build Analyzer before running the examples." >&2; exit 1; }
done

mkdir -p Out
out=$(mktemp -d Out/examples.XXXXXX)
tag=${out##*/}
printf '/run/beamOn %s\n' "$events" > "$out/run.mac"

# Both examples use the same TPC geometry. Keep the export with the samples.
./LAMPSMC -c param/pion.conf --export-geometry "$out/geometry.root"
for species in pion proton; do
    pdg=211
    if [[ $species == proton ]]; then pdg=2212; fi
    base="$out/${species}s"
    echo "Generating $events $species events in $base.root"
    ./LAMPSMC -c "param/$species.conf" -m "$out/run.mac" \
        -f "${base#Out/}.root" > "$base.log" 2>&1 || { tail -30 "$base.log" >&2; exit 1; }

    name="${tag}_${species}s"
    "$analyzer/bin/TPCTrack" "$base.root" -o "${name}_tracked.root" \
        --set "TRACKING.GenfitGeometry=$out/geometry.root" --set "TRACKING.GenfitAbsPdg=$pdg"
    "$analyzer/bin/HitDisplay" "$base.root" -o "$name.png"
    "$analyzer/bin/ClusterDisplay" "$base.root" -o "$name.png"
    "$analyzer/bin/EventDisplay" "$analyzer/out/TPCTrack/${name}_tracked.root" -o "$name.png"
done

echo "Simulation files in $PWD/$out"
echo "Tracking and previews in $analyzer/out/<program>/ with prefix ${tag}_"
