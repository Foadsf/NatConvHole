#!/bin/bash
# Continues a finished run of transient.py for a short time with closely spaced output, for the animation.
# usage: continue_run.sh FOAM_CASE OUTPUT_FOLDER [STEPS] [STEPS_BETWEEN_OUTPUTS]     (Linux or WSL, OpenFOAM v2606)
# The case is copied first; the original is not touched.
set -e
src=$1; out=$2; steps=${3:-3000}; every=${4:-10}
source "${FOAM_BASHRC:-/usr/lib/openfoam/openfoam2606/etc/bashrc}" || true
work=$(mktemp -d)
last=$(ls "$src/processor0" | grep -E '^[0-9]' | sort -g | tail -1)
cp -r "$src/system" "$src/constant" "$work/"
for p in "$src"/processor*; do
    q=$work/$(basename "$p"); mkdir "$q"
    cp -r "$p/constant" "$p/$last" "$q/"
done
cd "$work"
dt=$(foamDictionary -entry deltaT -value system/controlDict)
end=$(awk -v a="$last" -v b="$dt" -v n="$steps" 'BEGIN{printf "%.12g", a + (n + 0.5) * b}')
foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null
foamDictionary -entry endTime -set "$end" system/controlDict > /dev/null
foamDictionary -entry writeInterval -set "$every" system/controlDict > /dev/null
foamDictionary -entry writePrecision -set 7 system/controlDict > /dev/null
n=$(ls -d processor* | wc -l)
mpirun -np "$n" buoyantBoussinesqPimpleFoam -parallel > log.solver 2>&1
reconstructPar -fields '(T U)' > log.reconstruct 2>&1
postProcess -func writeCellCentres -latestTime > log.centres 2>&1
mkdir -p "$out"
c=$(ls | grep -E '^[0-9]' | sort -g | tail -1)
cp "$c/C" "$out/C"
tar czf "$out/frames.tgz" $(ls | grep -E '^[0-9]' | sed 's|$|/T|') $(ls | grep -E '^[0-9]' | sed 's|$|/U|')
cp log.solver "$out/"
grep -E 'ExecutionTime' log.solver | tail -1
echo "frames: $(ls | grep -cE '^[0-9]')  work folder: $work"
