#!/usr/bin/env bash
# Usage: tools/run_case.sh <case_dir> <splitter L/D> [mesh refinement factor]
# Builds the mesh, converts it, runs pimpleFoam to t = 80 (flow develops), then records
# t = 80-130 with a snapshot every 0.2 D/U. Needs OpenFOAM sourced and Python with gmsh.
# NO_FUNCTIONS=1 strips function objects (needed for the Ubuntu 24.04 v1912 package, which
# crashes on them); forces are then computed with tools/forces_from_fields.py.
set -euo pipefail
CASE=$1; LD=$2; FINE=${3:-1.0}
HERE=$(cd "$(dirname "$0")/.." && pwd)
rm -rf "$CASE"; mkdir -p "$CASE"; cp -r "$HERE/template/." "$CASE/"
python3 "$HERE/tools/make_mesh.py" "$CASE" --splitter "$LD" --fine "$FINE"
cd "$CASE"
if [ "${NO_FUNCTIONS:-0}" = "1" ]; then
  python3 - <<'PY'
s = open("system/controlDict").read(); open("system/controlDict", "w").write(s[:s.index("functions")])
PY
fi
gmshToFoam mesh.msh > log.gmshToFoam 2>&1 && rm mesh.msh
foamDictionary constant/polyMesh/boundary -entry entry0/frontAndBack/type -set empty > /dev/null
foamDictionary constant/polyMesh/boundary -entry entry0/cylinder/type -set wall > /dev/null
checkMesh > log.checkMesh 2>&1 || true
# stage 1: develop the wake, write only at the end
foamDictionary system/controlDict -entry endTime -set 80 > /dev/null
foamDictionary system/controlDict -entry writeInterval -set 80 > /dev/null
pimpleFoam > log.pimpleFoam.1 2>&1
# stage 2: record
foamDictionary system/controlDict -entry startFrom -set latestTime > /dev/null
foamDictionary system/controlDict -entry endTime -set 130 > /dev/null
foamDictionary system/controlDict -entry writeInterval -set 0.2 > /dev/null
pimpleFoam > log.pimpleFoam.2 2>&1
echo "done: $CASE"
