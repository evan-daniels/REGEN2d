#!/bin/sh
# pe_run.sh DIR NP BINARY key=value ... -- make a run directory with an input from pe_input.py and run it on NP ranks.
# Refuses to start while another mpirun is active (one run at a time).
set -e
DIR=$1; NP=$2; BIN=$3; shift 3
T=$(cd "$(dirname "$0")" && pwd)
if pgrep -fl mpirun > /dev/null; then echo "pe_run: another mpirun is running; not starting $DIR"; exit 2; fi
rm -rf "$DIR"; mkdir -p "$DIR"
for s in b1 b2 b3 mesh p pe rho t u1 u2 u3; do mkdir -p "$DIR/${s}_files"; done
python3 "$T/pe_input.py" "$DIR/input" "$@"
B=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")
cd "$DIR" && mpirun -np "$NP" "$B" < /dev/null > run.log 2>&1
