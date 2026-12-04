#!/bin/sh
# regress_de02.sh [NP] -- electron pressure off: REGEN2d against the v0.1 binary (tests/IHMHD2d_v01, built from b8f3e3d)
# on samples/input_gem_1x (d_e = 0.2, eta_H = 1e-4) to t = 1, and the same input with par_count = 12, Te_Ti = 0.
# Requires bit-for-bit equality of every field file, energy_log.txt, the canonical dt / EM sub-step lines and EDRIFT.
set -e
NP=${1:-10}
T=$(cd "$(dirname "$0")" && pwd)
# ORIGINAL (pre-2026-12-03):
# R=$T/run_de02
# [ -x "$T/IHMHD2d_v01" ] || { echo "missing tests/IHMHD2d_v01 (git archive v0.1 | tar -x; make)"; exit 2; }
# NEW (2026-12-03): reference binary and run directory in the ignored ${REGEN_REF:-tests/local} (docs/regen_layout.md 6)
REF=${REGEN_REF:-$T/local}
V01=$REF/bin/IHMHD2d_v01
R=$REF/runs/run_de02
[ -x "$V01" ] || { echo "missing $V01 (git archive v0.1 | tar -x; make)"; exit 2; }
if pgrep -fl mpirun > /dev/null; then echo "regress_de02: another mpirun is running"; exit 2; fi
rm -rf "$R"; mkdir -p "$R"
mk() {   # dir, par_count
  mkdir -p "$R/$1"; for s in b1 b2 b3 mesh p rho t u1 u2 u3; do mkdir -p "$R/$1/${s}_files"; done
  sed -e '/^t_final/{n;s/.*/1/;}' -e '/^dt_out/{n;s/.*/0.5/;}' "$T/../samples/input_gem_1x" > "$R/$1/input"
  if [ "$2" = 12 ]; then
    sed -i '' -e '/^par_count/{n;s/.*/12/;}' "$R/$1/input"; printf 'Te_Ti\n0\nf_e\n1\n' >> "$R/$1/input"
  fi
}
mk v01 10; mk new 10; mk new12 12
for d in v01 new new12; do
  # ORIGINAL (pre-2026-12-03): b=$T/../IHMHD2d; [ $d = v01 ] && b=$T/IHMHD2d_v01
  b=$T/../IHMHD2d; [ $d = v01 ] && b=$V01
  (cd "$R/$d" && EDRIFT=1 mpirun -np "$NP" "$b" < /dev/null > run.log 2>&1)
done
# ORIGINAL (2026-11-20):
# canon() { grep -oE 'dt=[0-9]\.[0-9]{16}e[+-][0-9]{2}([^0-9]|$)' "$1" | grep -oE 'dt=[0-9.e+-]{22}' | sort -u; grep 'EM sub-steps' "$1" | sort; grep '^EDRIFT' "$1"; }
# NEW (2026-11-21): a dt token must be followed by ,cpu_t (interleaved rank output glued a t_run value after dt=)
canon() { grep -oE 'dt=[0-9]\.[0-9]{16}e[+-][0-9]{2},cpu_t' "$1" | grep -oE 'dt=[0-9.e+-]{22}' | sort -u; grep 'EM sub-steps' "$1" | sort; grep '^EDRIFT' "$1"; }
fail=0
canon "$R/v01/run.log" > "$R/v01/canon.txt"
for d in new new12; do
  canon "$R/$d/run.log" > "$R/$d/canon.txt"
  cmp -s "$R/$d/canon.txt" "$R/v01/canon.txt" || { echo "FAIL $d: dt / EM sub-steps / EDRIFT differ"; fail=1; }
  cmp -s "$R/$d/energy_log.txt" "$R/v01/energy_log.txt" || { echo "FAIL $d: energy_log.txt differs"; fail=1; }
  n=0
  for f in $(cd "$R/v01" && find . -path './*_files/*' -type f | sort); do
    n=$((n+1)); cmp -s "$R/$d/$f" "$R/v01/$f" || { echo "FAIL $d: $f differs"; fail=1; }
  done
  [ $fail -eq 0 ] && echo "PASS $d: bit-identical to v0.1 at d_e = 0.2 ($n field files, energy_log, $(wc -l < "$R/v01/canon.txt") dt/EM/EDRIFT lines)"
done
# NEW (2026-12-04): the run output is removed after a PASS (kept on FAIL for debugging)
[ $fail -eq 0 ] && rm -rf "$R"
exit $fail
