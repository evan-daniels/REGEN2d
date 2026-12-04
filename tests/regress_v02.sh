#!/bin/sh
# regress_v02.sh -- electron pressure on: the current build against the frozen v0.2 binary (IHMHD2d_v02, built from
# cacb6d5 = tag v0.2), bit for bit. Reference for the REGEN2d restructuring (docs/regen_layout.md 6).
# Cases (EDRIFT=1 PE_BAT=1):
#   gem  samples/input_gem_1x with par_count 12, Te_Ti = 0.2, f_eH = 1, to t = 1, 10 ranks (walls, Hall transport,
#        Formulation B, battery)
#   p9   problem 9, battery at a shock, 400 x 64, d_i = 0.02, a = 0.2, to t = 0.15, 10 ranks
#   p10  problem 10, barotropic with conducting walls, 64 x 64, Te_Ti = 1, to t = 1, 4 ranks
# Compares every output file (fields, pe, bat), energy_log.txt and the canonical log lines (dt, EM sub-steps, EDRIFT,
# ETOT17, PE, PEWALL). The reference binaries live in ${REGEN_REF:-tests/local}/bin. Exit 0 = pass.
set -e
T=$(cd "$(dirname "$0")" && pwd)
REF=${REGEN_REF:-$T/local}
V02=$REF/bin/IHMHD2d_v02
NEW=$T/../IHMHD2d
R=$REF/runs/regress_v02
[ -x "$V02" ] || { echo "missing $V02 (git archive cacb6d5 | tar -x; make; copy IHMHD2d there)"; exit 2; }
if pgrep -fl mpirun > /dev/null; then echo "regress_v02: another mpirun is running"; exit 2; fi
rm -rf "$R"; mkdir -p "$R"
dirs() { mkdir -p "$1"; for s in b1 b2 b3 mesh p pe rho t u1 u2 u3 bat; do mkdir -p "$1/${s}_files"; done; }
mk_gem() {
  dirs "$1"
  sed -e '/^t_final/{n;s/.*/1/;}' -e '/^dt_out/{n;s/.*/0.5/;}' -e '/^par_count/{n;s/.*/12/;}' -e '/^L /{n;s/.*/9/;}' \
      "$T/../samples/input_gem_1x" > "$1/input"
  printf 'Te_Ti\n0.2\nf_e\n1\n' >> "$1/input"
}
mk_p9()  { dirs "$1"; python3 "$T/pe_input.py" "$1/input" problem=9 x0=0 x1=2 y0=0 y1=1.5707963267948966 J=40 K=64 \
             tf=0.15 dt=0.05 Te_Ti=1.0 par=15 ky=4.0 di=0.02 a=0.2 ctrl=0; }
mk_p10() { dirs "$1"; python3 "$T/pe_input.py" "$1/input" problem=10 J=16 K=64 tf=1 dt=0.5 Te_Ti=1.0 di=1.0; }
canon() { grep -oE 'dt=[0-9]\.[0-9]{16}e[+-][0-9]{2},cpu_t' "$1" | grep -oE 'dt=[0-9.e+-]{22}' | sort -u
          grep 'EM sub-steps' "$1" | sort; grep -E '^(EDRIFT|ETOT17|PE t|PEWALL)' "$1"; }
fail=0
for c in gem:10 p9:10 p10:4; do
  name=${c%%:*}; np=${c##*:}
  for b in v02 new; do
    mk_$name "$R/$name/$b"
    bin=$NEW; [ $b = v02 ] && bin=$V02
    (cd "$R/$name/$b" && EDRIFT=1 PE_BAT=1 mpirun -np "$np" "$bin" < /dev/null > run.log 2>&1) \
      || { echo "FAIL $name: $b run exited nonzero"; fail=1; }
  done
  canon "$R/$name/v02/run.log" > "$R/$name/v02/canon.txt"; canon "$R/$name/new/run.log" > "$R/$name/new/canon.txt"
  f=0
  [ -s "$R/$name/v02/canon.txt" ] || { echo "FAIL $name: no log lines in the reference run"; f=1; }
  cmp -s "$R/$name/new/canon.txt" "$R/$name/v02/canon.txt" || { echo "FAIL $name: log lines differ"; f=1; }
  cmp -s "$R/$name/new/energy_log.txt" "$R/$name/v02/energy_log.txt" || { echo "FAIL $name: energy_log.txt differs"; f=1; }
  n=0
  for x in $(cd "$R/$name/v02" && find . -path './*_files/*' -type f | sort); do
    n=$((n+1)); cmp -s "$R/$name/new/$x" "$R/$name/v02/$x" || { echo "FAIL $name: $x differs"; f=1; }
  done
  [ $f -eq 0 ] && echo "PASS $name: bit-identical to v0.2 ($n output files, energy_log, $(wc -l < "$R/$name/v02/canon.txt") log lines)"
  [ $f -eq 0 ] || fail=1
  # NEW (2026-12-04): this case's run output is removed after a PASS (kept on FAIL for debugging)
  [ $f -eq 0 ] && rm -rf "$R/$name"
done
exit $fail
