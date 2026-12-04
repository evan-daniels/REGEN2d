#!/bin/sh
# test_pe_hall.sh -- electron-energy consistency of the Hall transport (docs/pe_design.md 9.1).
# ORIGINAL (2026-11-29, first version): Python replicas only
# exec python3 "$T/../tools/pe_hall_consistency.py" --mms
# NEW (2026-11-29): the solver itself. PE_HALL_TEST=1 on problem 7 (manufactured periodic n, s_e, Bz with J != 0)
# writes A (electron energy rate implied by the Hall flux of n s_e) and B (enthalpy-flux divergence + A[J.E_pe]) per
# cell from the code's own routines. Requires, at N = 64, 128, 256, 512 on 1 rank and N = 128 on 4 ranks:
# ORIGINAL (2026-11-29, before design 9.2):
#   |A - B| converges at first order (observed order >= 0.8 per doubling), A and B converge to the exact rate,
#   and the 4-rank output equals the 1-rank output to round-off.
# NEW (2026-11-29, design 9.2): B = Re + JE with Re = phi Rq - A[J^c.E_pe] from pe_hall_stage and JE from efb_JE.
#   max|A - B|/max|A| <= 1e-12 (N/64)^2 at every N (an identity, not truncation; the (N/64)^2 allows the round-off of the
#   difference quotients, NEW 2026-12-01), |sum Re|/sum|Re| <= 1e-12 (N/64)^2 (the transfer
#   is conservative, i.e. M^T is the transpose of the face-current average), A converges to the exact rate at order
#   >= 0.8, and the 4-rank output equals the 1-rank output to round-off.
# The old flux (H_e J_n, n times too large) is checked to fail with the Python replicas (--mms), since the solver no
# longer contains it. Refuses to start while another mpirun is active. Exit 0 = pass.
T=$(cd "$(dirname "$0")" && pwd)
BIN=$T/../IHMHD2d
if pgrep -fl mpirun > /dev/null; then echo "test_pe_hall: another mpirun is running"; exit 2; fi
# ORIGINAL (pre-2026-12-03): W=$T/run_pe_hall; rm -rf "$W"; mkdir -p "$W"
# NEW (2026-12-03): run directory in the ignored ${REGEN_REF:-tests/local} (docs/regen_layout.md 6)
W=${REGEN_REF:-$T/local}/runs/run_pe_hall; rm -rf "$W"; mkdir -p "$W"
run() {   # N NP
  d=$W/N$1_np$2; mkdir -p "$d"; for s in b1 b2 b3 mesh p pe rho t u1 u2 u3; do mkdir -p "$d/${s}_files"; done
  python3 "$T/pe_input.py" "$d/input" J=$(($1 / $2)) K=$1 problem=7 tf=1 dt=1 Te_Ti=1.0
  (cd "$d" && PE_HALL_TEST=1 mpirun -np $2 "$BIN" < /dev/null > run.log 2>&1) || { echo "FAIL: run N=$1 np=$2"; exit 1; }
}
for N in 64 128 256 512; do run $N 1; done
run 128 4
python3 - "$W" <<'PY' || exit 1
import glob, os, sys
import numpy as np
W = sys.argv[1]; G = 1.666666667
def load(d, N):
    a = np.vstack([np.loadtxt(f, ndmin=2) for f in sorted(glob.glob(os.path.join(d, "hall_test_p*.txt")))])
    A = np.zeros((N, N)); B = np.zeros((N, N)); R = np.zeros((N, N))
    A[a[:, 0].astype(int), a[:, 1].astype(int)] = a[:, 2]; B[a[:, 0].astype(int), a[:, 1].astype(int)] = a[:, 3]
    R[a[:, 0].astype(int), a[:, 1].astype(int)] = a[:, 4]
    return A, B, R
def exact(N):
    h = 2*np.pi/N; x = (np.arange(N) + 0.5)*h; X, Y = np.meshgrid(x, x, indexing="ij")
    n = 1 + 0.3*np.cos(X)*np.cos(2*Y); sx = 0.1*np.cos(X + Y)
    Jx = -np.sin(X)*np.sin(Y); Jy = -np.cos(X)*np.cos(Y)
    return n**(G - 1)/(G - 1)*(Jx*sx + Jy*sx)
ok = True; eAB, eA, eB = [], [], []
# ORIGINAL (2026-11-29, before design 9.2):
# for N in (64, 128, 256, 512):
#     A, B = load(os.path.join(W, f"N{N}_np1"), N); ex = exact(N)
#     eAB.append(abs(A - B).max()); eA.append(abs(A - ex).max()); eB.append(abs(B - ex).max())
# for name, e in (("|A-B|", eAB), ("|A-exact|", eA), ("|B-exact|", eB)):
# NEW (2026-11-29): A - B at round-off, Re conservative
for N in (64, 128, 256, 512):
    A, B, R = load(os.path.join(W, f"N{N}_np1"), N); ex = exact(N)
    eAB.append(abs(A - B).max()); eA.append(abs(A - ex).max()); eB.append(abs(B - ex).max())
    r1, r2 = abs(A - B).max()/abs(A).max(), abs(R.sum())/abs(R).sum()
    print(f"solver N = {N:3d}: max|A-B|/max|A| {r1:.2e}   |sum Re|/sum|Re| {r2:.2e}")
    # ORIGINAL (2026-11-29): ok = ok and r1 <= 1e-12 and r2 <= 1e-12
    # NEW (2026-12-01): round-off in the nested difference quotients (J = dBz/h, G = dphi/h, Rq = dF/h) grows like
    # 1/h^2; observed 1.6e-14 at N = 64 to 1.7e-12 at N = 512. A real inconsistency (old scheme: >= 1e-6) still fails.
    tol = 1e-12*(N/64)**2
    ok = ok and r1 <= tol and r2 <= tol
for name, e in (("|A-exact|", eA), ("|B-exact|", eB)):
    o = [np.log2(e[i]/e[i + 1]) for i in range(3)]
    print(f"solver {name:10s} " + " ".join(f"{v:.3e}" for v in e) + "   orders " + " ".join(f"{v:.2f}" for v in o))
    ok = ok and min(o) >= 0.8
A1, B1, _ = load(os.path.join(W, "N128_np1"), 128); A4, B4, _ = load(os.path.join(W, "N128_np4"), 128)
d = max(abs(A1 - A4).max(), abs(B1 - B4).max()) / abs(A1).max()
print(f"solver 4 ranks vs 1 rank (N = 128): max relative difference {d:.2e}")
ok = ok and d < 1e-12
print("solver part:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
PY
# ORIGINAL (pre-2026-12-04):
# python3 "$T/../tools/pe_hall_consistency.py" --mms
# NEW (2026-12-04): the run output is removed after a PASS (kept on FAIL for debugging)
python3 "$T/../tools/pe_hall_consistency.py" --mms; st=$?
[ $st -eq 0 ] && rm -rf "$W"
exit $st
