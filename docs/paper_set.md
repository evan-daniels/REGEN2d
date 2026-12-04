# Paper set: runs to do

Runs planned for the paper set. Status and results go in [results/results.md](results/results.md).

- **Problem 10 wall-row diagnosis.** At N = 64 the wall-row B_z grows from 1.8e-14 at t = 1 to 1.4e-12 at t = 20,
  and it is larger at N = 128. This fails the 1e-12 relative criterion (see the open item in results.md). Runs:
  short problem 10 runs at N = 64 and 128 to t = 20, with a per-step wall-row battery residual.
- **Resistive decay rerun.** d_e = 0 and 0.5 at N = 64, 128, 256. The runs behind `decay_ratio.png` are no longer
  on disk, so `tools/verification_figures.py` could not regenerate the figure.
