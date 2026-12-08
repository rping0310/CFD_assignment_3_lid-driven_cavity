# Iterative-method results

The files here are selected historical results from `assignment_3/results`. The original files have been copied without rerunning the solvers. ADI/TDMA, GPU, Anderson acceleration, and exploratory test directories are not included wholesale; the Re=10000 Minmod N=41 field is an exception selected because it was used by the existing comparison export.

## Organization

- `code/`: the three original SIMPLE solver source files.
- `data/`: selected Tecplot `.plt` fields, centerline profiles, and error-norm data.
- `plots/Re*/`: existing profile comparisons, streamlines, and available error-norm or residual plots, organized by Reynolds number.

The PNG plots were preserved as supplied. Their precise source field, settings, and convergence status cannot always be established from the image alone; a PNG is not necessarily generated from the `.plt` with the closest filename. In particular, low-Re field files below use a different tolerance from the separately supplied tight-tolerance profile and error-study data. Do not assume all results can be reproduced exactly with the current `code/` files: some historical runs used modified settings, continuation, or separate study scripts.

## Data provenance and limitations

Paths below refer to the original `assignment_3/results` directory.

- **Re=100 and 1000 fields:** `1e-8/*_deferred_161x161_v_Re=*.plt`. The separate `profile_*_N161_tol*.plt` and `L2/Linf_vs_N_*_cubic.plt` come from `plots/` and `order_of_accuracy/`; their tight-tolerance studies used nominal targets of 1e-12 and 1e-11, respectively. Consult the original study records for individual convergence status.
- **Re=5000:** the Minmod N=161 field is from `order_of_accuracy/Re5000_live_20261128_135228/Minmod_N161/`; its study summary reports a 1e-9 tolerance. The comparison profiles are from `plots/`; they contain Minmod N=161, CDS N=81, and **QUICK N=81, which did not reach the target tolerance**. The historical error-norm plots and data combine results with different acceptance conditions, including checkpoint or unconverged points. They are not a uniformly converged grid study; see the original `order_of_accuracy/Re5000_damped/` records before drawing conclusions. The displayed PNGs and `.plt` error data were separately exported and have not been verified as exact pairs.
- **Re=10000:** the Minmod N=41 and N=81 fields are the sources identified by `export_minmod_Re10000_comparison.py`; the centerline and error-norm `.plt` files are from `plots/`. The QUICK streamline and residual images are historical results; their precise convergence status and source field have not been independently verified.

For the available Ghia comparisons, centerline velocities are normalized by lid speed and compared at benchmark locations using interpolation. Error norms refer to centerline samples, not a domain-integrated error against an analytical solution. A trend against the finite-resolution Ghia benchmark alone does not establish formal order of accuracy.
