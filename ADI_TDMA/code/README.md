# SIMPLE: ADI–TDMA Version

- `SIMPLE_QUICK_ADI_TDMA.cpp`: QUICK convection discretization.
- `SIMPLE_MINMOD_ADI_TDMA.cpp`: MINMOD convection discretization.
- `SIMPLE_VANLEER_ADI_TDMA.cpp`: van Leer convection discretization. For upstream and downstream slopes with the same sign, half their harmonic mean is used as the face-value correction; opposite signs or a zero slope fall back to first-order upwind.

The three solvers share `simple_cavity_adi.hpp` (the SIMPLE procedure) and `adi_tdma.hpp` (the alternating direction implicit method, ADI), as well as `cavity_mesh.hpp` (nonuniform meshes), `simple_line_tdma.hpp` (TDMA and timing), and `simple_anderson_acceleration.hpp` (Anderson acceleration) in this directory. This directory has no dependencies on files in its parent directory. The original Jacobi/SOR programs are unchanged. The current version starts from a zero interior field and, by default, uses continuation to introduce the higher-order convection correction in stages, without physical or pseudo-time marching.

## How ADI Solves the Equations

For each of $u^*$, $v^*$, and the pressure correction $p'$, the fixed-coefficient linear system is written as $(A_x+A_y)\phi=b$. One Peaceman–Rachford ADI cycle consists of two half-steps:

$$
\begin{aligned}
(A_x+sI)\phi^{(k+1/2)} &= b+(sI-A_y)\phi^{(k)},\\
(A_y+sI)\phi^{(k+1)} &= b+(sI-A_x)\phi^{(k+1/2)}.
\end{aligned}
$$

The first half-step solves along rows in the $x$ direction; the second solves along columns in the $y$ direction. Each line is solved directly using the tridiagonal matrix algorithm (TDMA), but the complete two-dimensional system still requires iteration. The ADI shift parameter $s>0$ is not a time step and does not change the converged equations. Once the coefficients are fixed, the tridiagonal factorizations can be reused for all inner iterations.

- **Momentum prediction:** The original under-relaxation and deferred correction are retained. For example, the top-lid condition $u_g=2U-u_P$ is eliminated during assembly: $a_N$ is added to the diagonal and $2Ua_N$ to the right-hand side, so nodes across the wall do not enter the line solve.
- **Pressure correction:** The right-hand side is the negative net outflow of the predicted velocity; there is no normal velocity correction at walls. After each full cycle, $p'_{1,1}$ is subtracted globally to fix the pressure reference, while the continuity equation at the reference cell is still checked. The inner pressure-correction residual is the global maximum residual divided by the maximum predicted net outflow, with a target of $0.005$. If the inner iteration limit is reached, the current correction is used; outer convergence is still determined by the original momentum and continuity residuals.

## Compilation and Execution

Compile the executables for each scheme in `assignment_3/ADI_TDMA` (PowerShell):

```powershell
& 'C:\mingw64\bin\g++.exe' -O3 -std=c++17 SIMPLE_QUICK_ADI_TDMA.cpp -o QUICK_ADI_TDMA.exe
& 'C:\mingw64\bin\g++.exe' -O3 -std=c++17 SIMPLE_MINMOD_ADI_TDMA.cpp -o MINMOD_ADI_TDMA.exe
& 'C:\mingw64\bin\g++.exe' -O3 -std=c++17 SIMPLE_VANLEER_ADI_TDMA.cpp -o VANLEER_ADI_TDMA.exe

'41 41 1 1 1000'     | .\QUICK_ADI_TDMA.exe   # Uniform mesh
'41 41 1.2 1.2 5000' | .\QUICK_ADI_TDMA.exe   # Cell widths grow by a factor of 1.2 from each wall toward the center
```

The input format is `nx ny rx ry U`: $n_x,n_y\ge 2$ are the numbers of cells in each direction, $r_x,r_y>0$ are the stretching ratios, and $\rho=\mu=L=1$, so $\mathrm{Re}=|U|$. The values of $n$ and $r$ can differ between directions. The older format `nx ny U` remains supported and is equivalent to $r_x=r_y=1$. Output is written relative to the working directory; run different versions separately to avoid overwriting `run_metrics.json`. Upon convergence, `results/*_adi_tdma_*.plt` is also written, containing the velocity field and residual history. Stretched-grid filenames include `_rx=..._ry=...` and do not overwrite uniform-grid results.

### Nonuniform Mesh (`cavity_mesh.hpp`)

Before the calculation, the pressure-cell widths $\Delta x_i,\Delta y_j$, face coordinates, cell-center coordinates (including mirrored ghost cells), and velocity-node coordinates are constructed once from $n_x,n_y,r_x,r_y$. All subsequent coefficients are computed from these arrays.

- **Stretching:** In each direction, cell widths increase by a factor of $r$ per cell from both walls toward the center: $\Delta x_i\propto r^{\min(i-1,\,n-i)}$. Widths are normalized to a total length of 1, giving a symmetric mesh; $r=1$ is uniform. For example, with $n=41$ and $r=1.2$, the center cell is approximately $1.2^{20}\approx 38$ times wider than a wall cell.
- **Fluxes:** For a control-volume face spanning two pressure cells, the mass fluxes through the two portions are averaged (e.g., $F_n=\tfrac12(v_{i-1}\Delta x_{i-1}+v_i\Delta x_i)$). The net control-volume flux is therefore consistent with the discrete continuity equation on any mesh.
- **Diffusion:** Each coefficient is face area divided by node spacing. Mirrored wall ghost cells retain $q_\text{ghost}=2q_\text{wall}-q$, with node spacing equal to the full wall-cell width.
- **Pressure gradient and correction:** The face area is $\Delta y_j$ for $u$ or $\Delta x_i$ for $v$.
- **Deferred correction:** QUICK uses quadratic interpolation through the UU, C, and D nodes, evaluated at the actual face location. Minmod and van Leer compute slopes using the actual node spacings. On a uniform mesh, these reduce to the original formulas.
- Restart and `final_state.dat` output have been removed. Every run starts from a zero field and writes results only to `.plt` and `run_metrics.json`.

Default parameters in `simple_cavity_adi.hpp` can be overridden with `-Dname=value`:

| Parameter | Default | Purpose |
|---|---:|---|
| `SOLVER_ALPHA_U` | 0.5 | Velocity under-relaxation |
| `SOLVER_ALPHA_P` | 0.1 | Pressure under-relaxation |
| `SOLVER_MOMENTUM_SWEEPS` | 3 | Momentum ADI cycles per SIMPLE iteration |
| `SOLVER_PRESSURE_SWEEPS` | 200 | Maximum pressure-correction ADI cycles per SIMPLE iteration |
| `SOLVER_MAX_ITERATIONS` | 1000000 | Maximum SIMPLE outer iterations |
| `SOLVER_TOLERANCE` | `1e-8` | Absolute threshold for both residuals in the final stage or fixed-weight mode |

Each ADI cycle contains two half-steps, one in $x$ and one in $y$. The former SOR parameter `SOLVER_PRESSURE_OMEGA` is no longer used. The defaults do not guarantee convergence at high Reynolds numbers.

### Deferred-Correction Weight Continuation

By default, the solver proceeds through $\gamma=0\to0.25\to0.5\to0.75\to1$. In each of the first four stages, the equations are assembled and residuals recomputed using the current weight. Only when both absolute momentum and continuity residuals are below `SOLVER_DEFER_STAGE_TOLERANCE` (default `1e-4`) are $u,v,p$ retained and the next stage started. At $\gamma=1$, the solution must still satisfy `SOLVER_TOLERANCE` to count as convergence of the full higher-order scheme. `SOLVER_MAX_ITERATIONS` is the total limit across all stages; exhausting it does not force advancement to the next stage. The log reports the iteration at each transition and the current `gamma`.

- `-DSOLVER_DEFER_CONTINUATION=0`: disable continuation and use `SOLVER_DEFER_GAMMA` directly (default `1.0`).
- Existing fixed-weight tests can continue to use settings such as `-DSOLVER_DEFER_GAMMA=0.75`. If the continuation switch is not specified, explicitly setting a fixed weight disables continuation. `-DSOLVER_DEFER_CONTINUATION=1` always uses the five stages above.
- `SOLVER_DEFER_GAMMA=0` is pure first-order upwind; `1` applies the full higher-order correction of the selected scheme. Convergence of a blended scheme does not imply convergence of the full scheme.

### Anderson Acceleration and Restart (Disabled by Default)

- `SOLVER_ANDERSON_DEPTH` (default `0` = disabled) and `SOLVER_ANDERSON_INTERVAL` (default `20`): propose an Anderson update to the full $(u,v,p)$ state at the specified interval. The proposal is accepted only if the **original** momentum residual decreases and the continuity residual does not increase significantly; otherwise, the previous state is restored. History is cleared at continuation-stage transitions.
- `SOLVER_LOG_INTERVAL` (default `100`): sampling interval for the log and residual history.
- Observed in prior tests: the QUICK, $\mathrm{Re}=5000$ discrete solution is an unstable fixed point under plain SIMPLE iteration. With `-DSOLVER_DEFER_GAMMA=1.0 -DSOLVER_ANDERSON_DEPTH=8 -DSOLVER_ALPHA_U=0.5 -DSOLVER_ALPHA_P=0.1`, convergence to $10^{-8}$ was achieved for $N=81$ (approximately 14,000 iterations) and $N=161$ (approximately 57,000 iterations, about 77 minutes). See `handoff.md` for details.
- `SOLVER_PROBE_INTERVAL` (default `0`): output `probe iteration u/abs(U) v/abs(U)` at the specified number of SIMPLE outer iterations; `0` disables it. Velocity is sampled at a pressure-cell center near the upper part of the cavity and the horizontal centerline, using averages of staggered-grid face values. The probe's horizontal axis is iteration count, not physical time.

## Validation

Earlier QUICK and MINMOD versions were compiled with C++17 and passed `2 2 0`, `2 3 10`, `17 9 100`, `9 17 -100`, and `41 41 1000`, with both momentum and continuity residuals below $10^{-10}$. The three nonzero rectangular-grid cases were also compared with the original Jacobi/SOR version; the maximum absolute difference over the complete $u,v,p$ fields was below $6\times10^{-10}$ using the same pressure reference. These tests used the settings in effect at the time, before continuation was enabled by default.
