# Debt-limit contractions in continuous-time heterogeneous-agent models

Replication code for **“Computing Debt-Limit Contractions in Continuous-Time Heterogeneous-Agent Models.”**

<img src="./figures/Figure1.png" alt="Figure 1" width=600>

# Main results

This part replicates Figures 1 and 2 of the paper. The code for the online appendix is in the folder `online_appendix` (see [Online appendix](#online-appendix) below).

## Run the replication

Open MATLAB in the repository root and run:

```matlab
run_all
```

All settings that a reader is likely to change appear at the top of `run_all.m`, including:

- parallel or serial execution
- the terminal debt limits and minimum drifts
- the exponential wealth grid
- the transition horizon and time grid
- the calibration
- the numerical tolerances

The default run computes:

- 19 terminal debt limits
- $\tilde{S}$ values `stil = 0.0001` and `stil = 0.0005`
- general equilibrium and partial equilibrium
- 76 transitions in total
- Figure 1 in EPS, PDF, and PNG formats

## Parallel execution

Set at the top of `run_all.m`:

```matlab
USE_PARALLEL = true;
NUM_WORKERS  = [];
```

The code computes the common initial steady state first. It then computes all terminal steady states in one `parfor` batch, followed by all transitions in a second `parfor` batch.

For serial execution:

```matlab
USE_PARALLEL = false;
```

## Resume behavior

```matlab
RESUME = true;
```

reuses existing MAT files. Set `RESUME = false` after changing the calibration, grid, time grid, or solver tolerances.

## Numerical grids

The wealth grid is exponential with:

```matlab
I           = 401
bmax        = 100
```

The terminal debt limits can be inserted as exact grid nodes. Set ```exact_anchors = 1``` for this option. Results are identical without exact terminal debt limit grid nodes anyways.

The transition horizon is:

```matlab
T = 2000;
```

There are two options for coarse and fine time grids. The number of periods is ```perds```. Their full construction is visible in `run_all.m`.

## Output files

```text
output/
    steady_states/
        SS_initial_b0_-1.000.mat
    stil_0.0001/
        steady_states/
            SS_GE_bT_-0.500_stil_0.0001.mat
            SS_PE_bT_-0.500_stil_0.0001.mat
            ...
        transitions/
            TR_GE_bT_-0.500_stil_0.0001_T2000_perds324.mat
            TR_PE_bT_-0.500_stil_0.0001_T2000_perds324.mat
            ...
        PEGE_grid_results.mat
    stil_0.0005/
        ...
figures/
    Figure1.eps
    Figure1.pdf
    Figure1.png
```

The benchmark GE transition with `bT = -0.5` and `stil = 0.0001` stores the complete distribution path needed for panel (a). Other transition files store paths and welfare results required for Figure 1.

## Code structure

```text
run_all.m
src/
    build_grid.m
    solve_steady_state.m
    solve_stationary_kfe.m
    solve_transition.m
    inequality_stats.m
    saf.m
    plot_main_v2.m
```

- `solve_steady_state.m` contains the stationary HJB, policy construction, generator, market-clearing loop, and calls the stationary KFE.
- `solve_transition.m` contains the backward HJB system, the forward KFE, the on-impact welfare calculation, and time-dependent distributional statistics.
- `inequality_stats.m` contains the nodal-mass calculations for debtor shares, Gini coefficients, and the Lorenz curve.
- `saf.m` creates the non-uniform wealth grid that exactly hits the terminal debt limits and keeps the wealth grid step growing smoothly
- `plot_main_v2.m` loads saved results and exports Figure 1 in the paper.

## Figure 2

<img src="./online_appendix/figures/Fig2_paths.png" alt="Figure 2" width=800>

Figure 2 is drawn by `online_appendix/paper_fig2.m` from the saved results of Section 1 of the online appendix (`online_appendix/output/section1`). Open MATLAB in the folder `online_appendix` and run:

```matlab
paper_fig2
```

It saves the figure as `online_appendix/figures/Fig2_paths.pdf` and `.png`. To recompute the results it uses, run Section 1 of the online appendix code (`SECTIONS = 1` in `run_appendix.m`).

# Online appendix

The folder [`online_appendix`](./online_appendix) contains the code, saved results and figures for the online appendix. Its README explains how to run each section.
