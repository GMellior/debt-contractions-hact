# Online appendix: replication code

Replication code for the online appendix to **"Computing Debt-Limit Contractions in Continuous-Time Heterogeneous-Agent Models."**

## Run the replication

Open MATLAB in this folder and run:

```matlab
run_appendix
```

The calibration, the wealth grid, the benchmark time grid and the numerical tolerances at the top of `run_appendix.m` are the same as in `run_all.m`. Choose the sections to run with

```matlab
SECTIONS = 1;
```

Settings specific to a section are at the top of that section's script. Sections 7.1 and 7.2 are selected as `7.1` and `7.2`, for example `SECTIONS = [1 7.1];`.

`run_appendix.m` first computes the initial steady state and the terminal steady states the chosen sections need. It then runs each section. With `USE_PARALLEL = true`, the terminal steady states and the transitions are solved with `parfor`. As in the paper's `run_all.m`, the terminal steady states are then solved on the parallel workers, which use one computational thread each. `RESUME = true` reuses existing .mat files. Set `RESUME = false` after changing the calibration, the grids or the tolerances.

The folder `output` contains the saved results of a full run. With `RESUME = true`, `run_appendix` loads them and writes the results files and figures again without recomputing them. To recompute every result from scratch, set `RESUME = false`.

## Section 1: implementation paths and prices

`section1_paths.m` computes:

- the paths that reach $\underline b_T=-0.5$ at year 10 (front-loaded, linear, back-loaded, announced), and linear phase-ins of 1 to 20 years for $\chi=0.5$ and $\chi=1$, in general equilibrium and at fixed prices (Table 1, Figure 1, saved as `Fig2`);
- the best path in the family $\underline b_t=\underline b_0+(\underline b_T-\underline b_0)\min\{\max(t-a,0)/\tau,1\}^p$: a coarse grid over $(a,\tau,p)$, then a local search from its best point (stars in Figure 1(d));
- contractions announced at $t=0$ and implemented at $\tau=0,1,\dots,20$ (dashed lines in Figure 1(d)).

The general equilibrium transitions use Anderson acceleration of the capital path iteration. The stopping rule is the same as in the paper: the largest change in the capital path is below $10^{-6}$.

## Figure 2 of the paper

`paper_fig2.m` draws Figure 2 of the paper from the saved results of Section 1 (`output/section1`). After Section 1 has run, run

```matlab
paper_fig2
```

It saves the figure as `figures/Fig2_paths.pdf` and `figures/Fig2_paths.png`.

## Section 2: search over monotone implementation paths

`section2_search.m` starts from the best path of Section 1 ($\chi=0.5$). It represents a monotone path of the operative limit by the ordered dates $t_1\le\dots\le t_{85}$ at which the 85 grid points in $[\underline b_0,\underline b_T)$ stop admitting new borrowing. It computes:

- the directional checks at the best one-step tightening: shifting the whole contraction, and delaying the shallower part of it, for each of the 84 splits (107 transitions on one time grid);
- the same directional derivatives from the gradient approximation of Online Appendix Section 6, as a check;
- the projected gradient search over all 85 dates, from four starting paths (Table 2, Figure 2). Every step re-solves the general equilibrium, and a step is accepted only if welfare rises;
- the end points of the searches and one-step tightenings at 7.90 to 8.60 years on one common time grid (Table 2).

The transitions in this section use a tolerance of $10^{-8}$ on the capital path. Section 2 takes about two hours with 8 workers, almost all of it in the search. The search saves its state after every round, and with `RESUME = true` it continues from there if interrupted, with the same results.

## Section 3: deadlines for the operative limit

`section3_deadline.m` requires the operative limit to reach $\underline b_T=-0.5$ by year $T$, for $T=3$ and $T=5$, so that the switch-on dates satisfy $0\le t_1\le\dots\le t_{85}\le T$. It computes:

- the directional checks at the one-step tightening at $T$: advancing the deepest $k$ grid points by 0.25 years, for $k=1,\dots,85$, with two of these directions checked against general equilibrium finite differences;
- the projected gradient search over the 85 dates with the deadline, from an immediate contraction, a linear phase-in completed at $T$ and a back-loaded path completed at $T$;
- the end points and the one-step tightenings at $T$, $T-0.5$ and $T-1$ on one common time grid (Table 3).

The transitions use a tolerance of $10^{-8}$ on the capital path, as in Section 2. Section 3 takes about 20 minutes with 8 workers.

## Section 4: other contraction sizes

`section4_sizes.m` repeats the main checks for $\chi=0.3,0.5,0.7,0.8,0.9,1.0,1.1$ and $1.2$. It computes:

- for each $\chi$, one-step tightenings announced at $t=0$ and implemented at $a=0,1,\dots,16$ years. The best lead $a^*(\chi)$ is the vertex of a parabola through the best three dates, rounded to two decimals (Table 4);
- the directional checks at the one-step tightening at $a^*(\chi)$: delaying and advancing the whole contraction, delaying the shallower part and advancing the deeper part at every grid point. For each $\chi$, the least negative delay is also computed as a general equilibrium finite difference (Table 4);
- for $\chi=1.2$, the projected gradient search over the 162 ordered dates, from the one-step tightening at $a^*$ and from a linear phase-in over 8 years, and the end points and the one-step tightening on one common time grid.

`run_appendix.m` also computes the terminal steady states for the other contraction sizes. Their limits are taken from the wealth grid (`bT_grid`), so that each one is exactly a grid point. Section 4 takes about two hours with 8 workers, most of it in the search.

## Section 5: minimum drift for legacy debt

`section5_drift.m` computes transition welfare for $\chi=0.5$ for twelve values of the minimum drift $\widetilde S$ of legacy debt, from 0 to 0.05, for the immediate contraction and for the one-step tightening announced at $t=0$ and implemented at year 8.2 (Table 5). $\widetilde S$ applies during the transition. The terminal value function is that of the steady state with $\widetilde S=0.0001$. As a check, $\widetilde S=0.0005$ is also solved with its own terminal steady state, which `run_appendix.m` computes.

All transitions use one time grid: the benchmark grid plus 8.2 and $8.2\pm0.25$ (327 points). Section 5 takes a few minutes with 8 workers.

## Section 6: the welfare derivative with respect to the path

`section6_derivative.m` splits the welfare change from delaying the contraction into a direct effect and a price effect, at the best one-step tightening $a^*$ of Section 2 and on the time grid of its directional checks. It computes:

- the general equilibrium transitions for the one-step tightening at $a^*$ and $a^*\pm0.25$;
- the same three paths, and the delays of grid points $k,\dots,85$ by 0.25 years for $k=2,\dots,85$, at the baseline path of prices (the direct effect);
- for a delay of the whole contraction, the price effect as the general equilibrium change minus the direct effect, and, as a check, the price term $\int_0^\infty e^{-\rho t}\,\Xi_t\,\delta K_t\,dt$;
- for each delay of grid points $k,\dots,85$, the price effect, from the general equilibrium changes of Section 2;
- the sign of $\Xi_t$ along the baseline transition.

The comparison of the gradient approximation with the general equilibrium finite differences over the 84 splits is in the output of Section 2. Section 6 takes about a minute with 8 workers.

## Section 7.1: a wage-indexed limit under an aggregate productivity shock

`section7_1_wage.m` indexes the limit to the wage, $\underline b_t=-(w_t/w_0)^8$, and studies an unexpected rise in TFP that dies out, $A_t=A(1+\varepsilon e^{-0.25t})$, for $\varepsilon=0.02$ and $0.05$. It computes:

- the initial steady state on the wealth grid extended down to $-1.6$ with the spacing it has at $-1$. This steady state is solved in the main matlab session;
- for each shock, the transition with the limit fixed at $-1$ and the transition with the indexed limit. For the indexed limit, the dates at which the limit crosses each grid point are solved for jointly with the transition: the crossing dates are added to the time grid, the transition is solved, the equilibrium wage gives new crossing dates, and the update is damped by one half until the dates change by less than $10^{-4}$ years (Table 6);
- Figure 3 (`fig_wage_pos`), for $\varepsilon=0.05$.

The time grid is the benchmark grid plus steps of 0.05 years up to 50 years. The tolerance on the capital path is $10^{-8}$. The TFP path enters the transition solver through `num.A_path`. Section 7.1 takes about half an hour with 8 workers; the two shocks run in parallel.

## Section 7.2: aggregate shocks, credit regimes

`section7_2_regimes.m` solves a Krusell–Smith economy with the paper's households and firm and two credit regimes: loose ($\underline b=-1$) and tight ($\underline b=-0.5$, with the extended state constraints and $\widetilde S=0.0001$ below $-0.5$). The economy switches from loose to tight at rate $1/15$ and back at rate $1/5$. Households forecast capital and a second aggregate state with a law of motion estimated by regime. The code is in `src/regimes/`, and it runs in the main matlab session. It computes:

- the deterministic steady states of both regimes on a 230 point wealth grid (step 0.0125 on $[-1,0]$), and the paper's perfect foresight tightening on the 0.05-year time step of the simulation;
- the Krusell–Smith fixed point for five laws of motion (Table 7): linear in $\log K$; in $\log K$ and the mass below $-0.5$; in $\log K$ and aggregate household debt $D$; with $D\log K$ added; and a nodal rule in $(K,D)$. Each simulation runs 3000 years with a 200-year burn-in;
- for the rule in $(\log K,D)$: two other regime draws, a 6000-year sample and wealth grids with 330 and 500 points;
- the check that, at zero switching rates, the regime HJB reproduces the steady state solver;
- the rare-switch checks: both switching rates equal to $\varepsilon$, against the perfect foresight tightening;
- the risky loose steady state, the responses to a crunch, and the perfect foresight tightening from the risky loose steady state;
- Figure 4 (`fig_regimes`).

Section 7.2 takes about two hours; the run on the 500 point grid alone takes about 35 minutes. Every Krusell–Smith run saves a checkpoint after each iteration and resumes from it if interrupted.

## Output files

```text
output/
    steady_states/
        SS_initial_b0_-1.000.mat
        SS_GE_bT_-0.500_stil_0.0001.mat
        ...
    section1/
        S1_paths.mat
        S1_search_bT_-0.50.mat
        S1_search_bT_0.00.mat
        S1_announced.mat
        section1_results.txt
    section2/
        S2_kkt.mat
        S2_gradient_check.mat
        S2_search.mat
        S2_common_grid.mat
        section2_results.txt
    section3/
        S3_kkt.mat
        S3_search.mat
        S3_common_grid.mat
        section3_results.txt
    section4/
        S4_lead.mat
        S4_kkt.mat
        S4_search.mat
        S4_common_grid.mat
        section4_results.txt
    section5/
        S5_drift.mat
        section5_results.txt
    section6/
        S6_derivative.mat
        section6_results.txt
    section7_1/
        S7_1_wage.mat
        section7_1_results.txt
    section7_2/
        S7_2_pf_tighten.mat
        S7_2_sol_<rule>.mat           (one per law of motion and robustness run)
        S7_2_val_<check>.mat          (rare-switch checks)
        S7_2_risky.mat
        S7_2_decomp.mat
        section7_2_results.txt
figures/
    Fig2.eps
    Fig2.pdf
    Fig2.png
    Fig2_paths.pdf
    Fig2_paths.png
    fig_pgsearch85.png
    fig_wage_pos.pdf
    fig_wage_pos.png
    fig_regimes.pdf
    fig_regimes.png
```

Section 7.1 also saves its initial steady state on the extended grid in `steady_states/`, and Section 7.2 the steady states on its wealth grids.

## Code structure

```text
run_appendix.m
section1_paths.m
section2_search.m
section3_deadline.m
section4_sizes.m
section5_drift.m
section6_derivative.m
section7_1_wage.m
section7_2_regimes.m
paper_fig2.m
src/
    build_grid.m
    saf.m
    solve_steady_state.m
    solve_stationary_kfe.m
    inequality_stats.m
    solve_transition_path.m
    make_path.m
    path_from_dates.m
    extend_grid.m
    crossing_dates.m
    path_from_crossings.m
    plot_fig2.m
    plot_fig_pgsearch85.m
    plot_fig_wage_pos.m
    plot_fig_regimes.m
    regimes/
        ar_grid.m, ar_agg_grid.m, ar_regime_path.m, ar_moment_weights.m
        ar_hjb.m, ar_simulate.m, ar_regs.m, ar_plm_eval.m, ar_plm_fit.m
        ar_solve.m, ar_denhaan.m, ar_run_ks.m, ar_steady_states.m
        ar_validation.m, ar_check_zero_rates.m, ar_risky.m
```

- `solve_transition_path.m` solves the transition for any path of the operative debt limit. It contains the backward HJB system with the extended state constraints, the forward KFE, the capital path iteration and the welfare calculation. An optional path of TFP (`num.A_path`) gives an unexpected TFP shock, and an optional initial distribution (`num.g0`) starts the path away from the initial steady state.
- `make_path.m` builds the time grid and the path of the limit for a member of the path family.
- `path_from_dates.m` gives the path of the operative limit on a time grid from the switch-on dates of the grid points.
- `extend_grid.m` extends the wealth grid below $-1$; `crossing_dates.m` gives the dates at which a path of the limit crosses the grid points, and `path_from_crossings.m` the time grid and the path of the operative limit from those dates.
- `regimes/` contains the credit regime model of Section 7.2. `ar_hjb.m` solves the HJB on (b, z, K, x, regime) with the extended state constraints in the tight regime; `ar_simulate.m` runs the KFE along a regime path on the fixed wealth grid; `ar_plm_fit.m` re-estimates the law of motion; `ar_solve.m` iterates to the fixed point; `ar_denhaan.m` computes the den Haan (2010) errors.
- `plot_fig2.m`, `plot_fig_pgsearch85.m`, `plot_fig_wage_pos.m` and `plot_fig_regimes.m` export Figures 1 to 4 of the online appendix.
