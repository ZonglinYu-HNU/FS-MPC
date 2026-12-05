# FS-MPC

MATLAB R2024b with Optimization Toolbox. Open this folder in MATLAB. Each call runs the FS-MPC arm for the paper's specified virtual patients.

```matlab
s7 = run_fs_mpc("S7");
s14 = run_fs_mpc("S14");
ct84 = run_fs_mpc("CT84");
sensitivity = run_fs_mpc("sensitivity");
bands = prediction_envelopes();
```

S7 and S14 each use 200 patients with prior drug exposure. CT84 uses its own 200-patient cohort and updates the continuous infusion rate daily. The sensitivity experiments use 50 treatment-naive patients on both schedules. Run one family with `"alpha"`, `"calibration"`, `"distribution"`, or `"language"`. The nominal calibration is the `alpha_0.1` row. Language outcomes are pooled by the number of changed labels. `prediction_envelopes` returns the cycle-three prediction bounds for treatment-naive P001 in Figure 7.

```matlab
[summary, outcomes, traces] = run_fs_mpc("S7","P001");
```

`summary` reports percentages and medians. Extinction time is summarized over patients reaching extinction. `outcomes` has one row per patient and setting. The corresponding `traces` cell contains time in days, state columns `[C,T,ln(N),A]`, physical tumor count `tumorN`, input, dosing plans and solve status. Periodic inputs apply to the interval starting at each output time. CT84 inputs are sampled at each output time.

`fs_mpc.m` computes one receding-horizon decision from the observed state and a design constructed from linguistic assessments. `+fsmpc/settings.m` contains the model, limits, weights and solver settings. `patients.mat` contains the frozen virtual cohorts, sampling quantiles and label design used in the experiments.

## Figures

Run `plot_fs_mpc` to simulate the cohorts and export the FS-MPC results in Figures 4–10 as seven PDFs in `figures/`. To draw one group, use `"periodic"` (Figures 4 and 6), `"CT84"` (Figure 10), `"prediction"` (Figure 7), or `"sensitivity"` (Figures 5, 8 and 9).

```matlab
plot_fs_mpc("prediction","figures");
```

To reuse simulations, pass their outputs as the third argument. Set `data.S7`, `data.S14`, and `data.CT84` to the trajectory cells from `run_fs_mpc`, `data.outcomes` to the patient-level table from `run_fs_mpc("sensitivity")`, and `data.snapshots` to the output of `prediction_envelopes`. Only the fields for the requested group are needed. Solve times reflect the current machine. Cohort tumor trajectories display extinction at one cell on the logarithmic axis.
