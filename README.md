# Convolution quadrature with adaptive history compression

This repository accompanies *Convolution Quadrature with Adaptive History
Compression for Variable-Order Fractional Reaction–Diffusion Equations* by
Pu Yuan and Paul Zegeling. See [CITATION.cff](CITATION.cff) for citation information.

MATLAB code for backward Euler convolution quadrature with variable-order Scarpi
memory. The experiments compare full-history evaluation (BE-FH) with adaptive
blockwise sum-of-exponentials (SOE) compression. The stiff ODE experiment also
includes a single-tail SOE comparison.

## Requirements

Tested with MATLAB R2026a Update 5 on Windows. The paper experiments use base
MATLAB. The optional `*_vpa*` inversion routines require Symbolic Math Toolbox.

## Run an experiment

Open a script in MATLAB, edit its **Parameters** section as needed, and run the
entire script.

| Script | Experiment |
| --- | --- |
| [experiment_ode.m](experiments/experiment_ode.m) | Manufactured stiff ODE: convergence and compression comparisons |
| [experiment_nagumo.m](experiments/experiment_nagumo.m) | Two-dimensional Nagumo equation |
| [experiment_fhn.m](experiments/experiment_fhn.m) | Two-dimensional FitzHugh-Nagumo system |

Alternatively, run the chosen experiment from the repository root:

```matlab
run(fullfile('experiments','experiment_ode.m'))
run(fullfile('experiments','experiment_nagumo.m'))
run(fullfile('experiments','experiment_fhn.m'))
```

Each script adds `src/` to the MATLAB path and uses the paper parameters by
default. Set a new `output_name` for each run: the scripts require an unused
output directory. Full PDE experiments retain solution and right-hand-side
histories and can require substantial time and memory.

## Outputs and timing

Results are saved in `output/ode/`, `output/nagumo/`, or `output/fhn/`:
numerical data (MAT and CSV), configuration and diagnostics (JSON), a run log,
and figures (FIG, PNG, and PDF). Each run records its parameters, MATLAB version,
platform, and source hashes. PDE MAT files contain final states, compact
partitions, iteration histories, and diagnostics.

ODE timings use three repetitions with separate phase medians; totals include
weight recovery, SOE fitting, and implicit stepping. PDE timings use one run and
include fitting and restarted solves; shared weight recovery is excluded.
History-only comparisons replay the same stored right-hand-side sequence.
Forcing construction, defect diagnostics, saving, and plotting are outside the
reported timings.

License: [MIT](LICENSE).
