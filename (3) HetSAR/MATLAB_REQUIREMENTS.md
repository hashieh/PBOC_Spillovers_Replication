# HetSAR computing environment and MATLAB requirements

Environment recorded on October 8, 2026.

## Reference system

- Computer: MacBook Pro (`MacBookPro18,3`)
- Processor: Apple M1 Pro
- Processor cores: 8 (6 performance and 2 efficiency)
- Memory: 32 GB
- Architecture: Apple silicon (`arm64`; MATLAB identifier `MACA64`)
- Operating system: macOS 27.2, build `26B5101f`

## Reference MATLAB installation

- MATLAB R2026a Update 2
- Version: `26.1.0.3251617`
- Installation: native Apple-silicon MATLAB

This is the environment used to run and check the replication code. Earlier MATLAB releases may work if they support all functions listed below, but they have not been validated for this package.

## Required MathWorks products

1. **MATLAB**
   - Matrix and table operations
   - MAT-file and CSV input/output
   - Interactive dialogs (`inputdlg` and `listdlg`)
   - Random-number control and the custom seeded multistart loop
2. **Optimization Toolbox**
   - Required for constrained maximum-likelihood estimation with `fmincon`
3. **Statistics and Machine Learning Toolbox**
   - Required for the wild bootstrap functions `normrnd` and `randsample`

No third-party MATLAB packages are required.

Although Global Optimization Toolbox is installed on the reference computer, it is **not required**. The replication code does not call MATLAB's `MultiStart` or `GlobalSearch`. It implements multistart directly by running `fmincon` from the default initial value and 10 seeded random initial values, then retaining the result with the lowest negative-log-likelihood objective.

Econometrics Toolbox, Simulink, and the other MathWorks products installed on the reference computer are not used by the HetSAR MATLAB workflow.

## Entry scripts

- Main country-industry specification: `Country Industry/mainresults.m`
- Robust-shock specification: `Country Industry (Robust Shock)/robusthetsar.m`
- Truncated-sample specification: `Country Industry (Truncated)/truncatedhetsar.m`
- Country-level specification: `Country Level/countrylevelhetsar.m`

Each entry script uses relative paths, adds its own `subroutines` directory to the MATLAB path, and writes generated results to the corresponding `output` directory. Run the desired entry script from desktop MATLAB because it asks interactively for the number of bootstrap repetitions, IO-matrix year, and network direction.

## Included MATLAB routines

The following project routines are bundled inside each specification's `subroutines` directory and do not need to be installed separately:

- `sample_prep.m`
- `spregs_prep_fn.m`
- `spregs_run_fn.m`
- `spregs_bs_fn.m`
- `fn_ml_Npsi_NKbeta_Nsgmsq.m`
- `fn_varml_sandwich_Npsi_NKbeta_Nsgmsq.m`
- `decomposition_vec_fn.m`

## Random-number reproducibility

- Point estimation uses the fixed multistart seed `1234`.
- The default start and 10 seeded random starts are evaluated, and the minimum objective is selected.
- The observation-level Mammen bootstrap separately sets the seed to the bootstrap counter (`rng(b)`) for every replication.
- The multistart routine restores the prior random-number state before the bootstrap begins.

Given identical input files, code, bootstrap count, MATLAB release, and toolbox versions, the point estimates and bootstrap standard errors are reproducible. Very small floating-point differences may remain across operating systems or MATLAB releases.

## Installation check

Run the following in MATLAB to record the installed versions:

```matlab
ver
```

The required toolbox licenses can be checked with:

```matlab
license('test','Optimization_Toolbox')
license('test','Statistics_Toolbox')
```

Each command should return `1` when the corresponding toolbox license is available.

