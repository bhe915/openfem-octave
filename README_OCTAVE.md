# Building and Running OpenFEM on GNU Octave 11 (Linux)

This branch (`octave-11-support`) adds 64-bit GNU Octave 11 compatibility, thread-safe OpenMP (`-DOFOMP`) assembly, and MATLAB compatibility polyfills to OpenFEM.

## Prerequisites (Ubuntu / Debian)

```bash
sudo apt update
sudo apt install -y octave liboctave-dev build-essential libblas-dev liblapack-dev
```

## 1. Clone and Build the MEX Binaries

```bash
git clone https://github.com
cd openfem-octave
```

Launch Octave and compile all MEX targets (`of_mk`, `nopo2sd`, `sp_util`, `of_time`):

```matlab
addpath(pwd, fullfile(pwd, 'sdt3'));
ofutil('mexall')
clear mex
```

The compiled `.mex` binaries are placed in `sdt3/`.

## 2. Recommended Runtime Environment

To prevent OpenBLAS and OpenMP thread oversubscription when `-DOFOMP` is enabled, set `OPENBLAS_NUM_THREADS=1` before starting Octave:

```bash
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=4
export OMP_WAIT_POLICY=PASSIVE
octave
```

## 3. Running the Test Suite

```matlab
addpath(pwd, fullfile(pwd, 'sdt3'), fullfile(pwd, 'test'));
warning('off', 'Octave:possible-matlab-short-circuit-operator');
warning('off', 'Octave:deprecated-function');
set(0, 'DefaultFigureVisible', 'off');

t_all;
```

*(Note: `beam1t('testeig')` is expected to report a caught failure in standalone OpenFEM because it depends on commercial SDT thermal structures.)*

## Summary of Octave 11 Changes

* **64-bit MEX & Sparse Support (`mex/of_def.h`, `mex/of_mk.c`, `mex/of_mk_pre.c`):** Preserved 64-bit `mwSize`/`mwIndex` types, guarded MATLAB-only headers (`matrix.h`, `blas.h`), and updated sparse index handling for Octave's `SparseMatrix` layout.
* **Thread-Safe OpenMP (`mex/of_mk.c`, `mex/of_mk_pre.c`):** Hoisted `mxGet*` calls out of `#pragma omp parallel`, used thread-local element pointer buffers, and serialized sparse accumulation via `#pragma omp critical`.
* **Build System & Polyfills (`ofutil.m`, `sdt3/`, root polyfills):** Configured `mkoctfile` flags (`-DOFOMP`, `-DOCTAVE_MEX_FILE`, `-DmxGetDoubles=mxGetPr`), relaxed ARPACK `eigs` tolerances in `sdt3/fe_eig.m`, and added compatibility functions (`sdtdef.m`, `sdtcheck.m`, `contains.m`, `str2mat.m`, `rbbox.m`).
