# WRF-Hydro-GPU

[[https://zenodo.org/badge/github/1502160343.svg]](https://doi.org/10.5281/zenodo.25399590)

Experimental OpenMP target offload (`!$omp target`) GPU port of [NCAR/wrf\_hydro\_nwm\_public](https://www.google.com/search?q=https%3A%2F%2Fgithub.com%2FNCAR%2Fwrf_hydro_nwm_public) **v5.4.0** (branched from upstream `main` at commit `cbefd639`).

Offloads Noah-MP column physics, disaggregation/aggregation, subsurface routing, overland routing (`rt_option = 1`), groundwater bucket baseflow, and diffusive-wave channel routing (`channel_option = 3`) with persistent device state.

> **Status:** Research prototype verified end-to-end on our offline configuration (Noah-MP + `rt_option = 1` + `channel_option = 3` + `GWBASESWCRT = 1`, `NLAKES = 0`). See the [Testing Matrix](#testing-matrix--priority-areas-for-bug-hunting) below for supported and untested options.

## Requirements & Build

* **Compiler:** NVIDIA HPC SDK (`nvfortran 25.9` tested) with CUDA (`12.9` tested) and MPI + NetCDF/HDF5 built with `nvfortran`.
* **GPU architecture flag:** `CMakeLists.txt` currently sets `-gpu=cc86,cuda12.9 -Mnofma` (tuned for RTX 3090 / Ampere).
  Before building on another GPU, update `cc86` in `CMakeLists.txt` to match your hardware (e.g., `cc80` for A100, `cc89` for RTX 4090, `cc90` for H100).
* **Build modes:**
  * **GPU build:** configure with `-DWRF_HYDRO_OPENMP_GPU=1` (also tested with `-DSPATIAL_SOIL=1`). Links `-lcuda` for `cuCtxSetLimit` (512 MB device heap for Noah-MP automatic arrays).
  * **CPU-only build:** configure with `-DWRF_HYDRO_OPENMP_GPU=0` (compiles and links without GPU offload).

### Build (GPU)

If a Conda environment is active, deactivate it first (`conda deactivate`) so its `nc-config` / MPI libraries do not shadow NVHPC. Ensure the NVHPC MPI wrappers (`mpicc`, `mpif90`) are on `PATH`, then:

```bash
git clone https://github.com/msorockin/WRF-Hydro-GPU.git
cd WRF-Hydro-GPU

cmake -B build_nvhpc_omp_gpu \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=mpicc \
  -DCMAKE_Fortran_COMPILER=mpif90 \
  -DSPATIAL_SOIL=1 \
  -DWRF_HYDRO_OPENMP_GPU=1

cmake --build build_nvhpc_omp_gpu -j8
```

The executable is placed in `build_nvhpc_omp_gpu/Run/wrf_hydro.exe`.

If `netcdf-fortran` was built separately with `nvfortran` (instead of a system `gfortran` package), pass the NetCDF paths explicitly:

```bash
cmake -B build_nvhpc_omp_gpu \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=mpicc \
  -DCMAKE_Fortran_COMPILER=mpif90 \
  -DNETCDF_CONFIG_EXE=$(which nc-config) \
  -DNETCDF_INCLUDES_F77=<NETCDF_FORTRAN_DIR>/include \
  -DNETCDF_INCLUDES_F90=<NETCDF_FORTRAN_DIR>/include \
  -DNETCDF_MODULES=<NETCDF_FORTRAN_DIR>/include \
  -DNETCDF_LIBRARIES_F77=<NETCDF_FORTRAN_DIR>/lib/libnetcdff.so \
  -DNETCDF_LIBRARIES_F90=<NETCDF_FORTRAN_DIR>/lib/libnetcdff.so \
  -DSPATIAL_SOIL=1 \
  -DWRF_HYDRO_OPENMP_GPU=1
```

For a **CPU-only build**, replace `-DWRF_HYDRO_OPENMP_GPU=1` with `-DWRF_HYDRO_OPENMP_GPU=0`.

> **Note on sharing binaries:** A compiled `wrf_hydro.exe` is dynamically linked against the local NVHPC, CUDA, MPI, and NetCDF libraries and targets a specific `ccXX` architecture. Rebuilding from source on the target machine is strongly recommended.

## Running

Verified single-GPU execution mode:

```bash
export OMP_TARGET_OFFLOAD=MANDATORY
export OMP_NUM_THREADS=1
mpiexec -np 1 ./wrf_hydro.exe
```

To verify against CPU execution using the same GPU-compiled binary (host fallback):

```bash
export OMP_TARGET_OFFLOAD=DISABLED
export OMP_NUM_THREADS=1
mpiexec -np 1 ./wrf_hydro.exe
```

## Verified Reference Performance

Reference case: Pripyat basin (`161×163` LSM columns, `1610×1630` 300 m routing grid, `78,646` channel links, `2,650` GW buckets).

### GPU Benchmarks (1× NVIDIA RTX 3090, driver `550.144.03`, `nvfortran 25.9`, `np = 1`)

| Benchmark | Wall time | Rate | Parity |
| --- | --- | --- | --- |
| 30-day January | 41.1 s | 1.37 s/day | Bit-for-bit (`frxst`, `LDASOUT`, `HYDRO_RST`) |
| 30-day spring flood | 68.2 s | 2.27 s/day | Bit-for-bit |
| 730-day (2-year) run (baseline) | 18.0 min | 1.48 s/day | Bit-for-bit (`frxst`, `LDASOUT`, `HYDRO_RST`, `RESTART`) |
| 730-day (2-year) run (`MannN × 4`) | 16.0 min | 1.31 s/day | Verified vs. original 36-core CPU (`r = 0.99998`, `max\|ΔQ\| = 2.3%`) |
| 15+15 day restart A/B | — | — | Bit-for-bit |

### CPU vs. GPU Comparison (730-day Pripyat Run)

| Hardware / Configuration | Wall time | Rate | Speedup (RTX 3090) |
| --- | --- | --- | --- |
| **1× RTX 3090 GPU** (`np = 1`, reduced I/O, `MannN × 4`) | **16.0 min** (958 s) | **1.31 s/day** | **1.0× (ref)** |
| **40-core CPU workstation** (`mpirun -np 36`, original CPU build, identical `MannN × 4` config) | 2.76 h (9,937 s) | 13.6 s/day | **~10.4×** |
| **1× RTX 3090 GPU** (`np = 1`, reduced I/O, baseline) | **18.0 min** (1,080 s) | **1.48 s/day** | **1.0× (ref)** |
| **40-core CPU workstation** (`mpirun -np 36`, reduced I/O, standard `MannN`*) | 2.67–2.74 h (9,627–9,866 s) | 13.2–13.5 s/day | **~9.0×** |
| **40-core CPU workstation** (`mpirun -np 36`, identical `base_spin1y` tables, full I/O) | 4.62 h (16,634 s) | 22.8 s/day | **~15.4×** |
| **1-core CPU** (`OMP_TARGET_OFFLOAD=DISABLED`, 5-day measured: 1,232 s) | ~50 h (extrapolated) | 246.4 s/day | **~166×** |

*\*Higher channel Manning's `n` lowers channel velocities and reduces adaptive Courant sub-stepping, speeding up both CPU and GPU runs.*

## Testing Matrix & Priority Areas for Bug Hunting

### Verified end-to-end

* Single rank (`mpiexec -np 1`, `OMP_NUM_THREADS=1`)
* `channel_option = 3` (diffusive wave)
* `OVRTSWCRT = 1`, `rt_option = 1`, `SUBRTSWCRT = 1`
* `NLAKES = 0`, `GWBASESWCRT = 1`, `UDMP_OPT = 0`
* `RUNOFF_OPTION = 3`, `SPATIAL_SOIL = 1`
* Restart write/read continuity

### Guarded / implemented, not yet end-to-end tested (please test!)

* Multi-rank MPI (`numprocs > 1`)
* Alternative Noah-MP runoff schemes (`RUNOFF_OPTION = 1` SIMGM, `RUNOFF_OPTION = 5` MMF `WTABLE`)
* Lakes enabled (`NLAKES > 0`)
* 2D overland routing (`rt_option = 2`), `GWBASESWCRT = 3`, `UDMP_OPT = 1`
* Other domains, forcing datasets, and GPU architectures (`cc80`, `cc89`, `cc90`)

## Reporting Issues

When reporting a bug or numerical discrepancy, please include:

1. Git commit hash (`git rev-parse --short HEAD`)
2. GPU model, NVIDIA driver version, and `nvfortran --version`
3. `namelist.hrldas` and `hydro.namelist`
4. Comparison against `OMP_TARGET_OFFLOAD=DISABLED` (or `WRF_HYDRO_OPENMP_GPU=0`) on `frxst_pts_out.txt`, `LDASOUT`, or `HYDRO_RST`

## Upstream & License

This repository is based on [NCAR/wrf\_hydro\_nwm\_public](https://www.google.com/search?q=https%3A%2F%2Fgithub.com%2FNCAR%2Fwrf_hydro_nwm_public) **v5.4.0** (upstream `main` commit `cbefd639`). Original WRF-Hydro documentation and acknowledgements are preserved in [README\_UPSTREAM.md](https://www.google.com/search?q=README_UPSTREAM.md), and the original license terms remain in [LICENSE.txt](https://www.google.com/search?q=LICENSE.txt).
