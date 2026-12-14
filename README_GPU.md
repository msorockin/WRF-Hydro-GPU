# WRF-Hydro OpenMP Target GPU Port (`gpu-port`)

OpenMP target offload (`!$omp target`) port of NCAR `wrf_hydro_nwm_public` (branch `gpu-port`, built on top of `kivva-routing-port`).

Offloads Noah-MP column physics, disaggregation/aggregation, subsurface routing, overland routing (`rt_option = 1`), groundwater bucket baseflow, and diffusive-wave channel routing (`channel_option = 3`) with persistent device state.

## Requirements & Build

* **Compiler:** NVIDIA HPC SDK (`nvfortran 25.9` tested) with CUDA (`12.9` tested) and MPI + NetCDF/HDF5.

* **GPU architecture flag:** `CMakeLists.txt` currently sets `-gpu=cc86,cuda12.9 -Mnofma` (tuned for RTX 3090 / Ampere).

  Before building on another GPU, update `cc86` in `CMakeLists.txt` to match your hardware (e.g., `cc80` for A100, `cc89` for RTX 4090, `cc90` for H100).

* **Build modes:**

  * **GPU build:** configure with `-DOPENMP_GPU=1` (also tested with `SPATIAL_SOIL=1`). Links `-lcuda` for `cuCtxSetLimit` (512 MB device heap for Noah-MP automatic arrays).

  * **CPU-only build:** configure with `-DOPENMP_GPU=0` (compiles and links without GPU offload).

> **Note on sharing binaries:** A compiled `wrf_hydro.exe` is dynamically linked against the local NVHPC, CUDA, MPI, and NetCDF libraries and targets a specific `ccXX` architecture. Rebuilding from source on the target machine is strongly recommended.

## Running

Verified single-GPU execution mode:

```
export OMP_TARGET_OFFLOAD=MANDATORY
export OMP_NUM_THREADS=1
mpiexec -np 1 ./wrf_hydro.exe

```

To verify against CPU execution using the same GPU-compiled binary (host fallback):

```
export OMP_TARGET_OFFLOAD=DISABLED
export OMP_NUM_THREADS=1
mpiexec -np 1 ./wrf_hydro.exe

```

## Verified Reference Performance

Reference case: Pripyat basin (`161×163` LSM columns, `1610×1630` 300 m routing grid, `78,646` channel links, `2,650` GW buckets).

### GPU Benchmarks (1× NVIDIA RTX 3090, driver `550.144.03`, `nvfortran 25.9`, `np = 1`)

| Benchmark | Wall time | Rate | Parity | 
| ----- | ----- | ----- | ----- | 
| 30-day January | 41.1 s | 1.37 s/day | Bit-for-bit (`frxst`, `LDASOUT`, `HYDRO_RST`) | 
| 30-day spring flood | 68.2 s | 2.27 s/day | Bit-for-bit | 
| 730-day (2-year) run | 18.0 min | 1.48 s/day | Bit-for-bit (`frxst`, `LDASOUT`, `HYDRO_RST`, `RESTART`) | 
| 15+15 day restart A/B | — | — | Bit-for-bit | 

### CPU vs. GPU Comparison (730-day Pripyat Run)

| Hardware / Configuration | Wall time | Rate | Speedup (RTX 3090) | 
| ----- | ----- | ----- | ----- | 
| **1× RTX 3090 GPU** (`np = 1`, reduced I/O) | **18.0 min** (1,080 s) | **1.48 s/day** | **1.0× (ref)** | 
| **40-core CPU workstation** (`mpirun -np 36`, reduced I/O, standard `MannN`\*) | 2.67–2.74 h (9,627–9,866 s) | 13.2–13.5 s/day | **\~9.0×** | 
| **40-core CPU workstation** (`mpirun -np 36`, identical `base_spin1y` tables, full I/O) | 4.62 h (16,634 s) | 22.8 s/day | **\~15.4×** | 
| **1-core CPU** (`OMP_TARGET_OFFLOAD=DISABLED`, 5-day measured: 1,232 s) | \~50 h (extrapolated) | 246.4 s/day | **\~166×** | 

*\*Standard `CHANPARM.TBL` Manning's `n` (`0.09–0.02`, 5× higher than `base_spin1y`) lowers channel velocities and reduces adaptive Courant sub-stepping, speeding up both CPU and GPU runs.*

## Testing Matrix & Priority Areas for Bug Hunting

### Bit-for-bit verified

* Single rank (`mpiexec -np 1`, `OMP_NUM_THREADS=1`)

* `channel_option = 3` (including `kivva_channel_option = 0/1`)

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

4. Comparison against `OMP_TARGET_OFFLOAD=DISABLED` (or `OPENMP_GPU=0`) on `frxst_pts_out.txt`, `LDASOUT`, or `HYDRO_RST`