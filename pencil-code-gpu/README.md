---
title: Getting the Pencil Code running on a GPU
date_created: 2026-08-18
date_updated: 2026-08-18
draft: true
---

The [Pencil Code](https://github.com/pencil-code/pencil-code) can offload its time integration to GPUs, and has been able to for years. Yet every attempt in our group to build it that way had failed, and the failures were the discouraging kind: a wall of compiler output ending in an error that pointed at nothing in particular. What I eventually found was that almost none of it was our fault. The published instructions have drifted from what the code now needs, and each point of drift produces an error that looks like a broken local environment rather than a wrong checkout. This article documents what actually works, what the failures mean when you hit them, and how to tell whether the resulting build is trustworthy.

Depending on why you are here: the software stack is a single table below; the setup recipe is one section; and if you are debugging a build that will not compile, skip to what the failures mean.

> **Scope:** everything here was established on one machine, with one NVIDIA card, using an MPI that was not CUDA-aware. Where that matters, I say so. Multi-GPU runs are untested, and nothing here has been checked on AMD hardware.

## How Pencil and Astaroth fit together

GPU acceleration in the Pencil Code is not a compile flag on the existing Fortran. It is a second code. Everything that advances the PDE variables is handed to [Astaroth](https://bitbucket.org/jpekkila/astaroth), a framework for distributed stencil computations on GPUs, which lives in its own repository and enters Pencil as the git submodule `src/astaroth/submodule`. Pencil keeps initialisation, input parsing, diagnostics, and I/O on the CPU, and copies the `f` array back from the GPU only when something needs it.

Three consequences follow, and they explain most of what goes wrong:

- **The build has two halves.** The Fortran half builds as it always did. The Astaroth half is a CMake and CUDA build, and it logs to `src/astaroth/ac_build.log`, not to the output of `pc_build`. A failure there prints a generic `make` error on your terminal and the real cause in a file you have not been told about. When a GPU build fails, read that log first.
- **`ncpus` changes meaning.** In `src/cparam.local` it becomes the number of MPI ranks, which is the number of GPUs. CPU parallelism then comes from OpenMP threads inside each rank, so `OMP_NUM_THREADS` has to be set explicitly.
- **Not every module is accelerated.** The exclusion list lives in `src/gpu_astaroth.f90`, in `initialize_GPU`. The practical inclusion list is the `@gpu_tests` array in `bin/pc_auto-test`, which names the samples upstream actually exercises on GPU. Diagnostics implemented in a non-standard way are not computed on the GPU at all and appear in the output as zeros.

That last point is worth dwelling on. A GPU build can compile, run, and produce a plausible-looking time series while silently reporting zeros for a diagnostic you care about. Checking the result against a CPU run is not optional.

## The software stack

| Requirement | Why, and what breaks without it |
|---|---|
| CUDA toolkit (NVIDIA) or HIP (AMD) | The GPU backend. Note that CUDA 13 dropped support for compute capabilities 6.0, 6.1, and 7.0, which matters for a reason given below. |
| CMake, 3.24 or newer | Astaroth's own `CMakeLists.txt` requires 3.24. A 3.22 system CMake fails to configure against CUDA 13. |
| `flex` and `bison` | Used to build Astaroth's domain-specific language compiler. |
| `python3` | Pencil transpiles its Fortran into Astaroth's DSL through a Python tool. |
| An MPI library | Required even for a single GPU. Astaroth assumes CUDA-aware MPI by default; see the section on that below if yours is not. |
| A Fortran compiler | For the Pencil half. I used gfortran 11.4 via `mpif90`. |
| HDF5 | Only if you want `IO = io_hdf5`. |

For reference, the machine used here ran Ubuntu 22.04 with CUDA 13.0, CMake 4.3.2, OpenMPI 4.1.2, gfortran 11.4, and an NVIDIA L4 (compute capability 8.9).

## Setting up a run

### Getting the source

This is the step the documentation gets wrong, and it is the one that costs the most time.

Both `doc/quick-guide/quick_start.tex` and `samples/gputest/README` tell you to check out Astaroth's `develop` branch. Pencil's `master` does not pin `develop`. Rather than trust any branch name, including the one I would write here, ask the repository what it pins:

```bash
git config --file .gitmodules --get submodule.src/astaroth/submodule.branch
git ls-tree HEAD src/astaroth/submodule
```

The first prints the branch Pencil expects; in August 2026 that was `pencil-a`. The second prints the exact commit Pencil records, which is the one its Fortran was built against.

Then take that recorded commit, and recurse, because Astaroth has a nested submodule of its own (`acc-comm`) that a non-recursive update leaves empty:

```bash
git submodule update --init --recursive
```

The documentation prescribes `--remote` here. Do not use it. `--remote` takes the tip of the tracked branch, which can be days ahead of what Pencil links against; on the day I did this, the Astaroth tip carried a commit whose message was literally "kernels lib not used anymore", while Pencil still linked that library.

### Building

In `src/Makefile.local`:

```makefile
GPU = gpu_astaroth
MULTITHREADING = openmp
```

In `src/cparam.local`, set `ncpus` to the number of GPUs, with `nprocx * nprocy * nprocz` matching. If you are switching on GPU acceleration in a run directory that already exists, re-run `pc_setupsrc` before building. Then build as usual, with the CUDA toolkit and a recent CMake ahead on `PATH`:

```bash
pc_build -f <your-compiler-config> -s
```

The `-s` (serial) flag is what `samples/gputest/README` recommends for safety.

### Running

```bash
export OMP_NUM_THREADS=8
export OMP_MAX_ACTIVE_LEVELS=2
export OMP_PROC_BIND=close,spread
export OMP_WAIT_POLICY=PASSIVE
export LD_LIBRARY_PATH=<run-dir>/src/astaroth:$LD_LIBRARY_PATH
pc_run
```

`OMP_NUM_THREADS` must be at least 2. Under SLURM, `pc_start` and `pc_run` set the threading environment for you if `--cpus-per-task` is set sensibly; without SLURM you must set it yourself.

The first GPU run in a work directory spends several minutes on preliminary steps before the simulation proper starts: Astaroth compiles its kernels at runtime and then autotunes them. This is logged to `ac_compilation.log` and `ac_autotuning.log` in the run directory. Later restarts are much faster, as long as the `*.local` files and input parameters have not changed.

## What the failures mean

Every failure I hit landed inside the Astaroth half of the build, and none of them said anything useful on the terminal. These are the four worth knowing, in the order you are likely to meet them.

### Undeclared fields in the DSL compiler

```text
FATAL AC ERROR: Undeclared variable or function used on the right hand side of an assignment
Var: F_COOL_PROF
```

This is what being on the wrong Astaroth branch looks like. The field names vary with the physics modules you have enabled; I saw `F_COOL_PROF` with the `entropy` module and `F_GLOBAL_BX_EXT` with `magnetic`. In each case the name belongs to an f-array slot that Pencil registers only when a runtime flag is set, and whose use in the Fortran is guarded accordingly, but the generated DSL had dropped the guard.

It is tempting to read this as a bug in your physics setup, and to start disabling modules. It is not. Check the submodule branch first.

### CUDA architectures that no longer exist

`src/astaroth/CMakeLists.txt` hardcodes the target GPU architectures:

```cmake
set(CMAKE_CUDA_ARCHITECTURES "60;61;70;80")
```

Two problems. Your card may not be in the list, and CUDA 13 has dropped 6.0, 6.1, and 7.0 outright, so as written this cannot compile against a current toolkit on any card at all. Set it to your own compute capability, which `nvidia-smi --query-gpu=compute_cap --format=csv` will tell you.

Note that Astaroth's own `CMakeLists.txt` is more modern here, and defaults to `native`. It is the Pencil-side wrapper that is stale, and both are built.

### Missing MPI C++ bindings

```text
undefined reference to `MPI::Datatype::Free()'
```

Recent MPI releases have removed the deprecated C++ bindings. The fix is already present in `src/astaroth/CMakeLists.txt`, sitting inside a commented-out line whose own comment explains it: `-DOMPI_SKIP_MPICXX` forces OpenMPI to use the C interface. Add that definition and the link succeeds.

### A segmentation fault immediately after GPU initialisation

If your run gets as far as `DONE initializeGPU` and then dies, and the backtrace passes through `HaloExchangeTask::sendDevice` with a `memmove` inside the MPI library beneath it, then MPI is being handed a device pointer it cannot read. Your MPI is not CUDA-aware. Confirm with:

```bash
ompi_info --parsable --all | grep mpi_built_with_cuda_support
```

The documentation tells you to fix this with `lcuda_aware_mpi=F` in `&gpu_run_pars`. **That does not work.** The flag is read correctly, and you can watch it appear as `LCUDA_AWARE_MPI=F` in `data/param2.nml`, but it does not control the halo exchange. Pencil passes that namelist value through to the DSL as a constant, whereas the halo exchange tests a separate configuration field that `src/astaroth/gpu_astaroth.cc` fills from a compile-time macro. That macro comes from `src/astaroth/Makefile`, which defaults it on. Because it is set with `?=`, exporting it before the build works:

```bash
export CUDA_AWARE_MPI=OFF
```

So the choice is fixed when you build, and the documented runtime opt-out cannot change it. This one cost me the longest, because the flag I had been told to set was visibly present in the parameter dump.

## Checking the build is trustworthy

Build the same problem twice, once with `GPU = gpu_astaroth` and once without, at the *same* MPI decomposition, and compare the time series. Matching initial conditions confirm you are comparing the integration rather than the setup.

Do not use the `reference.out` file shipped with a sample unless you are running the decomposition it was generated at. I found that the reference for one sample differed from a single-rank run at `it = 0`, before a single timestep had been taken.

Expect agreement, not bit-for-bit reproduction. In my comparison the two tracked each other to about 0.05 per cent over the run, with the largest excursion in a quantity that had just grown from zero, where a small absolute difference is a large relative one. Upstream's own auto-test excludes some samples for exactly this reason, noting that CPU and GPU sums cannot be made to agree to the tolerance the test demands.

As a physics-level check, I ran a forced small-scale dynamo at `128^3` on one GPU: isothermal, non-helical band forcing, magnetic Prandtl number 1, magnetic Reynolds number about 685, seeded with a weak random field.

![Mach number, kinetic energy, magnetic energy, and their ratio against time for a 128^3 small-scale dynamo run on a single GPU](figures/ssd-128-gpu-energy-evolution.png)

The flow spins up to Mach 0.5, the seed field decays while it does, and once the turbulence is established the field grows exponentially, by seven decades, at a rate constant to within a few per cent across the run. That is the behaviour a small-scale dynamo should show, which is a much stronger statement about the build than any single number from a unit test.

## Performance notes

Two measurements from the same card, both in double precision:

| Problem | Cost per timestep per meshpoint |
|---|---|
| `32^3` decaying MHD | 1.95 microseconds |
| `128^3` forced dynamo | 0.077 microseconds |

A 25-fold difference in per-point cost between two problems on the same hardware, purely from grid size. At `32^3` the GPU was slower than a single CPU core. If you benchmark a GPU build on a small test problem and conclude the port is not worth it, this is the trap you have fallen into. The documentation recommends subdomains of order `256^3` per GPU.

The other trap is diagnostics. They are computed on the CPU, so a dense diagnostic cadence throttles the GPU: my dynamo run held only about 22 per cent GPU utilisation with `it1=5`. Raising `it1` is the first thing to try for production throughput.

## Reproducing the figure

The plotting script is in `scripts/`, and reads a Pencil `time_series.dat` from `datasets/`:

```bash
uv run scripts/plot_energy_evolution.py
```

## Further reading

- The GPU section of `doc/quick-guide/quick_start.tex` in the Pencil source tree, which is more current than anything on the website, and the accumulated notes in `samples/gputest/README`.
- [Running Pencil-Code on Dardel GPUs](https://pencil-code.nordita.org/doc/GPUs/PC_on_Dardel_2026-04-20.pdf), notes by Vinay Kumar: the only end-to-end recipe written by a user rather than a developer, though it targets AMD hardware on a Cray system.
- [Introduction to PC-A](https://pencil-code.nordita.org/doc/GPUs/Presentation3.pdf), a developer presentation on how the Pencil and Astaroth coupling works.
- Pekkila, J., Rheinhardt, M., and Korpi-Lagg, M. J. (2026). GPU-Accelerated Test-Field Method for Astrophysical Magnetohydrodynamics and Turbulence. The primary reference for Astaroth and its domain-specific language.
