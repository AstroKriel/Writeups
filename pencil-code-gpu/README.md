---
title: Building the Pencil Code for GPU jobs
date_created: 2026-08-18
date_updated: 2026-08-18
draft: true
---

While the [Pencil Code](https://github.com/pencil-code/pencil-code) can run simulations on GPUs, setting it up to use them is not straightforward. I hit a number of hurdles, of which some were purely Halloween decoration, but others needed me to manually change parts of the build scripts. Most of these issues trace back to the GPU build being a multipart process that spans both Pencil and [Astaroth](https://bitbucket.org/jpekkila/astaroth), and to documentation that has grown out of date. This article therefore documents my experience compiling Pencil for GPUs, and what I suggest should be fixed upstream.

I have now successfully built Pencil for GPU on multiple machines, and tested both single-GPU and multi-GPU jobs. For completeness, here is the hardware I tested on:

| Environment | Number of GPUs tested | [Compute capability](https://developer.nvidia.com/cuda/gpus) | CUDA version | MPI version | CUDA-aware MPI |
|---|---|---|---|---|---|
| Interactive workstation, no scheduler | 1x L4 | 8.9 | 13.0 | OpenMPI 4.1.2 | Unavailable |
| PBS cluster | 1x and 4x A100s | 8.0 | 12.6 | OpenMPI 4.1.7 | Available and successfully enabled |
| SLURM cluster | 1x A100 | 8.0 | 12.6 | OpenMPI 4.1.6 | Available, but had to be disabled |
| SLURM cluster | 1x A40 | 8.6 | 12.6 | OpenMPI 4.1.6 | Available, but had to be disabled |

> **Note:** while some systems may have a version of OpenMPI that reports CUDA-aware support, I found that multiple GPUs using (the same) CUDA-aware MPI crashed at the first timestep, and needed `CUDA_AWARE_MPI=OFF` to run.

> **Note:** I have only tested on NVIDIA GPUs, so I cannot confirm if there are any issues specific to AMD GPUs.

## What building looks like

In Pencil, compiling and configuring a simulation are done in the same step. All the relevant context (e.g., grid resolution and decomposition, and which physics modules are enabled) is configured inside a few files stored in the run directory. Pencil then compiles the code into executables that are tied to that specific setup. This setup workflow is relatively similar between the CPU and GPU, with the GPU requiring some extra steps. I document the CPU first, then highlight what extra steps the GPU needs.

The table below outlines the software stack that CPU and GPU builds rely on.

| Dependency | Needed for CPU runs? | Needed for GPU runs? | Reason |
|---|---|---|---|
| MPI-wrapped Fortran compiler: `mpif90` | x | x | To build Pencil. |
| HDF5 | x | x | Only if `IO = io_hdf5` is enabled. |
| Compiler: `nvcc` (NVIDIA) or `hipcc` (AMD) | | x | Compiles the GPU device code. Under CUDA 13, expect to edit the hardcoded architecture list. |
| Runtime library: `CUDA::cudart_static` (NVIDIA) or `hip::host` (AMD) | | x | The GPU runtime API Astaroth links against. |
| Build system: CMake (3.24+) | | x | Required by the `CMakeLists.txt` in Astaroth. |
| Parser and lexer generators: `bison` (3.0+) and `flex` | | x | Used to build the Astaroth DSL compiler. |
| `python3` | | x | To transpile the Fortran code in Pencil into the DSL used by Astaroth. |
| C compiler | `mpicc` | `mpicc` and `cc` | Pencil and Astaroth rely on different C compilers. While Pencil uses `mpicc`, Astaroth clears `CC` before invoking CMake, which then auto-detects `cc`; see [Issue 3](#gpu-build-and-runtime-issues). |

### On CPU

Cloning Pencil is a one-time step, done once per checkout rather than once per simulation:

```bash
git clone https://github.com/pencil-code/pencil-code.git
cd pencil-code
```

A simulation is built and run with the following steps:

#### Step 1: Configure the shell environment

Source the setup script from inside the Pencil directory; this puts the Pencil commands on `PATH` and defines `PENCIL_HOME`:

```bash
source sourceme.sh
```

#### Step 2: Prepare a run directory

Copy one of the Pencil sample simulations to `<run-dir>`; this creates a simulation folder and brings over four important files with it:

```bash
cp -r $PENCIL_HOME/samples/<sample-dir> <run-dir>
```

These four files configure different aspects of the simulation:

| File | Configures |
|---|---|
| `src/Makefile.local` | physics modules and backends (e.g., CPU vs GPU) |
| `src/cparam.local` | grid resolution and processor decomposition |
| `start.in` | initial and boundary conditions |
| `run.in` | dissipation, forcing, time integration, output cadence |

Next, create the `data` subdirectory that Pencil writes simulation output to:

```bash
cd <run-dir>
mkdir -p data
```

#### Step 3: Link the codebase

`pc_setupsrc` creates `<run-dir>/src/`, then fills it with symlinks back to `PENCIL_HOME`, choosing what to link based on `Makefile.local`:

```bash
pc_setupsrc
```

#### Step 4: Compile

`pc_build` produces two executables, `start.x` and `run.x`. It reads `src/cparam.local` for the grid resolution and processor decomposition, and needs to know which compiler and MPI to use, which is provided via `--config-files`:

```bash
pc_build --config-files=<compiler-config>
```

The full list of options for `<compiler-config>` is under [`<pencil-dir>/config/compilers/`](https://github.com/pencil-code/pencil-code/tree/master/config/compilers).

#### Step 5: Run

`pc_run` launches the two executables built in the previous step, `start.x` and `run.x`:

```bash
pc_run
```

### On GPU

The backend for Pencil is provided by Astaroth, which is itself a standalone repository. It needs to be pulled into Pencil, as a submodule, along with the submodule dependency that it itself carries:

```bash
cd $PENCIL_HOME
git submodule update --init --recursive
```

This lands at `<astaroth-dir> = <pencil-dir>/src/astaroth/submodule`, and as with cloning Pencil, only needs to be run once.

> **Note:** the version of Astaroth that is pinned in `.gitmodules` is the one that should be checked out; see [Issue 2](#gpu-build-and-runtime-issues) for why.

> **Note:** not every physics module in Pencil supports running on GPU. Therefore, before building for GPU, check that all of the relevant modules are supported: the exclusion list lives in [`<pencil-dir>/src/gpu_astaroth.f90`](https://github.com/pencil-code/pencil-code/blob/master/src/gpu_astaroth.f90). Enabling a CPU-only module still compiles, but `start.x`/`run.x` fails immediately with a `fatal_error` when it runs. The list of modules that are routinely tested on GPU are those tagged with `@gpu_tests` in [`<pencil-dir>/bin/pc_auto-test`](https://github.com/pencil-code/pencil-code/blob/master/bin/pc_auto-test). Moreover, some of the Pencil diagnostics are implemented in a way that the Astaroth transpiler cannot carry over, so enabling them will yield diagnostics that silently report zero.

The CPU build and run steps that need to be repeated for each simulation, remain largely the same for GPU runs, but GPU support requires a few changes made at each of the following steps:

#### Step 2: Prepare a run directory

`src/Makefile.local` needs two lines to be added (one to compile in the GPU code, and one to enable the OpenMP threading used in step 5):

```makefile
GPU = gpu_astaroth
MULTITHREADING = openmp
```

In `src/cparam.local`, `ncpus` no longer counts CPU processors, but instead the number of GPUs to run with:

```fortran
integer, parameter :: ncpus=4, nprocx=1, nprocy=2, nprocz=2
```

#### Step 4: Compile

The edits that I discuss [later in this article](#gpu-build-and-runtime-issues) should be applied before running the next command; [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) recommends running with the `--serial` flag (likely to avoid race-conditions between Pencil and Astaroth):

```bash
pc_build --config-files=<compiler-config> --serial
```

> **Note:** A key new step in this build is the conversion of the Pencil Fortran code into the Astaroth DSL via [`<pencil-dir>/src/astaroth/transpile.py`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/transpile.py).

#### Step 5: Run

Next, a few environment variables need to be set before the simulation can be kicked off.

Since `ncpus` sets the number of MPI ranks to the number of GPUs, the number of CPUs per rank needs to be set via:

```bash
export OMP_NUM_THREADS=<value>
```

`OMP_NUM_THREADS` must be at least 2. Under SLURM, `pc_start` and `pc_run` set this automatically from a sensible `--cpus-per-task`; without a scheduler it has to be set by hand. This is set along with the other `OMP_*` settings that [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) recommends:

```bash
export OMP_MAX_ACTIVE_LEVELS=2
export OMP_PROC_BIND=close,spread
export OMP_WAIT_POLICY=PASSIVE
```

The CPU threads enable work on the Pencil side: initialisation, diagnostics, and I/O, whereas the PDE integration is all GPU-side. Astaroth also compiles into a shared library that is not on the default search path, so the executable needs `LD_LIBRARY_PATH` to know where to find it:

```bash
export LD_LIBRARY_PATH=<run-dir>/src/astaroth:$LD_LIBRARY_PATH
```

With this, the simulation is kicked off the same way as for CPU runs:

```bash
pc_run
```

The first GPU run in a work directory spends several minutes before the simulation proper starts, because Astaroth compiles its kernels at run time and then autotunes them, logging to `ac_compilation.log` and `ac_autotuning.log` in the run directory. Later restarts are much faster, as long as the `*.local` files and input parameters are unchanged.

## GPU build and runtime issues

Astaroth outputs its build logs to `<run-dir>/src/astaroth/ac_build.log`, rather than the Pencil output stream. A build failure in Astaroth will therefore only show up in the Pencil log as a generic, uninformative `make` error, with the useful error message output to `ac_build.log`. Four of the five failures below were build failures that were diagnosed by looking at `ac_build.log`.

### Issue 1: Pencil declares the wrong name

My first GPU build that had used Pencil checked out at commit `a487de49` (2026-05-18, notably before 2026-06-18), had failed inside the Astaroth DSL compiler with the following error message:

```text
FATAL AC ERROR: Undeclared variable or function used on the right hand side of an assignment
Assignment: ac_transformed_pencil_bb.x=ac_transformed_pencil_bb.x+b_ext_84_85_103.y*value(F_GLOBAL_BX_EXT)+b_ext_84_85_103.x
Var: F_GLOBAL_BX_EXT
```

It turns out that this was because `F_GLOBAL_BX_EXT` was a variable name that Pencil never declared (in this version), yet Astaroth expected it. Tracing the git history revealed that commit `81f9e6a4` (2025-09-08) edited [`<pencil-dir>/src/astaroth/DSL/fieldecs.h`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/DSL/fieldecs.h) and declared the quantity under a different name: `F_GLOBAL_EXT_BX`. This is what caused the issue; commit `6095341` (2026-06-18) later patched it. However, rather than patching this by correcting the declaration to the same name the transpiler already produces, an alias was introduced: `#define F_GLOBAL_BX_EXT F_GLOBAL_EXT_BX` in the same file. While this corrects the issue, in my opinion, this is the wrong solution and needs to be fixed properly. I say this because the transpiler already produces and references `F_GLOBAL_BX_EXT` consistently, so this indirection only introduces (a lot of) confusion. It turns out, though, that this is not an isolated issue: `fieldecs.h` holds 43 aliases of this exact same flavour, each to connect a variable name that the transpiler produces with a slightly different name in Pencil.

The GPU build has two separate stages, both of which complete before the simulation ever starts:

```text
                          transpiler        DSL compiler
build:  Pencil Fortran code ------> Pencil DSL ------> compiled GPU kernels
                                                  ^
                                              fieldecs.h
```

The fix for the time being is to use a Pencil checkout from after 2026-06-18 (`6095341`).

### Issue 2: `--remote` fetches the tip, not the pinned commit

Both [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) say to check out the `develop` branch, and the Pencil `master` branch does not pin `develop`. Rather than trust any branch name, including the one I would write here, it is better to ask the repository what it pins:

```bash
git config --file .gitmodules --get submodule.src/astaroth/submodule.branch
git ls-tree HEAD src/astaroth/submodule
```

The first prints the branch Pencil expects, which in August 2026 was `pencil-a`. The second prints the exact commit Pencil records, which is the one its Fortran code was built against. Taking the recorded commit, and recursing because Astaroth has a nested submodule of its own that a shallow update leaves empty, was enough to fix this:

```bash
git submodule update --init --recursive
```

The documentation prescribes `--remote` here, and following it is what broke my first build on the correct branch. `--remote` takes the tip of the tracked branch, which can be days ahead of what Pencil links against. On the day I tried it the Astaroth tip carried a commit whose message was literally "kernels lib not used anymore", while the Pencil `Makefile.src` still had `-lkernels` on its link line.

> **Note:** this is wrong in the documentation itself, not just missing from it. Both [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) say `git checkout develop` and `git submodule update --init --remote`. Revisit this note once upstream corrects it.

### Issue 3: CMake picks a C compiler that cannot compile

On the cluster, the Astaroth build failed at the very first step, the CMake check that the C compiler works:

```text
cc: error trying to exec 'cc1': execvp: No such file or directory
```

This one took me four build jobs to pin down, and the cause is a three-link chain. The Pencil MPI configuration, in [`config/mpi/default.conf`](https://github.com/pencil-code/pencil-code/blob/master/config/mpi/default.conf), sets the C compiler to the MPI wrapper:

```makefile
CC = mpicc
```

[`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile) then deliberately clears it, with a comment explaining why:

```makefile
# TP: mpicc does not work nicely with CMake.
#     Better to let CMake choose the compiler itself
ifeq ($(CC),mpicc)
  override CC =
endif
```

and its `cmake` invocations name no compiler at all, so CMake falls back to searching for a bare `cc`. The subtlety is that `CC` is now exported and **empty**, which CMake does not treat the same as unset.

On a personal machine `cc` is a symlink to gcc and nobody notices. On a cluster it is often a wrapper that dispatches to whichever compiler module is loaded, and when it cannot find its backend, the build stops before anything interesting happens. Two things made this hard to chase. The same configure step succeeded on the login node, because there `CC` was genuinely unset rather than empty, so CMake searched and found gcc through the loaded module. And putting a shim earlier on `PATH` did not help while the shim was a symlink, because these compiler wrappers dispatch on the name they are invoked as, so a symlink called `cc` routes straight back to the broken wrapper.

What worked was to stop letting CMake guess, by naming the compilers in both `cmake` invocations in [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile):

```makefile
cmake -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ ...
```

### Issue 4: CUDA architectures the toolkit no longer accepts

[`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt) hardcodes the target GPU architectures:

```cmake
set(CMAKE_CUDA_ARCHITECTURES "60;61;70;80")
```

On the workstation, running CUDA 13, this cannot compile at all, and not because of the card: CUDA 13 dropped compute capabilities 6.0, 6.1 and 7.0, so three of the four entries name targets the toolkit refuses. I replaced the list with the compute capability of the card I was on, which `nvidia-smi --query-gpu=compute_cap --format=csv` reports.

On the cluster, running CUDA 12, the same line compiled untouched, and an A100 at 8.0 is in the list already. So this is a toolkit-version problem rather than a Pencil-wide one, and it will become universal as sites move to CUDA 13.

[`<astaroth-dir>/CMakeLists.txt`](https://bitbucket.org/jpekkila/astaroth/src/8bc131850727a27ef0b4512edeb7fa46082238b2/CMakeLists.txt) is more modern here, choosing `native` or `all-major` rather than a fixed list, and it logged `all-major` on the cluster. It is the Pencil-side wrapper that is stale, and both are built.

### Issue 5: Missing MPI C++ bindings

Once the Astaroth library built, the Fortran link failed:

```text
libastaroth_dbl.so: undefined reference to `ompi_mpi_cxx_op_intercept'
libastaroth_dbl.so: undefined reference to `MPI::Datatype::Free()'
libastaroth_dbl.so: undefined reference to `MPI::Comm::Comm()'
```

OpenMPI still ships the deprecated C++ bindings in `mpi.h`, behind a guard that is on by default:

```c
#define OMPI_BUILD_CXX_BINDINGS 1
...
#if !defined(OMPI_SKIP_MPICXX) && OMPI_BUILD_CXX_BINDINGS && !OMPI_BUILDING
#include "openmpi/ompi/mpi/cxx/mpicxx.h"
```

so the Astaroth interface library picks up `MPI::` symbols, and the Pencil link line never adds `-lmpi_cxx` to resolve them. The fix is already in [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt), sitting inside a commented-out line whose own comment explains it, that `-DOMPI_SKIP_MPICXX` forces OpenMPI to use the C interface. Restoring that definition was enough.

I tested this rather than assuming it, by building the same sample twice on the cluster, once with the definition and once without. Without it the link failed exactly as above; with it the build completed. The same failure appeared on both machines, across OpenMPI 4.1.2 and 4.1.7, so this is one to expect rather than a local quirk.

### Issue 6: A segmentation fault after GPU initialisation

On the workstation the build finally succeeded, and the run died on the first timestep, immediately after Astaroth reported itself ready:

```text
DONE initializeGPU
Program received signal SIGSEGV: Segmentation fault - invalid memory reference.
#14 HaloExchangeTask::sendDevice ()      at src/core/task.cc:1954
#15 HaloExchangeTask::advance ()         at src/core/task.cc:2154
#17 acGridExecuteTaskGraphBase ()        at src/core/grid.cc:3055
```

with a `memmove` inside the MPI library below those frames. Pencil keeps initialisation, diagnostics, and I/O on the CPU, and hands the `f` array to Astaroth for the timestep itself; the crash means MPI is being handed a device pointer it cannot read, which means it is not CUDA-aware:

```bash
ompi_info --parsable --all | grep mpi_built_with_cuda_support
```

[`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) prescribes exactly this case, and tells you to set `lcuda_aware_mpi=F` in `&gpu_run_pars`.

> **Note:** the documentation troubleshooting section prescribes this fix for this exact crash. It does not work. Revisit this note once `lcuda_aware_mpi` actually controls the behaviour it names, or is removed.

I did, confirmed it was parsed by finding `LCUDA_AWARE_MPI=F` in `data/param2.nml`, and got the identical crash. The flag does not control the halo exchange. Pencil sends that namelist value to the DSL as a constant, in [`<pencil-dir>/src/gpu_astaroth.f90`](https://github.com/pencil-code/pencil-code/blob/master/src/gpu_astaroth.f90):

```fortran
call copy_addr(lcuda_aware_mpi,p_par(11))   ! gpu_astaroth.f90:516
```

while the halo exchange reads a different field, which the interface fills from a compile-time macro, in [`<pencil-dir>/src/astaroth/gpu_astaroth.cc`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/gpu_astaroth.cc):

```cpp
PCLoad(config, AC_use_cuda_aware_mpi, CUDA_AWARE_MPI);   // gpu_astaroth.cc:423
```

```makefile
CUDA_AWARE_MPI ?= ON            # src/astaroth/Makefile:125
```

So the choice is fixed when the code is built, and no runtime setting can change it. Because the macro is set with `?=`, exporting it before building does work:

```bash
export CUDA_AWARE_MPI=OFF
```

This one cost me the longest, because the flag I had been told to set was visibly present in the parameter dump, which made it look like the setting had taken effect and the crash was something else.

It also only applies where MPI lacks CUDA support. On the cluster, whose OpenMPI reports `mpi_built_with_cuda_support:value:true`, I left the macro at its default and the run completed normally. I had taken this for something every site needs until that run, which is a good illustration of how easily a workaround becomes folklore.

## What should be fixed upstream

None of the five problems above required understanding the numerics. They were all in the plumbing, and most could be fixed at the source:

- **Name the branch the code actually pins.** [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) both say `develop`, and `master` pins something else. Since the pin has moved before, the documentation would age better by telling users to query [`.gitmodules`](https://github.com/pencil-code/pencil-code/blob/master/.gitmodules) than by naming any branch.
- **Fix the `F_GLOBAL_BX_EXT` naming mismatch at its source, not with an alias.** `F_GLOBAL_BX_EXT` (and likely other conditionally-registered global fields) is referenced by the transpiler under one name but declared by Astaroth under a different one (`F_GLOBAL_EXT_BX`). The commit Pencil currently pins papers over this with a `#define` alias, rather than fixing the naming mismatch at its source, so other quantities with the same conditional-registration pattern could still hit the same class of error.
- **Drop `--remote` from the documented submodule command.** It selects the branch tip over the commit Pencil records, which is how a user ends up linking against an Astaroth that has removed a library Pencil still asks for.
- **Uncomment `-DOMPI_SKIP_MPICXX`.** The line and its explanatory comment are already in [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt). Every OpenMPI build I tried needed it.
- **Pass compilers to CMake explicitly.** Clearing `CC` to empty and letting CMake guess works on a workstation and fails on a cluster. Since [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile) already decides that `mpicc` is the wrong answer, it may as well say what the right one is.
- **Let the Pencil-side [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt) follow the lead of the submodule** on CUDA architectures. [`<astaroth-dir>/CMakeLists.txt`](https://bitbucket.org/jpekkila/astaroth/src/8bc131850727a27ef0b4512edeb7fa46082238b2/CMakeLists.txt) already chooses `native` or `all-major`; the hardcoded `60;61;70;80` in the wrapper is what breaks under CUDA 13.
- **Make `lcuda_aware_mpi` do something, or remove it.** A namelist flag that is parsed, echoed into `param2.nml`, and has no effect on the behaviour it names is worse than no flag at all, because it looks like the fix has been applied.
