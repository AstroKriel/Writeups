---
title: Building the Pencil Code for GPU jobs
date_created: 2026-08-18
date_updated: 2026-08-20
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

## Build steps

In Pencil, compiling and configuring a simulation are done in the same step. All the relevant context (e.g., grid resolution and decomposition, and which physics modules are enabled) is configured inside a few files stored in the run directory. Pencil then compiles the code into executables that are tied to that specific setup. This setup workflow is relatively similar between the CPU and GPU, with the GPU requiring some extra steps. I document the CPU first, then highlight what extra steps the GPU needs.

The table below outlines the software stack that both CPU and GPU builds depend on.

| Dependency | Needed for CPU runs? | Needed for GPU runs? | Reason |
|---|---|---|---|
| MPI-wrapped Fortran compiler: `mpif90` | x | x | To build Pencil. |
| HDF5 | x | x | Only if `IO = io_hdf5` is enabled. |
| Compiler: `nvcc` (NVIDIA) or `hipcc` (AMD) | | x | Compiles the GPU device code. Under CUDA 13, expect to edit the hardcoded architecture list; see [Issue 4](#gpu-build-and-runtime-issues). |
| Runtime library: `CUDA::cudart_static` (NVIDIA) or `hip::host` (AMD) | | x | The GPU runtime API Astaroth links against. |
| Build system: CMake (3.24+) | | x | Required by the `CMakeLists.txt` in Astaroth. |
| Parser and lexer generators: `bison` (3.0+) and `flex` | | x | Used to build the Astaroth DSL compiler. |
| `python3` | | x | To transpile the Fortran code in Pencil into the DSL used by Astaroth. |
| C compiler | `mpicc` | `mpicc` and `cc` | Pencil and Astaroth rely on different C compilers. While Pencil uses `mpicc`, Astaroth clears the `CC` environment variable before invoking CMake, which then auto-detects `cc`; see [Issue 3](#gpu-build-and-runtime-issues). |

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
TP: Better to use: 
```bash
pc_newrun  $PENCIL_HOME/samples/<sample-dir> <run-dir>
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

#### Step 3: Symlink the codebase

`pc_setupsrc` creates `<run-dir>/src/`, then fills it with symlinks back to `PENCIL_HOME`, choosing what to symlink based on `Makefile.local`:

```bash
pc_setupsrc
```

#### Step 4: Compile

`pc_build` produces two executables, `start.x` and `run.x`. It reads `src/cparam.local` for the grid resolution and processor decomposition, and needs to know which compiler and MPI to use, which is provided via `--config-files`:

```bash
pc_build --config-files=<compiler-config>
```

The compile and linking steps are:

1. `compile(Pencil Fortran code) -> Pencil objects`
2. `link(Pencil objects) -> start.x and run.x`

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

> **Note:** not every physics module in Pencil supports running on GPU. Therefore, before building for GPU, check that all of the relevant modules are supported: the exclusion list lives in [`<pencil-dir>/src/gpu_astaroth.f90`](https://github.com/pencil-code/pencil-code/blob/master/src/gpu_astaroth.f90#L211) (line 211). Enabling a CPU-only module still compiles, but `start.x`/`run.x` fails immediately with a `fatal_error` when it runs. The list of modules that are routinely tested on GPU are those tagged with `@gpu_tests` in [`<pencil-dir>/bin/pc_auto-test`](https://github.com/pencil-code/pencil-code/blob/master/bin/pc_auto-test#L273) (line 273). Moreover, some of the Pencil diagnostics are implemented in a way that the Astaroth transpiler cannot carry over, so enabling them will yield diagnostics that silently report zero.

TP: small nitpick but the diagnostics are never transpiled, instead the problem with zero diagnostics is usually that it depends on rhs functions which are never executed on the CPUs on GPUs.

The CPU build and run steps that need to be repeated for each simulation, remain largely the same for GPU runs, but GPU support requires a few changes made at each of the following steps:

#### Step 2: Prepare a run directory

`src/Makefile.local` needs these two lines present (one to compile in the GPU code, and one to enable the OpenMP threading used in step 5); some samples, like `decay-reconnection`, already include them, so check before adding:

```makefile
GPU = gpu_astaroth
MULTITHREADING = openmp
```

TP: MULTITHREADING = openmp, is not needed GPU = gpu_astaroth is sufficient.

In `src/cparam.local`, `ncpus` no longer counts CPU processors, but instead the number of GPUs to run with:

```fortran
integer, parameter :: ncpus=4, nprocx=1, nprocy=2, nprocz=2
```

#### Step 4: Compile

The edits that I discuss [later in this article](#gpu-build-and-runtime-issues) should be applied before running the next command; [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README#L35) (line 35) recommends running with the `--serial` flag (likely to avoid race-conditions between Pencil and Astaroth):

```bash
pc_build --config-files=<compiler-config> --serial
```

TP: I never get problems with parallel anymore. Removed the recommendation now.

When building on GPU, a key new step is the conversion of the Pencil Fortran code into the Astaroth DSL via [`<pencil-dir>/src/astaroth/transpile.py`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/transpile.py). This code is then further compiled into GPU kernels that interface with Astaroth. The build steps are:

1. `compile(Pencil Fortran code) -> Pencil objects`
2. `link(Pencil objects) -> start.x and run.x`
3. `transpile(Pencil Fortran code) -> Pencil DSL`
4. `DSL compile(Pencil DSL) -> compiled GPU kernels`

#### Step 5: Run

Next, a few environment variables need to be set before the simulation can be kicked off.

Since `ncpus` sets the number of MPI ranks to the number of GPUs, the number of CPUs per rank needs to be set via:

```bash
export OMP_NUM_THREADS=<value>
```

`OMP_NUM_THREADS` must be at least 2. Under SLURM, `pc_start` and `pc_run` set this automatically from a sensible `--cpus-per-task`; without a scheduler it has to be set by hand. This is set along with the other `OMP_*` settings that [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex#L505-L507) (lines 505-507) recommends:

```bash
export OMP_MAX_ACTIVE_LEVELS=2
export OMP_PROC_BIND=close,spread
export OMP_WAIT_POLICY=PASSIVE
```

The CPU threads enable work on the Pencil side: initialisation, diagnostics, and I/O, whereas the PDE integration is all GPU-side. Astaroth also compiles into a shared library that is not on the default search path, so the executable needs `LD_LIBRARY_PATH` to know where to find it:

```bash
export LD_LIBRARY_PATH=<run-dir>/src/astaroth:$LD_LIBRARY_PATH
```
TP: this should not be needed if you run from the sample directory.
sourcing Pencil already adds the following to LD\_LIBRARY\_PATH:
./src:./src/astaroth:./src/astaroth/submodule/build/src/core:./src/astaroth/submodule/build/src/core/kernels:./src/astaroth/submodule/build/src/utils
and thus if you run from the run-dir it will find the dynamic library under src. Can you report if this does not work.

With this, the simulation is kicked off the same way as for CPU runs:

```bash
pc_run
```

The first GPU run in a work directory spends several minutes before the simulation proper starts, because Astaroth compiles its kernels at run time and then autotunes them, logging to `ac_compilation.log` and `ac_autotuning.log` in the run directory. Later restarts are much faster, as long as the `*.local` files and input parameters are unchanged.

## GPU build and runtime issues

Astaroth outputs its build logs to `<run-dir>/src/astaroth/ac_build.log`, rather than the Pencil output stream. A build failure in Astaroth will therefore only show up in the Pencil log as a generic, uninformative `make` error, with the useful error message output to `ac_build.log`. Five of the six issues below are build failures; the last is a runtime crash.

### Issue 1: Pencil declares the wrong variable name

**Status:** Resolved; fixed upstream in commit `6095341` (2026-06-18).

My first GPU build that had used Pencil checked out at commit `a487de49` (2026-05-18, notably before 2026-06-18), had failed inside the Astaroth DSL compiler with the following error message:

```text
FATAL AC ERROR: Undeclared variable or function used on the right hand side of an assignment
Assignment: ac_transformed_pencil_bb.x=ac_transformed_pencil_bb.x+b_ext_84_85_103.y*value(F_GLOBAL_BX_EXT)+b_ext_84_85_103.x
Var: F_GLOBAL_BX_EXT
```

It turns out that this was because `F_GLOBAL_BX_EXT` was a variable name that Pencil never declared (in this version), yet Astaroth expected it. Tracing the git history revealed that commit `81f9e6a4` (2025-09-08) edited [`<pencil-dir>/src/astaroth/DSL/fieldecs.h`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/DSL/fieldecs.h#L192) (line 192) and declared the quantity under a different name, `F_GLOBAL_EXT_BX`. This caused the issue at the second of the two build stages, after the Pencil Fortran code has already been converted to DSL:

```text
                          transpiler        DSL compiler
build:  Pencil Fortran code ------> Pencil DSL ------> compiled GPU kernels
                                                  ^
                                              fieldecs.h
```

Commit `6095341` (2026-06-18) later patched this; however, rather than correcting the declaration to the same name that the transpiler already produces, an alias was introduced: `#define F_GLOBAL_BX_EXT F_GLOBAL_EXT_BX` (in the same file). While this corrects the issue, in my opinion, this is the wrong solution and needs to be fixed properly. I say this because the transpiler already produces and references `F_GLOBAL_BX_EXT` consistently, so this indirection only introduces (a lot of) confusion. It turns out, though, that this is not an isolated issue: `fieldecs.h` holds 43 aliases of this exact same flavour, each to connect a variable name that the transpiler produces with a slightly different name in Pencil.

For the time being the fix is to use a version of Pencil from after 2026-06-18 (`6095341`).

- [X] Recommendation: fix the declarations in `fieldecs.h` to match the name the transpiler already produces, rather than aliasing around it.

TP: Done, got rid of all the macro defines

### Issue 2: `--remote` fetches the latest commit, not the pinned commit

**Status:** Unresolved; depends on what has changed upstream on Astaroth.

As it stands, the documentation recommends adding Astaroth as a submodule in quite a fragile way. Specifically, both [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex#L476) (line 476) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README#L18) (line 18) recommend:

```bash
git submodule update --init --remote
```

but this checks out the latest commit on the branch Astaroth tracks, which is a moving target, rather than the specific commit that Pencil actually pins and was built against. This is an issue, because Astaroth is a separate codebase, and its changes do not take Pencil into consideration. On the day I tried this, Astaroth had dropped the library `-lkernels` that the Pencil `Makefile.src` still expected at the linking step, and thus my build failed unexpectedly.

The fix is to check out the exact commit Pencil records instead of the tip of the tracked branch:

```bash
git submodule update --init --recursive
```

- [x] Recommendation: update the documentation under [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex#L476) (line 476) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README#L18) (line 18) to use `git submodule update --init --recursive`.

TP: we did something better: Astaroth now tracks a specific branch for Pencil-A which is only updated when we are totally sure that it will not break Pencil-A (and if it breaks we fix it immediately). The point is that we only do controlled updates of the remote.

### Issue 3: CMake picks a C compiler that cannot compile

**Status:** Unresolved; reproduces on clusters where `cc` is tied to a fixed system compiler independent of loaded modules (confirmed on a PBS cluster), not on a machine where `cc` is a symlink to gcc.

After fixing the previous issues, the Astaroth build failed at its very first step (CMake trying to compile a test program with the C compiler) with the following error message:

```text
cc: error trying to exec 'cc1': execvp: No such file or directory
```

The cause is a three-link chain. The Pencil MPI configuration, in [`config/mpi/default.conf`](https://github.com/pencil-code/pencil-code/blob/master/config/mpi/default.conf#L12), sets the C compiler to the MPI wrapper:

```makefile
line 12: CC = mpicc
```

However, [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile#L131-L135) then deliberately clears it, with a comment explaining why:

```makefile
line 131: # TP: mpicc does not work nicely with CMake.
line 132: #     Better to let CMake choose the compiler itself
line 133: ifeq ($(CC),mpicc)
line 134:   override CC =
line 135: endif
```

and since the `CC` environment variable is now both exported and cleared (not unset), and the calls to `cmake` in that Makefile never specify `-DCMAKE_C_COMPILER` either, CMake falls back to searching for `cc`.

On a personal machine `cc` is a symlink to gcc, so this goes unnoticed. However, on a cluster `cc` is often tied to a fixed system compiler, regardless of which module a user has selected, and when that compiler cannot find its backend, the build stops before anything interesting happens.

What solved this issue was to stop letting CMake guess, and instead to directly specify compilers in both calls to `cmake` in [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile#L144):

```makefile
lines 144, 181: cmake -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ ...
```

- [ ] Recommendation: name the compilers explicitly in the calls to `cmake` in [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile#L144) (lines 144 and 181), rather than clearing the `CC` environment variable and leaving CMake to guess.
TP: My opinion is that you should specify the correct CC compiler in your config files. 
Check which host does pencil look for with pencil\_build -i and add a corresponding config file under pencil-code/config/hosts.
I would be happy to assist with this.

### Issue 4: static CUDA architecture list is stale

**Status:** Unresolved; prevents `CMAKE_BUILD_TYPE=Release` (the default configuration) builds from compiling on CUDA 13+.

[`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt#L65) hardcodes a fixed list of GPU architectures to compile for, one entry per compute capability:

```cmake
line 65: set(CMAKE_CUDA_ARCHITECTURES "60;61;70;80")
```

This list is stale in two compounding ways: (i) it does not include newer architectures, like the compute capability of the two cards I tested on (`8.6` and `8.9`), and (ii) with CUDA 13+, three of the entries (`6.0`, `6.1`, `7.0`) are no longer valid targets. A consequence of the second part of the problem is that `CMAKE_CUDA_ARCHITECTURES` compiles every listed target together in one `nvcc` call, where even a single unsupported entry stops the whole build (here there are three).

- [X] Recommendation: let the Pencil-side [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt#L65) (line 65) follow the lead of [`<astaroth-dir>/CMakeLists.txt`](https://bitbucket.org/jpekkila/astaroth/src/8bc131850727a27ef0b4512edeb7fa46082238b2/CMakeLists.txt#lines-146:148) (lines 146-148) which avoids this problem entirely by choosing `native` or `all-major` rather than naming a fixed list of supported compute capabilities.
TP: Done, we were worried about old machines, but we don't have to support them anymore.

### Issue 5: Missing MPI C++ bindings

**Status:** Unresolved; affects every system tested.

Astaroth exposes an interface library that inherits deprecated C++ bindings in `mpi.h` that OpenMPI still ships, behind a guard that is on by default:

```c
line 172: #define OMPI_BUILD_CXX_BINDINGS 1
...
line 2885: #if !defined(OMPI_SKIP_MPICXX) && OMPI_BUILD_CXX_BINDINGS && !OMPI_BUILDING
line 2887: #include "openmpi/ompi/mpi/cxx/mpicxx.h"
```

The issue is that the following lines in [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt#L25-L28) are commented out:

```cmake
line 25: #set(COMMON_FLAGS "-DOMPI_SKIP_MPICXX -Wall -Wextra -Wdouble-promotion -Wfloat-conversion -Wshadow -Wno-unused-result")
line 26: #set(COMMON_FLAGS "-DOMPI_SKIP_MPICXX -Wall -Wno-unused-variable -Wno-unused-parameter -Wno-unused-function -Wno-#pragma-messages -Wno-extra-tokens -Wdouble-promotion -Wfloat-conversion -Wshadow -Wno-unused-result")
line 27: #set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${COMMON_FLAGS}")
line 28: #set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${COMMON_FLAGS}")
```

despite `-DOMPI_SKIP_MPICXX` forcing OpenMPI to use the C interface (not deprecated). The consequence was that once the Astaroth library built, the Fortran link failed with:

```text
libastaroth_dbl.so: undefined reference to `ompi_mpi_cxx_op_intercept'
libastaroth_dbl.so: undefined reference to `MPI::Datatype::Free()'
libastaroth_dbl.so: undefined reference to `MPI::Comm::Comm()'
```

Two solutions exist: (i) restoring the commented-out CMakeLists.txt lines, so the build uses the C interface, or (ii) linking with `-lmpi_cxx`, so the C++ symbols resolve instead. I opted for the first solution.

- [X] Recommendation: uncomment lines 25-28 in [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt#L25-L28).
TP: should be fixed by defining #define OMPI\_SKIP\_MPICXX in gpu\_astaroth.cc


### Issue 6: `lcuda_aware_mpi` exists but does nothing

**Status:** Unresolved; crashes wherever CUDA-aware MPI is unavailable at the MPI library level.

On a machine where the underlying MPI library is not CUDA-aware, I was able to build and run a simulation, but once the run made it past GPU initialisation, it segfaulted during the first inter-GPU halo exchange over MPI:

```text
DONE initializeGPU
Program received signal SIGSEGV: Segmentation fault - invalid memory reference.
#14 HaloExchangeTask::sendDevice ()      at src/core/task.cc:1954
#15 HaloExchangeTask::advance ()         at src/core/task.cc:2154
#17 acGridExecuteTaskGraphBase ()        at src/core/grid.cc:3055
```

When I set `lcuda_aware_mpi` to `F`, it did nothing: the value is accepted, and echoed back in the run's parameter dump, but the crash is identical. It turns out that this is the result of a two-step disconnect: (i) on Fortran side, `lcuda_aware_mpi` is declared and parsed from `run.in`, then packed into the parameter array handed to Astaroth, in [`<pencil-dir>/src/gpu_astaroth.f90`](https://github.com/pencil-code/pencil-code/blob/master/src/gpu_astaroth.f90#L516):

```fortran
line 516: call copy_addr(lcuda_aware_mpi,p_par(11))
```

However, (ii) on the Astaroth side, nothing ever unpacks it: `AC_use_cuda_aware_mpi` is entirely set by a compile-time macro instead, in [`<pencil-dir>/src/astaroth/gpu_astaroth.cc`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/gpu_astaroth.cc#L423):

```cpp
line 423: PCLoad(config, AC_use_cuda_aware_mpi, CUDA_AWARE_MPI);
```

That macro defaults to `ON` in [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile#L125) (line 125):

```makefile
line 125: CUDA_AWARE_MPI ?= ON
```

Therefore `lcuda_aware_mpi` is dead code that looks like a potential fix, but it proves to be a red herring.

- [X] Recommendation: remove the dead `lcuda_aware_mpi` flag from [`<pencil-dir>/src/gpu_astaroth.f90`](https://github.com/pencil-code/pencil-code/blob/master/src/gpu_astaroth.f90#L92) (line 92). Pencil itself deliberately moved away from it: commits [`58e30651`](https://github.com/pencil-code/pencil-code/commit/58e30651986a041f7d7cce9174793e4289154baf) and [`47380e2a`](https://github.com/pencil-code/pencil-code/commit/47380e2a3e523c26e3293bb36aae1c9e5df1ba2b), both from 2026-05-19, switched the code and docs to the compile-time `CUDA_AWARE_MPI` macro instead; the namelist flag was simply never deleted.
TP: done

While rebuilding or reinstalling MPI with CUDA support would fix the root issue, sometimes it is not an immediately available option, so here I will briefly document a workaround that avoids reinstalling MPI.

Since `CUDA_AWARE_MPI` is baked into the build, the workaround is to export `CUDA_AWARE_MPI=OFF` before building:

```bash
export CUDA_AWARE_MPI=OFF
```

TP: the ideal fix is that you put: CUDA\_AWARE\_MPI=OFF into your build config as documented in the quick start.

This only matters where the MPI library genuinely lacks CUDA-aware support; where it is available, leaving `CUDA_AWARE_MPI` at its default `ON` runs without issue.
