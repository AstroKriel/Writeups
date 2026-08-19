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
| Interactive workstation, no scheduler | 1x L4 | 8.9 | 13.0 | OpenMPI 4.1.2 | No |
| PBS cluster | 1x and 4x A100s | 8.0 | 12.6 | OpenMPI 4.1.7 | Yes |
| SLURM cluster | 1x A100 | 8.0 | 12.6 | OpenMPI 4.1.6 | Yes (had to be turned OFF) |
| SLURM cluster | 1x A40 (pending) | 8.6 | 12.6 | OpenMPI 4.1.6 | Yes |

> **Note:** I have only tested on NVIDIA GPUs, so I cannot confirm if there are any issues specific to AMD GPUs.

## What building looks like

In Pencil, compiling and configuring a simulation are done in the same step. All the relevant context (e.g., grid resolution and decomposition, and which physics modules are enabled) is configured inside a few files stored in the run directory. Pencil then compiles the code into executables that are tied to that specific setup. This setup workflow is relatively similar between the CPU and GPU, with the GPU requiring some extra steps. I document the CPU first, then highlight what extra steps the GPU needs.

> **Note:** the steps below outline exactly what Pencil's own documentation ([`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README)) already say. I repeat them here for completeness.

### On CPU

Cloning Pencil is a one-time step, done once per checkout rather than once per simulation:

```bash
git clone https://github.com/pencil-code/pencil-code.git
cd pencil-code
```

A simulation is built and run with the following steps:

#### Step 1: Configure the shell environment

Source the setup script from inside the Pencil directory; this puts Pencil's commands on `PATH` and defines `PENCIL_HOME`:

```bash
source sourceme.sh
```

#### Step 2: Prepare a run directory

Copy one of Pencil's sample simulations to `<run-dir>`; this creates a simulation folder and brings over four important files with it:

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

As with Pencil, this only needs to be run once.

> **Note:** not every physics module supports the GPU backend. Therefore, before building for GPU, check that all of the relevant modules are supported: the exclusion list lives in [`<pencil-dir>/src/gpu_astaroth.f90`](https://github.com/pencil-code/pencil-code/blob/master/src/gpu_astaroth.f90). Enabling a CPU-only module still compiles, but `start.x`/`run.x` fails immediately with a `fatal_error` when it runs. The list of modules that are routinely tested on GPU are those tagged with `@gpu_tests` in [`<pencil-dir>/bin/pc_auto-test`](https://github.com/pencil-code/pencil-code/blob/master/bin/pc_auto-test). Moreover, some of Pencil's diagnostics are implemented in a way that Astaroth's transpiler cannot carry over, so enabling them will yield diagnostics that silently report zero.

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

The edits that I discuss [later in this article](#what-went-wrong-and-what-it-meant) should be applied before running the next command; `<pencil-dir>/samples/gputest/README` recommends running with the `--serial` flag (likely to avoid race-conditions between Pencil and Astaroth):

```bash
pc_build --config-files=<compiler-config> --serial
```

A key new step in this build is the conversion of Pencil's own Fortran code into Astaroth's DSL via [`<pencil-dir>/src/astaroth/transpile.py`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/transpile.py).

#### Step 5: Run

Next, a few environment variables need to be set before the simulation can be kicked off.

Since `ncpus` sets the number of MPI ranks to the number of GPUs, the number of CPUs per rank needs to be set via `OMP_NUM_THREADS` and the other `OMP_*` settings that `<pencil-dir>/doc/quick-guide/quick_start.tex` recommends alongside it. These threads enable work on Pencil's own side: initialisation, diagnostics, and I/O, whereas the PDE integration is all GPU-side. Astaroth also compiles into a shared library that is not on the default search path, so the executable needs `LD_LIBRARY_PATH` to know where to find it:

```bash
export OMP_NUM_THREADS=8
export OMP_MAX_ACTIVE_LEVELS=2
export OMP_PROC_BIND=close,spread
export OMP_WAIT_POLICY=PASSIVE
export LD_LIBRARY_PATH=<run-dir>/src/astaroth:$LD_LIBRARY_PATH
```

With this, the simulation is run as before:

```bash
pc_run
```

## How Pencil and Astaroth fit together

GPU acceleration in the Pencil Code is not a compile time flag. It is a second code. Everything that advances the PDE variables is handed to [Astaroth](https://bitbucket.org/jpekkila/astaroth), a framework for distributed stencil computations on GPUs, which lives in its own repository and enters Pencil as the git submodule at `<astaroth-dir> = <pencil-dir>/src/astaroth/submodule`. Pencil keeps initialisation, input parsing, diagnostics, and I/O on the CPU, and copies the `f` array back from the GPU only when something needs it.

The two codes do not simply link against each other. Pencil's Fortran is transpiled into Astaroth's domain-specific language, that DSL is compiled into GPU kernels, and the kernels are compiled again at run time. Three consequences follow, and they explain most of what goes wrong:

- **The build has two halves.** The Fortran half builds as it always did. The Astaroth half is a CMake and CUDA build, and it logs to `src/astaroth/ac_build.log`, not to the output of `pc_build`. A failure there prints a generic `make` error on the terminal and the real cause in a file nothing points you to. Every one of the five failures below landed in that log, and none of them said anything useful on the terminal, so it is the first place to look.
- **`ncpus` changes meaning.** In `src/cparam.local` it becomes the number of MPI ranks, which is the number of GPUs. CPU parallelism then comes from OpenMP threads inside each rank, so `OMP_NUM_THREADS` has to be set explicitly.
- **Not every module is accelerated.** The exclusion list lives in `<pencil-dir>/src/gpu_astaroth.f90`, in `initialize_GPU`. The practical inclusion list is the `@gpu_tests` array in `<pencil-dir>/bin/pc_auto-test`, which names the samples upstream actually exercises on GPU. Diagnostics implemented in a non-standard way are not computed on the GPU at all and appear in the output as zeros.

That last point is worth dwelling on. A GPU build can compile, run, and produce a plausible-looking time series while silently reporting zeros for a diagnostic that matters. Checking the result against a CPU run is not optional.

## What went wrong, and what it meant

The five failures below are in the order the build hits them, from checking out the source to the first timestep on the GPU:

| Problem | When it applies |
|---|---|
| The Astaroth branch the documentation names | Always, if the documented submodule instructions are followed |
| CMake picks a C compiler that cannot compile | Sites where bare `cc` is a wrapper needing a compiler module |
| CUDA architectures the toolkit no longer accepts | CUDA 13 and newer |
| Missing MPI C++ bindings | Always, with OpenMPI |
| A segmentation fault after GPU initialisation | MPI that is not CUDA-aware |

### The branch the documentation names is not the one Pencil pins

My first builds died inside Astaroth's DSL compiler:

```text
FATAL AC ERROR: Undeclared variable or function used on the right hand side of an assignment
Assignment: ac_transformed_pencil_bb.x=ac_transformed_pencil_bb.x+b_ext_84_85_103.y*value(F_GLOBAL_BX_EXT)+b_ext_84_85_103.x
Var: F_GLOBAL_BX_EXT
```

I read this as a fault in my own configuration and started disabling physics modules, which was the wrong thread to pull. Switching samples only changed the name: `F_COOL_PROF` with `entropy`, `F_GLOBAL_BX_EXT` with `magnetic`. That the field changed with the module, while the error stayed identical in form, was what eventually pointed away from the physics and at the transpiler.

Each of those names belongs to an f-array slot that Pencil registers only when a runtime flag is set, and whose use in the Fortran is guarded to match:

```fortran
if (lbx_ext_global) call farray_register_global("global_bx_ext",iglobal_bx_ext)   ! magnetic.f90:1644
...
if (iglobal_bx_ext/=0) p%bb(:,1)=p%bb(:,1)+B_ext(2)*f(l1:l2,m,n,iglobal_bx_ext)   ! magnetic.f90:4385
```

The generated DSL had dropped the guard and dereferenced the field unconditionally, so the DSL compiler was right to complain: on a default setup that field genuinely does not exist.

The reason was simply that I had the wrong Astaroth. Both [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) say to check out the `develop` branch, and Pencil's `master` does not pin `develop`. Rather than trust any branch name, including the one I would write here, it is better to ask the repository what it pins:

```bash
git config --file .gitmodules --get submodule.src/astaroth/submodule.branch
git ls-tree HEAD src/astaroth/submodule
```

The first prints the branch Pencil expects, which in August 2026 was `pencil-a`. The second prints the exact commit Pencil records, which is the one its Fortran was built against. Taking that recorded commit, and recursing because Astaroth has a nested submodule of its own that a shallow update leaves empty, was enough to make the DSL errors disappear:

```bash
git submodule update --init --recursive
```

The documentation prescribes `--remote` here, and following it is what broke my first build on the correct branch. `--remote` takes the tip of the tracked branch, which can be days ahead of what Pencil links against. On the day I tried it the Astaroth tip carried a commit whose message was literally "kernels lib not used anymore", while Pencil's `Makefile.src` still had `-lkernels` on its link line.

> **Note:** both of these are wrong in the documentation itself, not just missing from it. `<pencil-dir>/doc/quick-guide/quick_start.tex` and `<pencil-dir>/samples/gputest/README` both say `git checkout develop`, and both use `git submodule update --init --remote`. Revisit this note once upstream corrects either.

### CMake picks a C compiler that cannot compile

On the cluster, the Astaroth build failed at the very first step, CMake's check that the C compiler works:

```text
cc: error trying to exec 'cc1': execvp: No such file or directory
```

This one took me four build jobs to pin down, and the cause is a three-link chain. Pencil's MPI configuration, in [`config/mpi/default.conf`](https://github.com/pencil-code/pencil-code/blob/master/config/mpi/default.conf), sets the C compiler to the MPI wrapper:

```makefile
CC = mpicc                      # config/mpi/default.conf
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

On a personal machine `cc` is a symlink to gcc and nobody notices. On a cluster it is often a wrapper that dispatches to whichever compiler module is loaded, and when it cannot find its backend, the build stops before anything interesting happens. Two things made this hard to chase. The same configure step succeeded on the login node, because there `CC` was genuinely unset rather than empty, so CMake searched and found the module's gcc. And putting a shim earlier on `PATH` did not help while the shim was a symlink, because these compiler wrappers dispatch on the name they are invoked as, so a symlink called `cc` routes straight back to the broken wrapper.

What worked was to stop letting CMake guess, by naming the compilers in both `cmake` invocations in [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile):

```makefile
cmake -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ ...
```

### CUDA architectures the toolkit no longer accepts

[`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt) hardcodes the target GPU architectures:

```cmake
set(CMAKE_CUDA_ARCHITECTURES "60;61;70;80")
```

On the workstation, running CUDA 13, this cannot compile at all, and not because of the card: CUDA 13 dropped compute capabilities 6.0, 6.1 and 7.0, so three of the four entries name targets the toolkit refuses. I replaced the list with the compute capability of the card I was on, which `nvidia-smi --query-gpu=compute_cap --format=csv` reports.

On the cluster, running CUDA 12, the same line compiled untouched, and an A100 at 8.0 is in the list already. So this is a toolkit-version problem rather than a Pencil-wide one, and it will become universal as sites move to CUDA 13.

[`<astaroth-dir>/CMakeLists.txt`](https://bitbucket.org/jpekkila/astaroth/src/8bc131850727a27ef0b4512edeb7fa46082238b2/CMakeLists.txt) is more modern here, choosing `native` or `all-major` rather than a fixed list, and it logged `all-major` on the cluster. It is the Pencil-side wrapper that is stale, and both are built.

### Missing MPI C++ bindings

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

so Astaroth's interface library picks up `MPI::` symbols, and Pencil's link line never adds `-lmpi_cxx` to resolve them. The fix is already in [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt), sitting inside a commented-out line whose own comment explains it, that `-DOMPI_SKIP_MPICXX` forces OpenMPI to use the C interface. Restoring that definition was enough.

I tested this rather than assuming it, by building the same sample twice on the cluster, once with the definition and once without. Without it the link failed exactly as above; with it the build completed. The same failure appeared on both machines, across OpenMPI 4.1.2 and 4.1.7, so this is one to expect rather than a local quirk.

### A segmentation fault after GPU initialisation

On the workstation the build finally succeeded, and the run died on the first timestep, immediately after Astaroth reported itself ready:

```text
DONE initializeGPU
Program received signal SIGSEGV: Segmentation fault - invalid memory reference.
#14 HaloExchangeTask::sendDevice ()      at src/core/task.cc:1954
#15 HaloExchangeTask::advance ()         at src/core/task.cc:2154
#17 acGridExecuteTaskGraphBase ()        at src/core/grid.cc:3055
```

with a `memmove` inside the MPI library below those frames. That is MPI being handed a device pointer it cannot read, which means it is not CUDA-aware:

```bash
ompi_info --parsable --all | grep mpi_built_with_cuda_support
```

[`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) prescribes exactly this case, and tells you to set `lcuda_aware_mpi=F` in `&gpu_run_pars`.

> **Note:** the documentation's own troubleshooting section prescribes this fix for this exact crash. It doesn't work. Revisit this note once `lcuda_aware_mpi` actually controls the behaviour it names, or is removed.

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

## The workflow I ended up with

Collecting the above, this is the sequence that works. The software stack first:

| Requirement | Why, and what breaks without it |
|---|---|
| CUDA toolkit (NVIDIA) or HIP (AMD) | The GPU backend. Under CUDA 13, expect to edit the hardcoded architecture list. |
| CMake, 3.24 or newer | [`<astaroth-dir>/CMakeLists.txt`](https://bitbucket.org/jpekkila/astaroth/src/8bc131850727a27ef0b4512edeb7fa46082238b2/CMakeLists.txt) requires it. |
| `bison` 3.0 or newer, and `flex` | Used to build Astaroth's DSL compiler. `find_package(BISON 3.0 REQUIRED)` is the real constraint, so even an old system bison is usually fine. |
| `python3` | Pencil transpiles its Fortran into Astaroth's DSL through a Python tool. |
| An MPI library | Required even for a single GPU. Whether it is CUDA-aware decides one build setting. |
| A Fortran compiler | For the Pencil half. gfortran via `mpif90` on both machines here. |
| A working `cc` | Less obvious than it sounds, as above. |
| HDF5 | Only if `IO = io_hdf5` is wanted. |

Then the source, taking the recorded submodule commits rather than branch tips:

```bash
git submodule update --init --recursive
```

In `src/Makefile.local`:

```makefile
GPU = gpu_astaroth
MULTITHREADING = openmp
```

In `src/cparam.local`, `ncpus` becomes the number of GPUs, with `nprocx * nprocy * nprocz` matching it. Switching on GPU acceleration in an existing run directory needs `pc_setupsrc` to be run again before building. Then, with the CUDA toolkit and a recent CMake ahead on `PATH`:

```bash
pc_build --config-files=<compiler-config> --serial
```

The `--serial` flag is what [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) recommends for safety. To run:

```bash
export OMP_NUM_THREADS=8
export OMP_MAX_ACTIVE_LEVELS=2
export OMP_PROC_BIND=close,spread
export OMP_WAIT_POLICY=PASSIVE
export LD_LIBRARY_PATH=<run-dir>/src/astaroth:$LD_LIBRARY_PATH
pc_run
```

`OMP_NUM_THREADS` must be at least 2. Under SLURM, `pc_start` and `pc_run` set the threading environment given a sensible `--cpus-per-task`; without a scheduler it has to be set by hand.

The first GPU run in a work directory spends several minutes before the simulation proper starts, because Astaroth compiles its kernels at run time and then autotunes them, logging to `ac_compilation.log` and `ac_autotuning.log` in the run directory. Later restarts are much faster, as long as the `*.local` files and input parameters are unchanged.

### On a cluster with modules and a scheduler

Compiling CUDA does not require a GPU, so the build belongs in a CPU job, which is usually far quicker to schedule than a GPU one. It is worth giving that job a generous temporary-file allowance, since CUDA compilation is heavy on scratch files.

Runtime kernel compilation is what makes the environment matter more than it would for an ordinary code. The GPU job re-runs CMake and the compiler *on the GPU node*, so it needs the same toolchain the build had, not merely the same libraries. Loading an identical module set in both jobs handles this, and Pencil writes `src/.moduleinfo` for exactly this purpose. Anything added to `PATH` for the build has to be there for the run too, and has to live somewhere that still exists by then: a per-job temporary directory will have been cleaned up before the GPU job starts.

Two smaller traps cost me time. Schedulers often buffer job stdout until the job ends, so while a run is in progress the only live progress is inside the run directory, in `ac_compilation.log` and `data/time_series.dat`. And on multi-login-node systems `/tmp` is node-local, so staging a file through it in one session and using it in the next can silently fail.

## Checking the build is trustworthy

Building the same problem twice, once with `GPU = gpu_astaroth` and once without, at the *same* MPI decomposition, and comparing the time series, is the basic check. Matching initial conditions confirm that what is being compared is the integration rather than the setup.

I first compared against the `reference.out` shipped with the sample, before noticing it had been generated at a different decomposition: it differed from my single-rank run at `it = 0`, before a single timestep had been taken. A shipped reference is only a reference for the decomposition that produced it.

What to expect is agreement, not bit-for-bit reproduction. My CPU and GPU runs tracked each other to about 0.05 per cent, with the largest excursion in a quantity that had just grown from zero, where a small absolute difference is a large relative one. Upstream's own [auto-test](https://github.com/pencil-code/pencil-code/blob/master/bin/pc_auto-test) excludes some samples for this reason, noting that CPU and GPU sums cannot be made to agree to the tolerance the test demands.

Running the same sample on a second machine turned out to be a cheap and surprisingly strong check. The L4 and A100 runs, on different CUDA versions and different MPI stacks, agreed to every digit printed in the time series. Agreement that tight across two independent toolchains is hard to get by accident, and it did more to justify trusting the build than either single-machine comparison.

As a physics-level check I ran a forced small-scale dynamo at `128^3` on one GPU: isothermal, non-helical band forcing, magnetic Prandtl number 1, magnetic Reynolds number about 685, seeded with a weak random field. The flow spins up to Mach 0.5, the seed field decays while it does, and once the turbulence is established the field grows exponentially, by seven decades, at a rate constant to within a few per cent across the run. That is the behaviour a small-scale dynamo should show, and a much stronger statement about the build than any single number from a unit test.

## Performance notes

Two measurements from the L4, both in double precision:

| Problem | Cost per timestep per meshpoint |
|---|---|
| `32^3` decaying MHD | 1.95 microseconds |
| `128^3` forced dynamo | 0.077 microseconds |

A 25-fold difference in per-point cost between two problems on the same card, purely from grid size. At `32^3` the GPU was slower than a single CPU core, and on that evidence alone I nearly concluded the GPU path was not worth pursuing. The documentation recommends subdomains of order `256^3` per GPU, and the gap between those two rows is why.

Diagnostics are the second trap. They are computed on the CPU, so a dense cadence throttles the GPU: my dynamo run held only about 22 per cent GPU utilisation with `it1=5`. Raising `it1` is the first thing to try for production throughput.

The third trap catches short runs specifically. Pencil's reported wall clock includes the runtime kernel compilation and autotuning, which for a small problem dwarfs the integration: the `32^3` sample on the A100 reported 708 microseconds per timestep per meshpoint, essentially all of it compilation. That figure says nothing about the card. A useful measurement needs a problem big enough, and a run long enough, that stepping dominates.

## What I would change upstream

None of the five problems above required understanding the numerics. They were all in the plumbing, and most could be fixed at the source:

- **Name the branch the code actually pins.** [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex) and [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README) both say `develop`, and `master` pins something else. Since the pin has moved before, the documentation would age better by telling readers to query [`.gitmodules`](https://github.com/pencil-code/pencil-code/blob/master/.gitmodules) than by naming any branch.
- **Drop `--remote` from the documented submodule command.** It selects the branch tip over the commit Pencil records, which is how a reader ends up linking against an Astaroth that has removed a library Pencil still asks for.
- **Uncomment `-DOMPI_SKIP_MPICXX`.** The line and its explanatory comment are already in [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt). Every OpenMPI build I tried needed it.
- **Pass compilers to CMake explicitly.** Clearing `CC` to empty and letting CMake guess works on a workstation and fails on a cluster. Since [`<pencil-dir>/src/astaroth/Makefile`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/Makefile) already decides that `mpicc` is the wrong answer, it may as well say what the right one is.
- **Let the Pencil-side [`<pencil-dir>/src/astaroth/CMakeLists.txt`](https://github.com/pencil-code/pencil-code/blob/master/src/astaroth/CMakeLists.txt) follow the submodule's lead** on CUDA architectures. [`<astaroth-dir>/CMakeLists.txt`](https://bitbucket.org/jpekkila/astaroth/src/8bc131850727a27ef0b4512edeb7fa46082238b2/CMakeLists.txt) already chooses `native` or `all-major`; the hardcoded `60;61;70;80` in the wrapper is what breaks under CUDA 13.
- **Make `lcuda_aware_mpi` do something, or remove it.** A namelist flag that is parsed, echoed into `param2.nml`, and has no effect on the behaviour it names is worse than no flag at all, because it looks like the fix has been applied.

## Further reading

- The GPU section of [`<pencil-dir>/doc/quick-guide/quick_start.tex`](https://github.com/pencil-code/pencil-code/blob/master/doc/quick-guide/quick_start.tex), which is more current than anything on the website, and the accumulated notes in [`<pencil-dir>/samples/gputest/README`](https://github.com/pencil-code/pencil-code/blob/master/samples/gputest/README).
- [Running Pencil-Code on Dardel GPUs](https://pencil-code.nordita.org/doc/GPUs/PC_on_Dardel_2026-04-20.pdf), notes by Vinay Kumar: the only end-to-end recipe written by a user rather than a developer, though it targets AMD hardware on a Cray system.
- [Introduction to PC-A](https://pencil-code.nordita.org/doc/GPUs/Presentation3.pdf), a developer presentation on how the Pencil and Astaroth coupling works.
- Pekkila, J., Rheinhardt, M., and Korpi-Lagg, M. J. (2026). GPU-Accelerated Test-Field Method for Astrophysical Magnetohydrodynamics and Turbulence. The primary reference for Astaroth and its domain-specific language.
