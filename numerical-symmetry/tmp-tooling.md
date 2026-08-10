# Scratch: episode log

Working file, not part of the writeup. One entry per episode, in order: what was changed in Quokka, what it was run on, what it showed, and what happened next. Delete once filtered into `README.md`.

**Then** is always one of two endings: a fix landed, or attention moved. **Code** notes whether the change is recoverable from the local Quokka clone or survives only in the thread log.

## Which specimen found which defect

| Specimen | What it can reach | Defect it localised |
|---|---|---|
| Stripped Orszag-Tang (64 cells, one box, one rank, piecewise-constant, forward Euler) | everything, but only through a chain of instruments, and the criterion was "far above rounding" rather than exactly zero | the EMF wave-speed gather |
| Smooth Balsara vortex | the arithmetic that runs everywhere, with the limiter inactive, so an order ladder separates cleanly | the WENO-Z moment sums, reached only at order 5 |
| Tanh current sheet | sharp gradients, a transverse field component on every face, and a nonzero contact speed, so the limiter and the magnetic star-state branches all execute | the four-corner sum in the b25 averaging; the HLLD double-star dot product |
| Implosion at zero field | HLLC, and HLLD with its magnetic terms dormant | nothing, by construction: it cleared a solver in a branch it never executed |
| Full-resolution Orszag-Tang | validation only | nothing; it cannot bisect, since the residual at the end of the run records the trajectory rather than the seed |

The counterfactual worth stating in the writeup: the current sheet would very likely have exposed the gather bug too, and in one timestep instead of a week. The bug's signal scales with the gradient of the fast magnetosonic speed between adjacent faces, and the tanh sheets maximise that; the shear already makes the EMF nonzero from the first timestep. Untested, since the bench file is not fully recoverable, so this is reasoning from the mechanism rather than a run.

---

## 2026-06-19: reduced core and an offline residual

- **Changed:** nothing in the solver. A stripped configuration (64x64x8, one box, one MPI rank, piecewise-constant reconstruction, forward Euler, ideal MHD, a plotfile written every timestep) plus a scratch Python script reading those plotfiles.
- **Ran:** Orszag-Tang, measuring the per-field residual at the initial condition, after a single timestep, and after ten.
- **Showed:** the initial condition is exactly symmetric, and the first-order flux correction never fires. After one timestep the cell-centred hydrodynamic fields are still exactly symmetric while the magnetic components read 5.7e-05 and 1.4e-04, which is ten orders above rounding and therefore structural rather than amplified noise.
- **Then:** attention moved to the magnetic update.
- **Caveat:** the magnetic field in a plotfile is the cell-centred average of the two bounding faces, so this was not a valid probe of the staggered state the solver actually updates. Averaging a mirror-related pair of faces can cancel a real asymmetry. The reading happened to be right and was only confirmed properly three weeks later by a native diagnostic.
- **Code:** notes only.

---

## 2026-06-19: scheme swaps from the configuration file

- **Changed:** nothing. Compute scheme and averaging scheme switched from the TOML, no rebuild.
- **Ran:** the same reduced core, a single timestep each.
- **Showed:** two structurally unrelated compute schemes agreed to twelve significant figures. The averaging choice changed the magnitude but never removed it.
- **Then:** attention moved into the source, since the cause clearly lived in code shared by both and configuration had stopped discriminating.

---

## 2026-06-19: implosion problems, to clear the Riemann solvers

- **Changed:** two new problems written against the current problem API, since the original had been removed from the tree. `Implosion` is pure hydrodynamics through HLLC; `ImplosionMHD` enables MHD with the field identically zero so the update routes through HLLD instead.
- **Ran:** 128x128x8, twenty timesteps, measuring the diagonal transpose residual that this problem's symmetry implies.
- **Showed:** exactly zero at every timestep for both solvers.
- **Then:** attention moved. Both Riemann solvers cleared, and the method paper's symmetry machinery confirmed still intact on current `development`.
- **Caveat:** narrower than it looked. With the field identically zero the magnetic terms in HLLD are never exercised, and a real defect sat in exactly that path for another three weeks.
- **Code:** notes only, left untracked.

---

## 2026-06-19: instrumenting the EMF path

- **Changed:** temporary `DebugRot180Residual` helpers in `src/hydro/mhd_system.hpp`, behind the runtime flag `mhd.debug_rot180` so the build could be reused.
- **Ran:** a single timestep on the reduced core, with the domain forced into one box so both cells of a mirror pair are owned by the same rank.
- **Showed:** the reconstructed edge field and the quadrant EMFs are exactly symmetric, the averaged EMF is not, at 5.4e-03. Splitting the averaging further, the four edge wave speeds used as weights are about 5 percent asymmetric while the face speeds they are gathered from are exact.
- **Then:** fix landed. The gather was reading a face on the parallel side of the edge instead of the two faces straddling it transversely. Four lines in each of two routines, merged as PR #1964.
- **Code:** instrumentation notes only; the fix survives as `b90a869e`.

---

## 2026-06-25: a candidate symmetrisation, judged on twelve simulations

- **Changed:** one sum in the averaging regrouped, as a candidate general fix.
- **Ran:** twelve simulations at 1024x1024 on A100s: six compute and averaging pairings, with and without the change, each to the end of the run.
- **Showed:** the change improved two pairings, made three worse, and left one unchanged.
- **Then:** attention moved to explaining the scheme dependence, which turned out to be the wrong question. The change was dropped in a later rebase and nothing from it shipped.

---

## 2026-06-25: deriving the quadrant mapping by reading the code

- **Changed:** nothing. Code reading only.
- **Ran:** not a run. Derived the geometric convention each averaging routine assumes, traced which spatial offsets each compute scheme uses to fill those slots, then predicted which pairings should have improved.
- **Showed:** a mapping table asserting that one compute scheme swaps two of its four slots, and predictions matching four of the six observed outcomes.
- **Then:** attention moved to confirming it directly.
- **Caveat:** both results were wrong. The reading had misidentified which direction each index selects in, and the four-of-six agreement was coincidence on top of a chaotic metric.

---

## 2026-06-25: printing the quadrant values at a mirror pair

- **Changed:** print blocks immediately before each of the three `AverageEMF` call sites.
- **Ran:** 64x64x8 with `max_timesteps = 1`, `max_grid_size` and blocking factor set to 64 so a single box holds both edges and each print fires exactly once per substep. Values taken at the mirror-symmetric edge pair (20,20,0) and (44,44,0) on the first Runge-Kutta substep.
- **Showed:** all three compute schemes print bit-for-bit identical values, with the mirror relation holding exactly.
- **Then:** attention moved. The hypothesis was refuted outright and the prediction match shown to be coincidence.
- **Code:** prints are notes only; the configuration survives as `inputs/OrszagTang_phase4.toml`.

---

## 2026-07-05: a per-timestep diagnostic on the native field

- **Changed:** `computeAfterTimestep()` added to `testOrszagTang.cpp` and `testMHDBalsaraVortex.cpp`, measuring the residual on the raw face-centred magnetic field every timestep through an AMReX reduction so it runs on GPU as well as CPU. Its comments carry the parity map, which is the part worth keeping:

```cpp
// x-face Bx: rot180 maps (i,j,k) -> (nx-i, ny-1-j, k), Bx is odd
// y-face By: rot180 maps (i,j,k) -> (nx-1-i, ny-j, k), By is odd
```

- **Ran:** a resolution ladder from 16 to 1024 cells across, on local CPU, an L4 and an A100.
- **Showed:** the residual stays at rounding level through 512 cells and runs away at 1024. This is also the first sound measurement of the magnetic field, replacing the cell-centred average used in June.
- **Then:** attention moved to what changes between those resolutions.
- **Code:** recovered.

---

## 2026-07-05: sweeping the reconstruction order

- **Changed:** nothing. Reconstruction order set from the configuration file.
- **Ran:** the same diagnostic at 1024 cells across for orders 2, 3 and 5, and separately on the smooth vortex for orders 1 through 5.
- **Showed:** at high resolution, order 5 reaches ~1.0, order 3 ~0.83, order 2 ~5e-9. On the smooth vortex, orders 1 to 3 are exactly 0.0 and only order 5 breaks.
- **Then:** fix landed. The smooth-vortex ladder leaves `ComputeWENOMoments` as the sole differing code path, and four sums in it were regrouped so mirror stencils pair before the centre term. Isolated by elimination, without instrumenting anything.
- **Caveat:** this is the one fix whose evidence is function-level rather than term-level. The four sub-changes were applied together and verified only in aggregate.

---

## 2026-07-06: tracking where the worst cell is

- **Changed:** the per-timestep diagnostic extended to report the location of the worst pair, with the cell indices encoded into a single comparable scalar so the GPU reduction can carry them alongside the value. The encoding had to be written inline, since nvcc rejects a locally-defined lambda type captured inside an extended device lambda.
- **Ran:** 1024 cells across, order 3, to the end of the run.
- **Showed:** a sharp onset around timestep 2437, with the worst location settling into a persistent cluster near (550-660, 0-60) and growing seven orders of magnitude.
- **Then:** attention moved to that cluster.
- **Caveat:** the cluster is a genuine reconnection site. The diagnostic reports where a seed is amplified fastest, not where the arithmetic breaks, and everything built on that location went the wrong way.
- **Code:** recovered.

---

## 2026-07-06: measuring quadrant spread at the cluster

- **Changed:** instrumentation comparing the quadrant EMF values that different compute schemes produce within the same cell.
- **Ran:** at the located cluster.
- **Showed:** an apparent 150-fold disagreement, reproducible, but only near the periodic-boundary sheet crossing; mid-quadrant cells agreed at rounding level for every scheme.
- **Then:** attention moved. Within-cell disagreement between schemes is not the mirror-cell relation the residual depends on, so the effect was real and irrelevant.

---

## 2026-07-06: instrumenting the reconstruction's monotonicity branch

- **Changed:** instrumentation of the `qa <= 0.0` branch in `ReconstructStatesPPM` at the cluster cells and their mirrors.
- **Ran:** 1024 cells across, order 3, to the end of the run on an A100.
- **Showed:** a real mechanism. Rounding differences between mirror cells are present from the first reconstruction call, occasionally straddle the branch boundary, and a single flip converts a 1e-10 input difference into 1e-5 in one function call, because the branch selects between two already macroscopically different reconstructions. 10,494 such disagreements accumulated for one cell pair.
- **Then:** attention moved, to the wrong place. This was written up as an inherent ceiling not worth patching, since widening the tolerance only relocates the boundary. Reversed the following day: with bit-exact mirror inputs the branch condition evaluates identically on both sides and never flips, so it amplifies a seed rather than creating one.
- **Code:** notes only; removed on 2026-07-07.

---

## 2026-07-07: a purpose-built bench

- **Changed:** a new problem, `MHDCurrentSheet`. Two orthogonal tanh current sheets, each depending only on the coordinate it is not aligned with, so the field stays divergence-free while every face carries a nonzero transverse component and the magnetic branch of HLLD is actually exercised. A shear makes the EMF nonzero from the first timestep.

```cpp
auto Bx_of_y(double y) -> double { return B0 * std::tanh(std::sin(2.0 * M_PI * y) / delta); }
auto By_of_x(double x) -> double { return B0 * std::tanh(std::sin(2.0 * M_PI * x) / delta); }
```

- **Ran:** 64 cells across, one rank, piecewise-constant reconstruction so the inputs to every operation are exactly mirrored, integrated for a single timestep. All six pairings.
- **Showed:** both `*+b25` pairings give 1.11e-16, one unit in the last place, while both `*+ld04` give exactly 0.0. So the averaging routine is at fault independent of the compute scheme. Dumping and pairing the inputs at mirror edges localised it to a four-corner sum evaluated left to right, which pairs values that are not mirror partners.
- **Then:** fix landed. The sum regrouped so the diagonal partners combine first.
- **Why it works at 64 cells:** the question is whether one operation is mirror-covariant, not how large an effect it produces, so the answer does not depend on resolution and a laptop settles it in under a second.
- **Code:** the later two-sheet modification is recovered, including its docstring; the rest of the file is not in the tree.

---

## 2026-07-07: a false alarm in HLLD

- **Changed:** a cell-centred conserved-variable check alongside the field diagnostic, plus a dump of the star and double-star states at every interface, paired across mirrors with left and right swapped.
- **Ran:** the bench, a single timestep.
- **Showed:** mirror pairs landing in the same flux region rather than in mirrored regions, which reads as a genuine non-covariance in the solver.
- **Then:** attention moved to HLLD, and then back. The bench had zero velocity in the direction being tested, so the contact speed was exactly zero at every interface and the region selector sat on its tie across the whole domain. Adding a shear that is odd under the rotation, which leaves the initial condition symmetric, dropped the residual to exactly zero with 997 correctly mirrored region pairs. The tie is a real non-covariance but fires only at velocity nulls.
- **Lesson recorded at the time:** a problem simple enough to be exactly symmetric is also simple enough to sit on degenerate branches that no real flow visits.

---

## 2026-07-07: checking after every sub-stage

- **Changed:** a `dbg_rot180` lambda inside `advanceHydroAtLevel`, running the already-trusted parity reduction on the conserved state after each sub-stage of the update rather than once per timestep. Built because offline pairing had failed: for values assembled across a branch-selected region the mirror relation is subtle, it was reconstructed incorrectly, and the tool reported differences that were artefacts of the pairing rather than of the code.
- **Ran:** the bench, through to the timestep where an energy asymmetry first appeared.
- **Showed:** the state entering `ComputeRhsFromFluxes` exactly symmetric and the energy component leaving it not, which rules out the dual-energy path, the pressure work and the predictor step.
- **Then:** fix landed. The shared velocity-field dot product at the double-star state was being evaluated from the left side only, so an interface and its mirror inherited different rounding; averaging the two evaluations is symmetric by construction.
- **Code:** notes only.

---

## 2026-07-07 to 07-08: validation

- **Changed:** nothing.
- **Ran:** the bench for all six pairings at production reconstruction order, sustained over 40 timesteps; then the full matrix of eighteen scheme and order combinations at 1024 cells across, run to the end.
- **Showed:** exactly zero throughout. Convergence and shock-tube tests unchanged.
- **Then:** prepared for review.

---

## 2026-07-08: tooling removed, a guard added

- **Changed:** the bench and every diagnostic reverted. In their place, a regression check in `computeAfterEvolve` that gathers each field onto one rank, walks every cell pair once, and asserts exact equality or exact negation according to that field's parity, with no tolerance anywhere. The parity map that had cost a day early on reduces to three lines:

```cpp
// map a single-axis index under 180-degree rotation about the domain centre; generalised for both
// cell-centred (range [0, n-1] -> n-1-i) and face/nodal (range [0, n] -> n-i) axes.
AMREX_FORCE_INLINE auto rot180Index(int i, int n, bool is_nodal) -> int { return is_nodal ? (n - i) : (n - 1 - i); }
```

  A CMake change shipped alongside it, disabling fused multiply-add contraction for HIP device code, which had been covered for CUDA but not for HIP.
- **Ran:** verified in both directions, passing against the fixes and aborting with per-cell diagnostics when one fix was temporarily reverted.
- **Then:** merged as PR #1997 on 10 July. Three files changed for the fixes, about thirty lines.

---

## 2026-07-08 onward: the 3D rotation follow-up

- **Changed:** a flux-divergence mirror scan in `advanceHydroAtLevel`, with hooks in `HLLD.hpp` and `hydro_system.hpp`, driven from `testMHDBlast.cpp`. It compares each flux-divergence term separately, before they are summed, under a rotation that actually permutes all three axes.
- **Ran:** the MHD blast problem, whose oblique field gives it an exact symmetry under `(x,y,z) -> (y,x,-z)`.
- **Showed:** three genuine catastrophic-cancellation bugs in HLLD, none of which the in-plane rotation could reach.
- **Then:** attention moved and then stopped. Walking through convergence, conservation and robustness found no metric on which the fixed code is measurably better, so all three were abandoned rather than submitted.
- **Code:** recovered. Candidate material for a second writeup.

---

## Never run

Three items from the plan were closed without being executed: the characteristic-decomposition covariance check, the multi-box domain-decomposition check on CPU, and the unsymmetrised four-corner sum in the LLF fallback branch of the b25 averaging. The last is a known and untested candidate on a narrow code path that only fires when the HLL denominator vanishes.
