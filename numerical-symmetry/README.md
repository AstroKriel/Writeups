---
title: Hunting down sources of bitwise asymmetry
date_created: 2026-08-10
date_updated: 2026-08-10
draft: true
---

Quokka is an astrophysical simulation code that targets flows spanning a wide range of scales and regimes, where schemes must remain accurate enough to resolve low-Mach, instability-driven dynamics, but equally robust against strong shocks. Stability relies on the intentional and targeted introduction of numerical dissipation, which is, however, the same mechanism that erodes accuracy. While implementing the MHD module into Quokka, I found that symmetric test problems did not stay symmetric, with numerical departures starting small, in some cases no more than the last bit of a floating-point number, seeded by expressions whose evaluation order rounds symmetric inputs to different values. Wherever the flow then developed sharp enough gradients, small differences at the grid scale were amplified by the very instabilities the scheme was built to resolve, until they were large enough to affect the flow. This article documents how I tracked down and fixed these sources of asymmetry, and what diagnostic workflow proved productive.

## Algebraic patterns that introduce bit-level differences

When evaluating algebraic expressions on a computer, it is important to remember that the values being operated on are stored with finite precision, so associativity and distributivity are not guaranteed the way they are on paper. To see why, consider the bit precision budget allocated to representing a value, split between storing its sign, coefficient (the significant digits), and exponent (order of magnitude):

```text
value = (-1)^v_sign * (1 + v_coefficient) * 2^v_exponent
```

this representation requires

```text
n_bits = n_sign + n_coefficient + n_exponent
```

bits of storage; `v_sign` is binary, so `n_sign = 1`, `v_coefficient` is a value in `[0, 1)`, and `v_exponent` is a signed integer, with `n_coefficient` and `n_exponent` set by the precision type (see the table below).

The gap to the next exactly representable value is

```text
delta(value) = 2^(v_exponent - n_coefficient)
```

which remains constant for values with the same `v_exponent`, but not between different `v_exponent`. The relative difference between neighbours is

```text
delta(value) / abs(value) = 2^-n_coefficient / (1 + v_coefficient)
```

which is at most `2^-n_coefficient`, regardless of their magnitudes.

| Precision type | `n_bits` | `n_coefficient` | `n_exponent` | Largest relative difference between representable values | `abs(value)` range |
|---|---|---|---|---|---|
| `std::float16_t` | 16 | 10 | 5 | 9.8e-4 | 6e-5 to 7e4 |
| `std::float32_t` | 32 | 23 | 8 | 1.2e-7 | 1e-38 to 3e38 |
| `std::float64_t` | 64 | 52 | 11 | 2.2e-16 | 2e-308 to 2e308 |
| `std::float128_t` | 128 | 112 | 15 | 1.9e-34 | 3e-4932 to 1e4932 |

> **Note:** the C++23 precision types are recent names in the standard library for formats that IEEE 754 defined in 1985. The older built-in keywords `float` and `double` are still available, and (in practice) store the same formats as `std::float32_t` and `std::float64_t`, respectively.

With this, it is important to realise that rounding not only affects how values are stored, but also the result of evaluating expressions, since intermediate values also need to be represented with the same finite precision. When an operation produces a value that cannot be represented exactly, it rounds to the nearest representation.

It then follows that an operation acting on a value that produces a change smaller than the rounding threshold, `delta(value) / 2`, will leave the value unchanged. This is why numerical addition is not associative. Consider, for example, `std::float64_t` precision with `a = 1.0` and `b = c = 3/8 * delta(1.0) = 3 * 2^-55`, where `delta(1.0) = 2^-52`:

```text
(a + b) + c  ->  1.0
a + (b + c)  ->  1.0000000000000002
```

Even though both orderings combine the same three exactly representable values, they yield different results. This is because shifting `a` by `3/8 * delta(1.0)` falls short of the rounding threshold, so the result rounds back down to `1.0`. Combining the two small terms together first gives `b + c = 3/4 * delta(1.0)`, which exceeds the rounding threshold, so the result reaches the next representable value:

```text
1.0           rounding threshold            1.0000000000000002
 |---------------------*---------------------|
                  ^               ^
 1.0 + 3/8 delta(1.0)             1.0 + 3/4 delta(1.0)
         rounds down              rounds up
```

The two expressions for summing `a`, `b`, and `c` land on opposite sides of the rounding threshold, and therefore yield results that differ by one bit.

Two patterns in particular are prone to this. The first is any sum of three or more terms, since the order in which they are written decides which pairs meet first, and that is the shape of every weighted combination in the solver:

```text
y = w_0 * x_0 + w_1 * x_1 + w_2 * x_2
```

The second is a quantity that could be computed in more than one way, where the forms agree in exact arithmetic but not in the last bit. All three of these compute the midpoint of `a` and `b`:

```text
(a + b) / 2
a + (b - a) / 2
b + (a - b) / 2
```

The last two are the same expression with `a` and `b` exchanged. They can disagree because `e = b - a` is itself rounded before being halved, and that error is then added to `a` in one and subtracted from `b` in the other, so the two approach the midpoint from opposite sides. The first is immune, since `a + b` and `b + a` are exactly equal in IEEE arithmetic.

To see this, take `a = 1` and `b = 1e16`, far enough apart that `b - a` needs more significant digits than `std::float64_t` can hold:

```text
b - a            =  9999999999999999  ->  rounds to 10000000000000000
true midpoint    =  5000000000000000.5

(a + b) / 2      ->  5000000000000000
a + (b - a) / 2  ->  5000000000000001
b + (a - b) / 2  ->  5000000000000000
```

The rounding overshoots by exactly `1`, so half of that error is added in one form and subtracted in the other, placing the two on the representable values immediately either side of the true midpoint:

```text
5000000000000000       5000000000000000.5       5000000000000001
        |                       |                       |
 b + (a - b) / 2          true midpoint          a + (b - a) / 2
```

Neither of the last two is a careless choice, though. `(a + b) / 2` overflows when the sum exceeds the largest representable value, even where the midpoint itself is perfectly ordinary. Numerical safety and symmetry can therefore pull in different directions.

Neither pattern is a mistake, and in exact arithmetic neither would matter. They matter here because something in the solver produces two computations that ought to agree: a location and the one that a 180 degree rotation about the domain centre maps it onto compute the same quantity from terms whose roles have been exchanged. A fixed order then makes the two sum in opposite sequence, and a fixed choice makes them start from opposite sides. Finding and fixing the places where this happens is what the rest of this article is about.

---

## The measurement that did not work

The first instinct was to measure the asymmetry of the final state across the solver's interchangeable schemes, so I ran twelve simulations at production resolution on A100s: six combinations of the electromotive-force machinery, each with and without a candidate fix, all the way to the end of the run. The fix improved two combinations, made three worse, and left one unchanged.

I built a mechanism out of that table. The averaging routines assume the four corner values arrive in a particular geometric order, so if one of the compute schemes filled those slots differently, the fix would be pairing the wrong values, and the scheme-dependent outcomes would follow. The prediction matched four of the six cases. To confirm it, I printed the raw corner values at a mirror-symmetric pair of edges, and all three schemes produced bit-for-bit identical values with the mirror relation holding exactly. The mechanism did not exist and the agreement had been coincidence.

The reason is in the test problem. A fully developed Orszag-Tang vortex is chaotic, so a difference of one part in 10^16 at the first step reaches the percent level by the end. The final residual therefore records which trajectory a run fell onto, not how large the perturbation was that pushed it there. Rankings built from those numbers are unfalsifiable: a smaller seed can produce a larger final residual, and nothing in the data distinguishes the two.

---

## The parity map

Every instrument that followed compared a quantity against its mirror image, so all of them depended on knowing what each quantity becomes under the rotation, and that turned out to be the easiest thing to get wrong.

Density and energy are even. In-plane momenta and field components are odd, so their residual is a sum rather than a difference. Cell-centred quantities flip about `N-1-i`, but face-centred and edge-centred ones live on the nodes and flip about `N-i` instead, an off-by-one that silently corrupts every comparison it touches. The two sides of an interface exchange roles, so a left state must be compared against the mirror cell's right state. The four corner values around an edge swap diagonally.

I got the staggered index flip wrong early on and spent time chasing a reported asymmetry in code that was correct. After that the parity map was derived on paper before any new quantity was instrumented.

---

## Climbing towards the source

The starting point was an offline script over the saved snapshots, computing the per-field residual through the existing loader. Run on a reduced configuration, one rank, one box, lowest-order reconstruction, forward Euler, it established the first real fact: after a single step the hydrodynamic fields were still exactly symmetric while the magnetic components were not, which put the seed in the magnetic update rather than anywhere in the hydrodynamics. It could go no further, because the only quantities it can see are the ones written to disk.

Next was bisection by runtime knob, swapping schemes, reconstruction order, resolution and box count from the configuration file with no recompile. This produced the resolution ladder, which showed the residual sitting at the floor through 512 cells and running away at 1024, and the order sweep, which implicated the parabolic reconstruction and exonerated the limiter on top of it. Then the knobs stopped discriminating: two structurally unrelated compute schemes returned the same asymmetry to twelve significant figures, which meant the cause lived in code shared by both, and no combination of runtime settings could resolve it further.

That forced instrumentation into the source. The first version printed intermediate values at a mirror-symmetric pair of cells, gated behind a runtime flag so the build could be reused, with the domain forced into a single box so that both cells were owned by the same rank and each print fired exactly once per substep. This is what refuted the corner-ordering hypothesis, and it is also what localised the original structural bug: the inputs to the averaging were exactly symmetric, the output was not, and the wave speeds gathered inside it were about five percent asymmetric. Its limitation is obvious in hindsight, which is that it requires knowing which cell to look at.

To answer that, the residual moved into the timestep hook and ran over the whole field every step, reporting both the magnitude and the location of the worst cell. Getting the location out of a GPU reduction meant encoding the cell indices into a single comparable scalar so the reduction could carry them alongside the value. That found a sharp onset partway through the run, at a cluster of cells that turned out to sit on a genuine reconnection site, which was useful and also a warning: the place where a seed is amplified fastest is not the place where it originates.

Finding the operation rather than the cell meant dumping every input and intermediate at every interface and pairing mirrored ones offline. For the intermediate star states this worked, because their mirror relation is a clean swap of the two interface sides. For assembled fluxes it did not. Those are combined across a branch-selected region, the mirror relation between them is subtle enough that I reconstructed it incorrectly, and the tool reported differences that were artefacts of my own pairing rather than of the code. A diagnostic that returns wrong answers confidently is worse than one that returns nothing.

The replacement was the instrument that finished the job: the parity check, already trusted from the field-level version, run in situ on the conserved state after each sub-stage of the update. Nothing had to be paired by hand, the flux divergence was handled by the solver rather than by me, and it pinned the remaining seed to the energy component of a single function, with the state entering that function exactly symmetric and the state leaving it not.

---

## The specimen

Alongside the instruments there was the question of what to run them on, and the answer was a purpose-built problem: a sharp, exactly symmetric current sheet at 64 cells across, one rank, lowest-order reconstruction, one step. Because the check asks whether a single operation is mirror-covariant, and not how large an effect it produces, the answer does not depend on resolution. A laptop settles in under a second what the cluster had been failing to answer with three weeks of GPU time.

The first version of that problem manufactured a bug. It had zero velocity in the direction being tested, which set the contact wave speed to exactly zero at every interface, which left the Riemann solver's region selector sitting precisely on its tie-break across the entire domain. The tie is genuinely not mirror-covariant, so the bench reported a seed everywhere, and I spent a day treating a real but measure-zero edge case as the dominant bug. Adding a shear that is odd under the rotation, which leaves the initial condition symmetric while making that speed nonzero, dropped the residual to exactly zero and closed the item. A problem simple enough to be exactly symmetric is also simple enough to sit on degenerate branches that no real flow visits.

---

## The three seeds

What all of this found was three seeds, each worth one unit in the last place, and each the same mistake wearing different clothes.

The first is in the high-order reconstruction, where the moments from the left, centre and right stencils are combined in written order:

```cpp
const double q_x = wL * sL_x + wC * sC_x + wR * sR_x;
```

Under the rotation the left and right stencils exchange roles, so the mirror cell evaluates the same three products in the opposite order and rounds differently. Pairing the two mirror partners before adding the centre makes both cells round identically:

```cpp
const double q_x = (wL * sL_x + wR * sR_x) + wC * sC_x;
```

The same treatment applies to the weight normalisation and to the individual stencil moments, which had to be rewritten centre-outwards so that the left stencil's term order is the exact mirror of the right one's.

The second is in the field averaging, where the four corner values around an edge are summed left to right:

```cpp
(emf_LB - emf_LT + emf_RB - emf_RT)
```

The rotation maps the lower-left corner onto the upper-right and the lower-right onto the upper-left, so the partners here are diagonal, and summing along rows pairs values that are not partners at all. Grouping the diagonals fixes it:

```cpp
((emf_LB - emf_RT) + (emf_RB - emf_LT))
```

The third is different in kind. In the Riemann solver, the shared velocity-field dot product at the double-star state is mathematically identical on both sides of the interface, and was computed from the left side alone:

```cpp
tmp = spds[2] * bx + (u_dstar_L.my * u_dstar_L.by + u_dstar_L.mz * u_dstar_L.bz) / u_dstar_L.rho;
```

A face and its mirror swap left for right, so each inherits a different side's rounding, and the difference propagates into the energy flux. Since the two evaluations are exact partners, averaging them is symmetric by construction:

```cpp
tmp = spds[2] * bx + 0.5 * ((u_dstar_L.my * u_dstar_L.by + u_dstar_L.mz * u_dstar_L.bz) / u_dstar_L.rho +
			    (u_dstar_R.my * u_dstar_R.by + u_dstar_R.mz * u_dstar_R.bz) / u_dstar_R.rho);
```

None of the three changes the mathematical result, and each shifts the computed result by up to one bit, which is the entire point.

The evidence behind them is not equally strong, and it is worth saying so. Two were caught red-handed, with a measured mismatch on a named expression. The reconstruction fix was isolated to a function by elimination rather than to a term by dump-and-pair, and its sub-changes were applied and verified together, so I cannot claim each one is independently load-bearing.

With all three in, the residual is exactly zero on the bench for every scheme combination at production order, sustained over tens of steps. At production resolution, across the full matrix of eighteen scheme and order combinations run to the end, the rotation residual is exactly zero as well. The convergence and shock-tube tests pass unchanged.

---

## What shipped

The fixes are about thirty lines across three files. Everything built to find them was thrown away: the current-sheet bench was not a physics test and would have needed maintaining, and the in-situ checkers were scaffolding wired through the update loop.

What did survive is the check itself, promoted into a regression test that runs at the end of the Orszag-Tang problem. It gathers each field onto one rank, so it works under any domain decomposition and on GPU builds, walks every cell pair once, and asserts exact equality or exact negation according to that field's parity. The index mapping that cost me a day early on is three lines of it:

```cpp
// map a single-axis index under 180-degree rotation about the domain centre; generalised for both
// cell-centred (range [0, n-1] -> n-1-i) and face/nodal (range [0, n] -> n-i) axes.
AMREX_FORCE_INLINE auto rot180Index(int i, int n, bool is_nodal) -> int { return is_nodal ? (n - i) : (n - 1 - i); }
```

The comparison is a bare inequality against the partner value, with no tolerance anywhere:

```cpp
const amrex::Real expected = (parity == Rot180Parity::Even) ? val : -val;
if (val_rot != expected) {
	++num_diffs;
}
```

A future change that reintroduces an unpaired sum in reconstruction, averaging or the Riemann solver now fails with the offending cell pair printed at full precision, rather than silently seeding an asymmetry that only becomes visible three weeks and several thousand GPU hours later. I checked it in both directions before merging: clean against the fixes, and reliably aborting when I temporarily reverted one of them.

The three fixes and the regression test merged as PR #1997.
