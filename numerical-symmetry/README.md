---
title: Hunting down sources of bitwise asymmetry
date_created: 2026-08-10
date_updated: 2026-08-14
draft: false
---

While extending the hydrodynamic solver in the simulation code [Quokka](https://github.com/quokka-astro/quokka) to magnetohydrodynamics (MHD), I found that a validation test with point-reflection symmetry did not evolve symmetrically. This was not because the solver I had implemented was inaccurate, but instead because some expressions in it were asymmetrically seeding differences in the last bit of floating-point numbers. Now, bit-level symmetry was never a requirement for any of the astrophysical systems that Quokka studies, but I was nevertheless keen to track these sources down. This article is an account of how I did so, and what diagnostic tools and workflows made this tractable.

## Algebraic patterns that introduce bit-level differences

When evaluating algebraic expressions on a computer, it is important to remember that the values being operated on are stored with finite precision, so associativity and distributivity are not guaranteed the way they are on paper. To see why, consider the bit budget allocated to representing a value with finite precision, split between storing its sign, coefficient (the significant digits), and exponent (order of magnitude):

```text
value = (-1)^v_sign * (1 + v_coefficient) * 2^v_exponent
```

This representation requires

```text
n_bits = n_sign + n_coefficient + n_exponent
```

bits of storage, where `n_sign = 1` since `v_sign` is binary, `v_coefficient` is a value in `[0, 1)`, and `v_exponent` is a signed integer, with `n_coefficient` and `n_exponent` set by the precision type (see the table below).

The distance from `value` to the next exactly representable value is

```text
delta[value] = 2^(v_exponent - n_coefficient)
```

which remains constant for values with the same `v_exponent`, but not between different `v_exponent`. The relative difference between neighbouring exactly representable values is

```text
delta[value] / abs[value] = 2^-n_coefficient / (1 + v_coefficient)
```

which is at most `2^-n_coefficient`.

| Precision type | `n_bits` | `n_coefficient` | `n_exponent` | Largest relative difference between representable values | `abs[value]` range |
|---|---|---|---|---|---|
| `std::float16_t` | 16 | 10 | 5 | 9.8e-4 | 6e-5 to 7e4 |
| `std::float32_t` | 32 | 23 | 8 | 1.2e-7 | 1e-38 to 3e38 |
| `std::float64_t` | 64 | 52 | 11 | 2.2e-16 | 2e-308 to 2e308 |
| `std::float128_t` | 128 | 112 | 15 | 1.9e-34 | 3e-4932 to 1e4932 |

> **Note:** the [C++23 precision types](https://en.cppreference.com/w/cpp/types/floating-point) are recent names in the standard library for formats that IEEE 754 defined in 1985. The older built-in keywords `float` and `double` are still available, and (in practice) store the same formats as `std::float32_t` and `std::float64_t`, respectively.

With this, it is important to realise that rounding not only affects how values are stored, but also the intermediate results produced from evaluating expressions with multiple operations, since intermediate values themselves also need to be represented with the same finite precision. A change from an additive operator (i.e. `+` or `-`) will only be applied if it is large enough to be represented; the change needs to be larger than the rounding threshold of the value it is being applied to:

```text
rounding threshold = delta[value] / 2
```

so a change smaller than this leaves the value unchanged.

### Order of operation

Consider `std::float64_t` precision with `a = 1.0`, where `delta[a] = 2^-52`, and `b = 3/8 * delta[a] = 3 * 2^-55`:

```text
(a + b) + b -> 1.0
a + (b + b) -> 1.0000000000000002
```

Even though both orderings combine the same exactly representable values, they yield different results. This is because `b = 3/8 * delta[a]` is smaller than the rounding threshold for `a`, so `a + b` rounds back down to `a`. Whereas `b + b = 3/4 * delta[a]` exceeds the rounding threshold, so `a + (b + b)` reaches the next representable value from `a`:

```text
a = 1.0        rounding threshold           1.0000000000000002
 |---------------------*---------------------|
                  ^                 ^
    a + 3/8 delta[a]                a + 3/4 delta[a]
         rounds down                rounds up
```

Since the two ways of summing `a` and `2 * b` land on opposite sides of the rounding threshold, they yield results that differ by one bit.

### Requirement for point-reflection symmetry

The MHD solver I implemented in Quokka contains a large number of arithmetic expressions, and a subtle directional bias in the grouping of any one expression would be enough to seed (bit-level) asymmetries. In fact, the test problem that led to this hunt is particularly good at exposing any grouping like this, because the instability it develops at high resolution amplifies asymmetric differences. This problem was the Orszag-Tang vortex, which is set up on a domain `x, y` in `[-L/2, L/2]`, symmetric under the point reflection `(x, y) -> (-x, -y)`; the flow in one corner of the domain should then be an exact reflection of the flow in the opposite corner.

When I ran the simulation, I found that this reflection remained bit-exact for most of the domain, but there were a few regions where it did not (see for example the figure below).

![Current density in the Orszag-Tang vortex at t=0.85, run with 1024^2 cells, alongside its departure from point-reflection symmetry](figures/orszag_tang-ncells=1024-unsymmetric-residual.png)

To see what point-reflection symmetry requires, consider a `value` computed from `y` evaluated at `x-dx`, `x`, and `x+dx`:

```text
            x-dx         x          x+dx
   ... |-----*-----|-----*-----|-----*-----| ...
                x-dx/2       x+dx/2
```

where `dx` is the cell width, so cell centres sit at integer multiples of `dx`, and cell interfaces sit between them. Each term in the calculation carries a weight `w` that the scheme is free to choose dynamically:

```text
value[x] = w[x-dx] * y[x-dx] + w[x] * y[x] + w[x+dx] * y[x+dx]
```

A symmetric solution requires `y[x] = y[-x]` everywhere, so `y[-(x+dx)] = y[x+dx]` and `y[-(x-dx)] = y[x-dx]`, and the weights mirror in the same way. Since the order of operation matters, any grouping that favours one side can yield results at the two mirrored points that differ in the last bit. This is avoided by pairing the two terms that the point reflection swaps:

```text
value[ x] = (w[x-dx] * y[x-dx] + w[x+dx] * y[x+dx]) + w[x] * y[x]
value[-x] = (w[x+dx] * y[x+dx] + w[x-dx] * y[x-dx]) + w[x] * y[x]
```

The expressions for `value[x]` and `value[-x]` now differ only by the order of the two terms in the round brackets; while associativity and distributivity are not guaranteed under finite-precision rounding, commutativity is. So this grouping is what point-reflection symmetry requires of every expression in the solver, and the rest of this article documents how I found the places where it was not satisfied.

---

## Finding where symmetry breaks

While perfect symmetry in a turbulent, non-linear flow is quite an artificial scenario, we are nevertheless free to explore it numerically. The Orszag-Tang vortex I introduced earlier begins with smooth initial conditions, and evolves into a state filled with tearing-unstable current sheets that spiral symmetrically around the domain centre. At every resolution I ran this problem with, bit-level symmetry broke once sufficiently sharp gradients formed, for example in the `1024^2` simulation shown in the figure above. On coarser grids the asymmetry stayed small and did not noticeably affect the flow, but when I ran with production scale resolutions, I found that asymmetries became amplified by the tearing instabilities that the higher resolutions resolve. Asymmetry therefore had to be fixed at the source, rather than suppressed by adding dissipation to the scheme, which would degrade its accuracy. [Fleischmann, Adami and Adams (2019)](https://doi.org/10.1016/j.compfluid.2019.04.004) show that this kind of asymmetry is a general feature of low-dissipation schemes in floating-point arithmetic, and provide detailed worked examples that I frequently referred back to. I highly recommend it to anyone interested in the numerics of Godunov-based solvers!

### Bisecting the physics

To answer whether asymmetry was introduced by the MHD solver, or if it was already present in the existing hydrodynamic solvers, I ran the Liska-Wendroff implosion problem with both solvers (setting magnetic fields to zero in the MHD run). The implosion only evolves correctly if the solver preserves the problem's symmetry, and both the hydrodynamic and MHD runs did. This, unfortunately, was because the test did not exercise the right symmetry: the implosion is centred on a corner of the domain, so the problem is mirror-symmetric about the domain diagonal, `(x, y) -> (y, x)`, rather than point-symmetric about the centre, `(x, y) -> (-x, -y)`.

I later realised that one of the sources of point-reflection asymmetry was in the highest-order reconstruction scheme, which a pure hydrodynamic problem could have exposed. Though such a problem would need the symmetry `(x, y) -> (-x, -y)`, and a flow with non-monotonic structure, since the limiter only engages where the reconstruction stops being monotonic, and that is the branch the defect sat in. The implosion test would have satisfied both criteria if the converging point were shifted from the domain corner to its centre, as would a centred, non-advecting vortex.

### Studying the problematic regime directly

Rather than return to the Orszag-Tang vortex, where I needed to wait many time steps for sharp current sheets to form, I opted to directly set up a simulation where current sheets satisfy `(x, y) -> (-x, -y)` from the get-go. This set up looked like:

```text
b_x[x, y] = tanh[sin[2*pi*y] / width]; v_x[x, y] =  tanh[sin[2*pi*y] / width]
b_y[x, y] = tanh[sin[2*pi*x] / width]; v_y[x, y] = -tanh[sin[2*pi*x] / width]
```

on a domain with `x, y` in `[-1/2, 1/2]`, and the sheet width parameterised by the number of cells it spans,

```text
width = pi * n_sheet / n_cells
```

where I ran with `n_sheet = 1` and `n_cells = 64` on my local machine. Since these initial conditions satisfy `(x, y) -> (-x, -y)`, and `vec[v]` is not parallel to `vec[b]`, the electromotive force `-vec[v] x vec[b]` is non-zero, and only a few time steps were needed to expose sources of symmetry breaking. This made bisecting the codebase far more practical than with the Orszag-Tang vortex.

### Bisecting the solver

Quokka adopts a second order Runge-Kutta (RK) time integrator, where both stages perform the same sequence of operations. Since the source of asymmetry first acts in the first stage, I disabled the second, which leaves a forward Euler integration that runs the following sequence once per time step:

```text
        operations in a single RK stage:             available schemes:
                                                |
  reconstruct conserved states at cell faces ---* <- PCM, PLM, PPM, PPM-EP
                                                |
                   solve the Riemann problem ---*
                                                |
           reconstruct v and b at cell edges ---* <- PCM, PLM, PPM, PPM-EP
                                                |
 compute the four EMF quadrants at each edge ---* <- 3x schemes
                                                |
       average the EMF quadrants to the edge ---* <- 2x schemes
                                                |
update the cell-centred conserved quantities ---*
                                                |
      update the face-centred magnetic field ---*
                                                |
                                                v
```

Several of these operations can be run with different schemes, including the EMF compute and EMF averaging operations, and the reconstruction (i.e. interpolation) of quantities.

The order of each reconstruction scheme:

```text
order 1: piece-wise constant (PCM)
order 2: piece-wise linear (PLM)
order 3: piece-wise parabolic (PPM)
order 5: extremum-preserving piece-wise parabolic (PPM-EP)
```

changes how many neighbouring cells are used in the calculation, with higher orders producing more accurate estimates (in smooth flows). They achieve this through more arithmetic, but the more neighbours a scheme combines, the harder it becomes to group them in a symmetric way. The lower orders are therefore useful as a control, since they combine so few terms that there is little opportunity for the grouping to break the simulation's symmetry.

The same argument extends to every part of the code that combines values from neighbouring cells. In total, many parts of the code could be the source of the asymmetry, so rather than reading through all of it, I opted to bisect the solver, checking whether `(x, y) -> (-x, -y)` was satisfied after each of these operations. Where an operation broke the symmetry, I dug deeper into it, swapping between schemes where alternatives were available to see which of them were affected.

In my digging, it was useful to build a suite of (temporary) utility functions that allowed me to jump to different parts of the solver and check `(x, y) -> (-x, -y)`. This included:

```cpp
/// Return the index that `index` maps to under `(x, y) -> (-x, -y)` reflection.
auto reflectIndex(
    const int index,
    const int n_cells,
    const bool is_face
) -> int
{
    return is_face ? (n_cells - index) : (n_cells - 1 - index);
}
```

where `is_face` was necessary, since cell interfaces reflect to a different index:

```text
|-----x-----|-----|-----|
|     x  i  |     |     |
|-----x-----|-----|-----|
|     |     |     |     |
|-----|-----|-----|-----|
|     |     |     |     |
|-----|-----|-----x-----|
|     |     | N-i x     |
|-----|-----|-----x-----|
```

The point-reflection symmetry of a field is checked as follows:

```cpp
/// Measured departure of a field from `(x, y) -> (-x, -y)` symmetry.
struct SymmetryResidual
{
    int n_broken_pairs = 0;
    double max_magnitude = 0.0;
};

/// Compare every value in `field` against its corresponding value at `(-x, -y)`.
auto computeSymmetryResidual(
    const amrex::Array4<const amrex::Real> &field,
    const amrex::IntVect &is_face,
    const std::array<int, 3> &n_cells,
    const int sign_r
) -> SymmetryResidual
{
    SymmetryResidual symmetry_residual;
    // a cell-centred axis spans n_cells, a face-centred axis spans n_cells + 1
    for (int iz = 0; iz < n_cells[2] + is_face[2]; ++iz) {
        for (int iy = 0; iy < n_cells[1] + is_face[1]; ++iy) {
            for (int ix = 0; ix < n_cells[0] + is_face[0]; ++ix) {
                const int ix_r = reflectIndex(ix, n_cells[0], is_face[0] != 0);
                const int iy_r = reflectIndex(iy, n_cells[1], is_face[1] != 0);
                // directly walk the lower indices and only visit the partner under symmetry
                if (ix_r < ix || (ix_r == ix && iy_r < iy)) {
                    continue;
                }
                const double value = field(ix, iy, iz);
                const double value_r = field(ix_r, iy_r, iz);
                const double difference = value - sign_r * value_r;
                if (difference != 0.0) {
                    ++symmetry_residual.n_broken_pairs;
                    symmetry_residual.max_magnitude = std::max(
                        symmetry_residual.max_magnitude,
                        std::abs(difference)
                    );
                }
            }
        }
    }
    return symmetry_residual;
}
```

The check itself is called through a single entry point:

```cpp
/// A labelled field, copied onto a single box.
struct SymmetricField
{
    std::string label;
    amrex::MultiFab field;
};

/// Report fields that break `(x, y) -> (-x, -y)`.
auto reportBrokenFields(
    const std::vector<SymmetricField> &fields,
    const std::array<int, 3> &n_cells
) -> int
{
    int n_broken_fields = 0;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        for (const auto &entry : fields) {
            const amrex::MFIter mfi(entry.field);
            const amrex::IntVect is_face = entry.field.ixType().toIntVect();
            // a field is either even or odd under `(x, y) -> (-x, -y)` reflection, but for some quantities
            // it is hard to know which they are, so this measures the residual for both cases
            const SymmetryResidual even_residual = computeSymmetryResidual(entry.field.const_array(mfi), is_face, n_cells, +1);
            const SymmetryResidual odd_residual = computeSymmetryResidual(entry.field.const_array(mfi), is_face, n_cells, -1);
            if (even_residual.n_broken_pairs == 0 || odd_residual.n_broken_pairs == 0) {
                continue;
            }
            // whichever case has the fewest symmetry breaks is likely the one the field actually is
            const SymmetryResidual &residual =
                (even_residual.n_broken_pairs < odd_residual.n_broken_pairs) ? even_residual : odd_residual;
            ++n_broken_fields;
            amrex::Print() << entry.label << ": " << residual.n_broken_pairs
                           << " broken pairs, largest difference " << residual.max_magnitude << "\n";
        }
    }
    // copy the count to every rank, so they all return the same verdict
    amrex::ParallelDescriptor::Bcast(&n_broken_fields, 1, amrex::ParallelDescriptor::IOProcessorNumber());
    return n_broken_fields;
}
```

where, in practice, I constructed a state to check by collecting the relevant arrays using:

```cpp
/// Copy `field_in` onto a single box covering `domain`.
auto copyToSingleBox(
    const amrex::MultiFab &field_in,
    const int icomp,
    const amrex::Box &domain
) -> amrex::MultiFab
{
    const amrex::BoxArray box_array(amrex::convert(domain, field_in.ixType()));
    const amrex::DistributionMapping distribution(
        amrex::Vector<int>{amrex::ParallelDescriptor::IOProcessorNumber()}
    );
    amrex::MultiFab field_out(box_array, distribution, 1, 0);
    field_out.ParallelCopy(field_in, icomp, 0, 1);
    return field_out;
}

/// Append every component of `field_in` to `fields_out`, labelled by `label`.
void addSymmetricFields(
    std::vector<SymmetricField> &fields_out,
    const amrex::MultiFab &field_in,
    const amrex::Box &domain,
    const std::string &label
)
{
    for (int icomp = 0; icomp < field_in.nComp(); ++icomp) {
        fields_out.push_back({
            label + "[" + std::to_string(icomp) + "]",
            copyToSingleBox(field_in, icomp, domain)
        });
    }
}
```

Moving the `reportBrokenFields(...)` check from one part of the codebase to the next was then a matter of collecting a different set of fields. Reporting each broken field by name, alongside how many pairs differ and by how much, is what made this a bisection rather than a yes-or-no test: a bare "something is asymmetric" tells you nothing about where to look next.

## Restoring point-reflection symmetry

The bisection ended up highlighting three sources of symmetry breaking: one in one of the two EMF averaging schemes, one in the MHD Riemann solver, and one in the PPM-EP reconstruction scheme. As I show below, each source combined its terms in an order that, for the reasons I discussed at the start of this article, produced values at `(x, y)` that differed in the last bit from those at `(-x, -y)`. To keep the investigation tractable, though, I first ran a pass with the lowest order schemes, to get a baseline, and then varied the schemes one family at a time: first the EMF averaging, then the EMF compute, and finally the reconstruction orders.

> **Note:** Where Quokka's code did not explicitly group terms, I use `->` below to show the grouping that [C++ resolves them to](https://en.cppreference.com/w/cpp/language/operator_precedence).

### The EMF averaging

Running the setup I introduced above with the lowest order schemes, the conserved states broke symmetry on the very first time step. Bisecting the sequence of operations placed the break at the EMF averaging: every EMF compute scheme preserved `(x, y) -> (-x, -y)`, but one of the two averaging schemes did not. It turned out that the culprit was a multi-term expression with no explicit grouping, so the compiler evaluated it left to right:

```cpp
// before
emf_LB - emf_LT + emf_RB - emf_RT -> ((emf_LB - emf_LT) + emf_RB) - emf_RT
```

Under `(x, y) -> (-x, -y)` reflection, the left-bottom (LB) quadrant pairs with the right-top (RT), and the right-bottom (RB) with the left-top (LT), so the fix is to group them that way:

```cpp
// after
(emf_LB - emf_RT) + (emf_RB - emf_LT)
```

### The Riemann solver

With the EMF averaging fixed, I ran the simulation again, and this time found that the conserved states remained bit-exact for quite a few time steps, only breaking on the sixth. Probing the fluxes returned by the Riemann solver showed that they were already asymmetric on the second time step, but those bit-level differences did not propagate to the conserved quantities, because they were smaller than the rounding threshold of the quantity they were combined with.

The asymmetry in the Riemann fluxes only appeared in some parts of the flow, which ruled out arithmetic common to every face, and instead pointed to arithmetic gated behind a branch for a particular dynamical regime. Recording which branch each face took, alongside the branch taken by its partner, revealed that the source was in the branch associated with the double-star state, where
```cpp
// before: evaluated from the left state only
(dstar_L.my * dstar_L.by + dstar_L.mz * dstar_L.bz) / dstar_L.rho
```

was constructed purely from the left state quantities, which introduced a directional bias that does not respect `(x, y) -> (-x, -y)` symmetry. The fix was to remove this bias with:

```cpp
// after: evaluated from both states averaged together
0.5 * (
      (dstar_L.my * dstar_L.by + dstar_L.mz * dstar_L.bz) / dstar_L.rho
    + (dstar_R.my * dstar_R.by + dstar_R.mz * dstar_R.bz) / dstar_R.rho
)
```

I confirmed that every branch in the Riemann solver had been realised by at least one face in the problem, and also produced a flux that was symmetric under `(x, y) -> (-x, -y)`.

> **Note:** the double-star state only exists when the transverse component of the magnetic field is non-zero, so this source of asymmetry could not have been detected in any purely-hydrodynamic problem.

### The reconstruction

Following both fixes described above, `(x, y) -> (-x, -y)` was successfully preserved throughout the full RK update when PCM reconstruction was used. All of the higher-order reconstruction schemes, except for PPM-EP, also preserved this same symmetry. That left PPM-EP to account for, where values at every cell's interfaces are reconstructed from a 5-point stencil, with the extremum-preserving limiter engaging wherever that reconstruction stops being monotonic. When it engages, the scheme falls back to a WENO stencil weighting, which repairs clipping that would otherwise flatten an extremum. To determine whether the weighting or the limiter was at fault, I forced the condition guarding the weighting to `false` so that it was always skipped, leaving the limiter's clipping to apply. Doing so restored `(x, y) -> (-x, -y)` symmetry, and isolated the fault to the weighting. Working through the expressions inside it led me to the weighted sum of the three stencil estimates:

```cpp
// before
wL * sL_x + wC * sC_x + wR * sR_x -> (wL * sL_x + wC * sC_x) + wR * sR_x
```

Under `(x, y) -> (-x, -y)` reflection, the left stencil (L) pairs with the right (R), and the centre (C) with itself, so the fix was to group them that way:

```cpp
// after
(wL * sL_x + wR * sR_x) + wC * sC_x
```

There were also three more expressions with this same directional bias, and each was fixed with the same grouping order.

Two other sources of asymmetry needed a different fix, though, because the symmetry breaking was coming from partner terms computed in a way that was inconsistent with one another:

```cpp
// before
sL_x = -2.0 * q[i-1] + 0.5 * q[i-2] + 1.5 * q[i]   -> (-2.0 * q[i-1] + 0.5 * q[i-2]) + 1.5 * q[i]
sR_x = -1.5 * q[i]   + 2.0 * q[i+1] - 0.5 * q[i+2] -> (-1.5 * q[i]   + 2.0 * q[i+1]) - 0.5 * q[i+2]
```

here `sL_x` combines `q[i-1]` with `q[i-2]` first, while `sR_x` combines `q[i]` with `q[i+1]`, and those two pairs are not reflections of each other under `(x, y) -> (-x, -y)`. The fix was to rewrite `sL_x` to run in the same direction as `sR_x` (and to make the grouping explicit):

```cpp
// after
sL_x =  (1.5 * q[i] - 2.0 * q[i-1]) + 0.5 * q[i-2]
sR_x = (-1.5 * q[i] + 2.0 * q[i+1]) - 0.5 * q[i+2]
```

## Symmetry at production resolution

The payoff of the discipline that this investigation required is that the Orszag-Tang vortex, when run at `8192^2`, now looks like:

![Current density in the Orszag-Tang vortex at t=0.85, run with 8192^2 cells and all fixes in place. The lower-right half shows the field; the upper-left shows its departure from point-reflection symmetry, which is zero everywhere](figures/orszag_tang-ncells=8192-symmetric-zoomins.png)

where point-reflection symmetry is now not simply preserved to within floating-point round-off, but exactly, down to the last bit.

> **Note:** with hindsight it is tempting to suggest that most of this effort could have been avoided by simply scouring the solver for unpaired sums. But symmetry is only one property that numerical arithmetic has to satisfy; numerical stability also needs to be considered, and it is more important. Regrouping expressions blindly, therefore, risks losing it. Bisecting in the way described in this article makes sure that every change is one that the data actually demanded.

## Further reading

- Fleischmann, N., Adami, S., and Adams, N. A. (2019). [Numerical symmetry-preserving techniques for low-dissipation shock-capturing schemes](https://doi.org/10.1016/j.compfluid.2019.04.004). *Computers and Fluids* 189, 94-107. ([link to the open access pdf](https://mediatum.ub.tum.de/doc/1506739/469086.pdf))
- [C++ operator precedence](https://en.cppreference.com/w/cpp/language/operator_precedence) and the left-to-right associativity of additive operators.
- [Floating-point types](https://en.cppreference.com/w/cpp/types/floating-point) introduced in C++23.
