---
title: Hunting down sources of bitwise asymmetry
date_created: 2026-08-10
date_updated: 2026-08-10
draft: true
---

Quokka is an astrophysical simulation code that targets flows spanning a wide range of scales and regimes in galaxies. To support this, I extended its hydrodynamic solvers to magnetohydrodynamics (MHD) by adding a series of schemes that only introduce numerical dissipation where it is needed to stabilise the solution against shocks. In doing so, I found that symmetric test problems did not stay symmetric: expressions whose evaluation order rounds symmetric inputs to different values seeded differences in the last bit of a floating-point number, and with little dissipation to damp them, those differences grew. This article documents how I tracked down and fixed these sources of asymmetry, and what diagnostic workflow proved productive.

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
delta[value] = 2^(v_exponent - n_coefficient)
```

which remains constant for values with the same `v_exponent`, but not between different `v_exponent`. The relative difference between neighbours is

```text
delta[value] / abs[value] = 2^-n_coefficient / (1 + v_coefficient)
```

which is at most `2^-n_coefficient`, regardless of their magnitudes.

| Precision type | `n_bits` | `n_coefficient` | `n_exponent` | Largest relative difference between representable values | `abs[value]` range |
|---|---|---|---|---|---|
| `std::float16_t` | 16 | 10 | 5 | 9.8e-4 | 6e-5 to 7e4 |
| `std::float32_t` | 32 | 23 | 8 | 1.2e-7 | 1e-38 to 3e38 |
| `std::float64_t` | 64 | 52 | 11 | 2.2e-16 | 2e-308 to 2e308 |
| `std::float128_t` | 128 | 112 | 15 | 1.9e-34 | 3e-4932 to 1e4932 |

> **Note:** the C++23 precision types are recent names in the standard library for formats that IEEE 754 defined in 1985. The older built-in keywords `float` and `double` are still available, and (in practice) store the same formats as `std::float32_t` and `std::float64_t`, respectively.

With this, it is important to realise that rounding not only affects how values are stored, but also the result of evaluating expressions, since intermediate values also need to be represented with the same finite precision. When an operation produces a value that cannot be represented exactly, it rounds to the nearest representation.

The rounding threshold is half that gap,

```text
rounding threshold = delta[value] / 2
```

so an operation that produces a change smaller than it will leave the value unchanged.

### Order of operation

Numerical addition is not associative, and to see why, consider `std::float64_t` precision with `a = 1.0`, so that `delta[a] = 2^-52`, and `b = 3/8 * delta[a] = 3 * 2^-55`:

```text
(a + b) + b -> 1.0
a + (b + b) -> 1.0000000000000002
```

Even though both orderings combine the same exactly representable values, they yield different results. This is because `b = 3/8 * delta[a]` is smaller than the rounding threshold, so `a + b` rounds back down to `a`. Combining the two small terms first gives `b + b = 3/4 * delta[a]`, which exceeds the rounding threshold, so the result reaches the next representable value:

```text
a = 1.0        rounding threshold           1.0000000000000002
 |---------------------*---------------------|
                  ^                 ^
    a + 3/8 delta[a]                a + 3/4 delta[a]
         rounds down                rounds up
```

The two expressions for summing `a` and `b` land on opposite sides of the rounding threshold, and therefore yield results that differ by one bit.

### Requirement for point-reflection symmetry

The test problem that led to this hunt was the Orszag-Tang vortex, whose flow is set up to be symmetric under the point reflection `(x, y) -> (-x, -y)`. On a domain with `x, y` in `[-L/2, L/2]`, the dynamics in one corner should be an exact reflection of the dynamics in the opposite corner, and while I found that this was true for most of the domain, it was not true for all of it.

To see what point reflection symmetry requires, consider a `value` computed from `y` evaluated at `x-dx`, `x`, and `x+dx`:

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

While perfect symmetry in a turbulent, non-linear flow is quite an artificial scenario, we are nevertheless free to explore it numerically. This is exactly the scenario that the Orszag-Tang vortex sets up: an initially smooth vortex is evolved into a state filled with tearing-unstable current sheets that spiral symmetrically around the domain centre.

![Current density in the Orszag-Tang vortex at t=0.85, run with 1024^2 cells, alongside its departure from point-reflection symmetry](figures/orszag_tang-ncells=1024-unsymmetric-residual.png)

At every resolution I tested, bit-level symmetry broke once sharp gradients formed, for example in the 1024^2 resolution simulation shown in the figure above. On coarser grids the asymmetry stayed small enough to leave the dynamics largely unaffected, but at production scale the seeds were amplified by the tearing instabilities that the higher resolution resolves. Asymmetry therefore had to be fixed at the source, rather than suppressed by adding dissipation to the scheme, which would degrade its accuracy. Fleischmann, Adami and Adams (2019) argue that asymmetry of this kind is an issue in floating-point arithmetic rather than a property of the scheme. I drew on their paper repeatedly through this investigation, and it is really worth a read!

### Bisecting the physics

To answer whether asymmetry was introduced by the MHD solver, or was already present in the existing hydrodynamic solvers, I ran the Liska-Wendroff implosion problem with both solvers (setting magnetic fields to zero in the MHD run). The implosion only evolves correctly if the solver preserves the problem's symmetry, and both runs did. Unfortunately, though, while the premise was right, I did not appreciate at the time that this test did not exercise the right symmetry: the implosion is centred on a corner of the domain, so the problem is mirror-symmetric about the domain diagonal, `(x, y) -> (y, x)`, rather than point-symmetric about the centre, `(x, y) -> (-x, -y)`.

Later I realised that one of the sources of point reflection asymmetry was in the highest-order reconstruction scheme, which a pure hydrodynamic problem could have exposed. Though, such a problem would need the symmetry `(x, y) -> (-x, -y)`, and a flow with non-monotonic structure, since the limiter only engages where the reconstruction stops being monotone, and that is the branch the defect sat in. The implosion test would have satisfied both criteria if the converging point were shifted from the domain corner to its centre, as would a centred, non-advecting vortex.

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

Quokka adopts a second order Runge-Kutta time integrator, where both stages perform the same sequence of operations. Since the source of asymmetry first acts in the first stage, I disabled the second, which leaves a forward Euler integration that runs the following sequence once per time step:

```text
        operations in a single RK stage:             available schemes:
                                                |
  reconstruct conserved states to cell faces ---* <- PCM, PLM, PPM, PPM-EP
                                                |
                   solve the Riemann problem ---*
                                                |
           reconstruct v and b to cell edges ---* <- PCM, PLM, PPM, PPM-EP
                                                |
 compute the four EMF quadrants at each edge ---* <- 3x schemes
                                                |
     average the EMF quadrants onto the edge ---* <- 2x schemes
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
order 5: extrema-preserving piece-wise parabolic (PPM-EP)
```

changes how many neighbouring cells are used in the calculation, with higher orders producing more accurate estimates (in smooth flows). They achieve this through more arithmetic, but the more neighbours a scheme combines, the harder it becomes to group them in a symmetric way. The lower orders are therefore useful as a control, since they combine so few terms that there is little opportunity for the grouping to break the simulation's symmetry.

The same argument extends to every part of the code that combines values from neighbouring cells. In total, many parts of the code could be the source of the asymmetry, so rather than reading through all of it, I opted to bisect the solver, checking whether `(x, y) -> (-x, -y)` was satisfied after each of these operations. Where an operation broke the symmetry, I dug deeper into it, swapping between schemes where alternatives were available to see which of them were affected.

In my digging, it was useful to build a suite of (temporary) utility functions that allowed me to jump to different parts of the solver and check `(x, y) -> (-x, -y)`. This included:

```cpp
auto rotateIndex(
    const int index,
    const int n_cells,
    const bool is_face
) -> int
{
    return is_face ? (n_cells - index) : (n_cells - 1 - index);
}
```

where `is_face` was necessary, since cell interfaces rotate to a different index:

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

The point reflection symmetry of a field is checked as follows:

```cpp
struct SymmetryResidual
{
    int n_broken_pairs = 0;
    double max_magnitude = 0.0;
};

auto computeSymmetryResidual(
    const amrex::Array4<const amrex::Real> &field,
    const amrex::IntVect &is_face,
    const std::array<int, 3> &n_cells,
    const int sign_r
) -> SymmetryResidual
{
    SymmetryResidual symmetry_residual;
    // a cell-centred axis spans n_cells entries, a face-centred one spans n_cells + 1
    for (int iz = 0; iz < n_cells[2] + is_face[2]; ++iz) {
        for (int iy = 0; iy < n_cells[1] + is_face[1]; ++iy) {
            for (int ix = 0; ix < n_cells[0] + is_face[0]; ++ix) {
                const int ix_r = rotateIndex(ix, n_cells[0], is_face[0] != 0);
                const int iy_r = rotateIndex(iy, n_cells[1], is_face[1] != 0);
                if (ix_r < ix || (ix_r == ix && iy_r < iy)) {
                    continue; // only visit each symmetry pair once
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

where it is important to note that in-plane vector components flip sign under `(x, y) -> (-x, -y)`, while scalars and out-of-plane components remain unchanged:

```cpp
auto computeScalarSymmetryResidual(
    const amrex::Array4<const amrex::Real> &field,
    const amrex::IntVect &is_face,
    const std::array<int, 3> &n_cells
) -> SymmetryResidual
{
    return computeSymmetryResidual(field, is_face, n_cells, +1);
}

auto computeVectorComponentSymmetryResidual(
    const amrex::Array4<const amrex::Real> &field,
    const amrex::IntVect &is_face,
    const std::array<int, 3> &n_cells,
    const quokka::direction dir
) -> SymmetryResidual
{
    const int sign_r = (dir == quokka::direction::z) ? +1 : -1;
    return computeSymmetryResidual(field, is_face, n_cells, sign_r);
}
```

Both are called by a single entry point:

```cpp
struct SymmetricField
{
    amrex::MultiFab field;
    amrex::IntVect is_face;
    std::optional<quokka::direction> component_dir; // empty for a scalar
};

auto checkSymmetricFields(
    const std::vector<SymmetricField> &fields,
    const std::array<int, 3> &n_cells
) -> bool
{
    int n_broken_pairs = 0;
    for (const auto &entry : fields) {
        const amrex::MFIter mfi(entry.field);
        const auto field = entry.field.const_array(mfi);
        if (entry.component_dir.has_value()) {
            n_broken_pairs += computeVectorComponentSymmetryResidual(
                field,
                entry.is_face,
                n_cells,
                *entry.component_dir
            ).n_broken_pairs;
        } else {
            n_broken_pairs += computeScalarSymmetryResidual(
                field,
                entry.is_face,
                n_cells
            ).n_broken_pairs;
        }
    }
    return n_broken_pairs == 0;
}
```

where, in practice, I constructed a state to check by collecting the relevant arrays using:

```cpp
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

auto getComponentDirection(
    const amrex::IntVect &is_face,
    const int icomp
) -> std::optional<quokka::direction>;

void addSymmetricFields(
    std::vector<SymmetricField> &fields_out,
    const amrex::MultiFab &field_in,
    const amrex::Box &domain
)
{
    const amrex::IntVect is_face = field_in.ixType().toIntVect();
    for (int icomp = 0; icomp < field_in.nComp(); ++icomp) {
        fields_out.push_back({
            copyToSingleBox(field_in, icomp, domain),
            is_face,
            getComponentDirection(is_face, icomp)
        });
    }
}
```

Moving the check from one operation to the next was then a matter of collecting different arrays rather than writing another check.

## Restoring point reflection symmetry

The bisection ended up highlighting three sources of symmetry breaking: one in the MHD Riemann solver, one in one of the two EMF averaging schemes, and one in the PPM-EP reconstruction scheme. As I show below, each was mathematically correct, but for the reasons we discussed at the start of this article, produced values at `(x, y)` that differ in the last bit from those at `(-x, -y)`.

To keep the investigation tractable, I first bisected the solver using the lowest order reconstruction scheme (PCM), so that every operation downstream is handed exactly symmetric inputs. The first two sources of asymmetry came from following through with this setup, and the third and final source came from checking the corrected codebase against each of the other reconstruction schemes.

### The Riemann solver

The residual did not appear at every face, which was itself the clue: whatever broke the symmetry could not sit in the arithmetic that every face performs, but in a path that only some of them take. The solver selects one of four regions at each face from the wave speeds, so the next step was to record which region each face had selected, alongside the region selected at its partner.

That localised it in one run. The faces carrying the residual were the ones in the double-star regions, which exist only when the transverse field is non-zero, and where a quantity shared by both sides was evaluated from the left alone:

```cpp
// before: computed from the left state only
tmp = spds[2] * bx + (dstar_L.my * dstar_L.by + dstar_L.mz * dstar_L.bz) / dstar_L.rho;
```

A face and its rotated partner swap left and right, so the two carried different round-off. Evaluating both sides and averaging them removes the asymmetry without changing the value beyond round-off.

The same log then cleared the other branches. Since a face and its partner swap left and right, the regions have to pair up as `(1,4)`, `(2,3)`, `(3,2)` and `(4,1)`, and each region has to be visited before it can be called clean rather than merely untouched. Both held, with the double-star region exercised across 997 pairs, so the residual going to zero was a statement about every branch and not just the ones this flow happened to favour.

### The EMF averaging

Averaging the EMF quadrants onto the edge sits later in the sequence, and that source came out of checking between operations rather than from swapping schemes. The reconstructed states were exactly symmetric, and so were the four EMF quadrants at each edge, but the averaged EMF was not, which left a single function.

```cpp
(emf_LB - emf_LT + emf_RB - emf_RT)        // before
((emf_LB - emf_RT) + (emf_RB - emf_LT))    // after
```

The reflection exchanges the bottom-left quadrant with the top-right, and the bottom-right with the top-left, so the terms combined first were not the terms that rotate onto each other.

### The reconstruction

With both of those fixed, the sequence held its symmetry at first order from end to end, which says nothing about the reconstruction, since at that order it barely computes anything. Turning the order back up is what exposed the third source, in the reconstruction of cell-centred quantities onto the faces. Here swapping schemes was enough on its own: running the order ladder on a smooth vortex rather than on the current sheets keeps the limiters out of the way, so the orders differ in only one code path, and the result separated cleanly, with the lower orders holding the symmetry exactly and only the highest breaking it.

That path computes a weighted sum over three candidate stencils, left to right:

```cpp
q_x = wL * sL_x + wC * sC_x + wR * sR_x;      // before
q_x = (wL * sL_x + wR * sR_x) + wC * sC_x;    // after
```

The reflection exchanges the left and right stencils, so pairing them before the centre turns the difference between a point and its rotated partner into a commutation, which is exact. The second moment and the weight normalisation are the same shape and took the same treatment.

One term in the same function needed something different, because it was not a grouping problem but an ordering one. The left-biased stencil was written outside-in while its right-biased sibling was written centre-out, so the two never matched term for term:

```cpp
sL_x = -2.0 * q[i-1] + 0.5 * q[i-2] + 1.5 * q[i];   // before
sL_x =  1.5 * q[i] - 2.0 * q[i-1] + 0.5 * q[i-2];   // after, matching sR_x term for term
```

![Current density in the Orszag-Tang vortex at t=0.85, run with 1024^2 cells, alongside its departure from point-reflection symmetry](figures/orszag_tang-ncells=8192-symmetric-zoomins.png)

## Further reading

- Fleischmann, N., Adami, S., and Adams, N. A. (2019). Numerical symmetry-preserving techniques for low-dissipation shock-capturing schemes. *Computers and Fluids* 189, 94-107.
