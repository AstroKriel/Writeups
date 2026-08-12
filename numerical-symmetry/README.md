---
title: Hunting down sources of bitwise asymmetry
date_created: 2026-08-10
date_updated: 2026-08-10
draft: true
---

Quokka is an astrophysical simulation code that targets flows spanning a wide range of scales and regimes in galaxies. To support this, I have implemented a series of schemes into the code that aim to remain accurate enough to resolve low-Mach, instability-driven dynamics, which is achieved by minimising the amount of dissipation in the solver. The solver, however, needs to remain robust against strong shocks, and therefore dissipation is intentionally introduced only in regions where it is required to stabilise the scheme. The byproduct of minimising dissipation is that numerical artefacts can remain undamped, and therefore need to be cut off at their source.

This is what I encountered: symmetric test problems did not stay symmetric. The departures started small, in some cases no more than the last bit of a floating-point number, seeded by expressions whose evaluation order rounds symmetric inputs to different values. Wherever the flow then developed sharp enough gradients, small differences at the grid scale were amplified by the very instabilities the scheme was built to resolve, until they were large enough to affect the flow. This article documents how I tracked down and fixed these sources of asymmetry, and what diagnostic workflow proved productive.

## Algebraic patterns that introduce bit-level differences

### Representable values and rounding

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
(a + b) + b  ->  1.0
a + (b + b)  ->  1.0000000000000002
```

Even though both orderings combine the same exactly representable values, they yield different results. This is because `b = 3/8 * delta[a]` is smaller than the rounding threshold, so `a + b` rounds back down to `a`. Combining the two small terms first gives `b + b = 3/4 * delta[a]`, which exceeds the rounding threshold, so the result reaches the next representable value:

```text
a = 1.0        rounding threshold           1.0000000000000002
 |---------------------*---------------------|
                  ^               ^
    a + 3/8 delta[a]              a + 3/4 delta[a]
         rounds down              rounds up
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

## Finding the regimes where symmetry breaks

### Where the problem first appeared

While perfect symmetry in a turbulent, non-linear flow is quite an artificial scenario, we are nevertheless free to explore it numerically. This is exactly the scenario that the Orszag-Tang vortex sets up: an initially smooth vortex is evolved into a state filled with tearing-unstable current sheets that spiral symmetrically around the domain centre.

![Current density in the Orszag-Tang vortex at t=0.85, run with 1024^2 cells, alongside its departure from point-reflection symmetry](figures/orszag-tang-asymmetry.png)

At every resolution I tested, bit-level symmetry broke once sharp gradients formed, for example in the 1024^2 resolution simulation shown in the figure above. On coarser grids the asymmetry stayed small enough to leave the dynamics largely unaffected, but at production scale the seeds were amplified by the tearing instabilities that the higher resolution resolves. Asymmetry therefore had to be fixed at the source, rather than suppressed by adding dissipation to the scheme, which would degrade its accuracy. Fleischmann, Adami and Adams (2019) argue that asymmetry of this kind is an issue in floating-point arithmetic rather than a property of the scheme. I drew on their paper repeatedly through this investigation, and it is really worth a read!

### Bisecting the physics

Switching a subsystem off halves the search for free. The next test was a problem with the magnetic field set to zero, so the update followed the pure hydrodynamic path, and the symmetry held exactly.

At the time I had not worked out what the symmetry requires of an expression, so neither limitation of this test was apparent. I ran it with the lowest-order reconstruction, so the high-order path never executed, and the problem's symmetry was a diagonal transpose, which exchanges the sweep directions while leaving the order of terms within each sweep intact. A summation order that breaks under point reflection survives that transpose untouched, so the defect could not have appeared even had the reconstruction been running. What would have found it, cheaply and much earlier, is a pure hydrodynamic problem carrying point-reflection symmetry, run at high order.

### Sweeping with different schemes

The solver carries a tiered set of reconstruction schemes, from the simplest through to the one used in production, so that accuracy can be traded against robustness in controlled steps rather than all at once. A side effect is that the simpler schemes act as a control for the more complex ones: on a symmetric problem all of them should hold the symmetry exactly, since each is a different route to the same answer.

The simpler schemes held to the bit. The most complex did not. That narrowed the search to whatever it does that the others do not, with nothing instrumented and nothing written.

### Studying the problematic regime directly

Rather than waiting for the flow to produce steep gradients, the last test builds them into the initial condition: two current sheets, each depending only on the coordinate it is not aligned with, with uniform density and pressure.

```text
b_x[x, y] = b_value * tanh[sin[2*pi*y] / delta]
b_y[x, y] = b_value * tanh[sin[2*pi*x] / delta]
v_x[x, y] = v_value * tanh[sin[2*pi*y] / delta]
v_y[x, y] = v_value * tanh[sin[2*pi*x] / delta]
```

Every term is odd under the point reflection, so the initial condition carries the symmetry exactly. Each field component depends only on the orthogonal coordinate, so the field is divergence-free by construction. I chose to set the sheet width `delta = 1e-6`, which is small enough that steep gradients form at the low resolution I could run on my local machine.

## Bisecting the solver

## What I fixed

## Further reading

- Fleischmann, N., Adami, S., and Adams, N. A. (2019). Numerical symmetry-preserving techniques for low-dissipation shock-capturing schemes. *Computers and Fluids* 189, 94-107.
