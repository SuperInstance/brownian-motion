# brownian-motion

**Wiener process and geometric Brownian motion paths, plus the two path
analytics that check them: quadratic variation and maximum drawdown.**
A small Rust crate for Monte Carlo work where the process is Brownian —
option-pricing dynamics, diffusion, process noise — and where you want the
discretization stated exactly rather than hidden.

```toml
[dependencies]
brownian-motion = "0.1"
```

## The mathematics

**Standard Wiener process.** W(t) is defined by three axioms: W(0) = 0;
increments W(t) − W(s) ~ N(0, t − s) for t > s; increments over disjoint
intervals are independent. It follows that Cov(W(s), W(t)) = min(s, t).
Simulation is exact at the grid points, not an approximation of them: each
increment is ΔW = Z·√Δt with Z ~ N(0, 1), so Var(ΔW) = Δt by construction.
Standard normals come from the Box–Muller transform,
Z = √(−2 ln U₁)·cos(2πU₂) for independent U₁, U₂ ~ Uniform(0, 1)
(the implementation draws U₁ from (0, 1] so the logarithm stays finite).
Uniforms come from the `rand` crate's thread-local generator — see
Limitations for what that means for reproducibility.

**Geometric Brownian motion.** GBM is the Itô SDE
dS = μS dt + σS dW, the Black–Scholes price dynamics. This crate steps it
with the *exact* solution of that SDE over each interval,

```text
S(t+Δt) = S(t) · exp( (μ − σ²/2)·Δt + σ·ΔW )
```

which is sometimes called log-Euler. It is not Euler–Maruyama
(S·(1 + μΔt + σΔW)): the exact step keeps prices strictly positive at any
Δt and has no discretization bias in the grid-point distribution, at the
cost of assuming μ and σ are constant over the step. The −σ²/2 term is the
Itô correction (Itô's lemma applied to ln S): it is what makes
E[S(T)] = S₀·e^(μT) while the median path grows at μ − σ²/2. Confusing the
two rates is the classic GBM bug; the numbers below pin both.

**Quadratic variation.** For a sampled path,
\[W\]_T = Σ (W(tᵢ) − W(tᵢ₋₁))². For true Brownian motion \[W\]_T → T almost
surely as the mesh refines — the property that separates Brownian paths
from differentiable ones (whose quadratic variation is 0) and the practical
check that a simulated path has the right variance scale: simulate W to
T = 1 on a fine grid and \[W\] should land near 1, not near 0 or 100.

**Maximum drawdown.** MDD = max over t of (peak(t) − S(t))/peak(t), the
worst peak-to-trough fractional decline, computed in one O(n) pass.

## Worked example

Deterministic analytics first — these numbers are exact:

```rust
use brownian_motion::{max_drawdown, quadratic_variation};

// Increments 1, 1, 1: quadratic variation 1² + 1² + 1² = 3.
assert_eq!(quadratic_variation(&[0.0, 1.0, 2.0, 3.0]), 3.0);
// Peak 120, trough 90: drawdown (120 − 90)/120 = 0.25.
assert_eq!(max_drawdown(&[100.0, 120.0, 90.0, 110.0]), 0.25);
```

Then simulation. `path(n)` returns n + 1 points including the start:

```rust
use brownian_motion::{BrownianMotion, GeometricBrownianMotion};

let bm = BrownianMotion::new(0.01); // Δt = 0.01
let path = bm.path(1000);           // 1001 points, W(0) = 0 … W(10)
assert_eq!(path.len(), 1001);
assert_eq!(path[0], 0.0);
// Quadratic variation over T = 10 should be near 10 (sampling noise only).
let qv = brownian_motion::quadratic_variation(&path);
assert!((qv - 10.0).abs() < 1.5);

// GBM: μ = 5%, σ = 20%, daily steps for one year.
let gbm = GeometricBrownianMotion::new(0.05, 0.2, 1.0 / 252.0);
let prices = gbm.path(100.0, 252);  // 253 points
assert_eq!(prices.len(), 253);
assert!(prices.iter().all(|&p| p > 0.0));
```

For those GBM parameters the theory says E[S(1)] = 100·e^0.05 ≈ 105.13
while the median terminal price is 100·e^(0.05 − 0.02) ≈ 103.05; a Monte
Carlo average over many paths should approach the first number, and half
the paths should end below the second. That pair is the cheapest possible
test that the Itô correction is present and correctly signed — a missing
exp() or a dropped −σ²/2 moves both numbers visibly (and did, in this
crate's history: 0.1.1 fixed a GBM step that collapsed prices toward 0,
with a regression test).

## API guide

| Item | Meaning |
|---|---|
| `BrownianMotion::new(dt)` | Wiener simulator with step Δt (panics if Δt ≤ 0) |
| `.increment()` | one ΔW ~ N(0, Δt) sample |
| `.path(n)` | n + 1 cumulative points starting at 0 |
| `GeometricBrownianMotion::new(mu, sigma, dt)` | GBM with drift μ, volatility σ (panics if σ ≤ 0 or Δt ≤ 0) |
| `.path(s0, n)` | n + 1 prices starting at s0, exact log-Euler steps |
| `quadratic_variation(&[f64])` | Σ of squared increments; 0 for fewer than 2 points |
| `max_drawdown(&[f64])` | worst peak-to-trough fraction; 0 for empty/flat input |

Complexity is O(n) time and O(n) space for paths, O(1) extra space for the
analytics. The crate also exports `fnv1a64`/`canary_holds`, a fleet-wide
FNV-1a digest canary shared across SuperInstance substrates; it is
unrelated to the stochastic processes and safe to ignore.

## Limitations

- **Not seedable.** Randomness comes from `rand`'s thread-local generator;
  there is no seed parameter, so paths are not reproducible run-to-run.
  Tests here therefore assert distributional facts (lengths, positivity,
  quadratic-variation scale), not exact paths. If you need reproducible
  streams, this crate is the wrong tool until a seeded constructor exists.
- **One dependency:** `rand` 0.8. Everything else is `std` only; there is
  no `no_std` support.
- **Constant coefficients.** μ, σ, and Δt are fixed per simulator; no
  time-varying drift/volatility, no jumps, no correlated multi-asset paths,
  no Brownian bridge or antithetic variates.
- **Panics on invalid parameters** (Δt ≤ 0, σ ≤ 0) rather than returning
  `Result` — these are treated as programming errors. NaN parameters are
  not checked and will propagate into paths.
- `max_drawdown` assumes prices are nonnegative; it tracks the running peak
  from 0, so an all-negative input reports 0 rather than a meaningful
  drawdown.

## References

- Wiener, N. (1923). Differential-space. *Journal of Mathematics and
  Physics* 2(1–4), 131–174.
- Box, G. E. P. & Muller, M. E. (1958). A note on the generation of random
  normal deviates. *Annals of Mathematical Statistics* 29(2), 610–611.
- Itô, K. (1944). Stochastic integral. *Proc. Imperial Academy, Tokyo*
  20, 519–524.
- Black, F. & Scholes, M. (1973). The pricing of options and corporate
  liabilities. *Journal of Political Economy* 81(3), 637–654.
- Kloeden, P. E. & Platen, E. (1992). *Numerical Solution of Stochastic
  Differential Equations.* Springer. (Exact GBM stepping vs. Euler–Maruyama.)
- Glasserman, P. (2003). *Monte Carlo Methods in Financial Engineering.*
  Springer.

## Related

- [conservation-core](https://github.com/SuperInstance/conservation-core) —
  diffusion as one reading of a conserved budget; the deterministic
  counterpart of the random walk here.
- [which-way](https://github.com/SuperInstance/which-way) — randomized
  estimation that holds through drift and noise, when the noise is the
  adversary rather than the model.

MIT.
