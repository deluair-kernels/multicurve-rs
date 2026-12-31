# Codebase ledger

## 2026-12-30 | Empirical calibration and risk

The starting revision used a six-year generated annual pair for timing, compared a general Rust solve to a fixed-size C implementation, required a square unweighted system, and had no market file input. Temporary vectors accumulated every coupon. The old receipt was from a different host. These cases survive as correctness checks in [parity.py](../benchmarks/parity.py).

| Component | Implementation and local evidence |
|---|---|
| [Input](../crates/multicurve-core/src/input.rs) | JSON market, optional weights and nullable targets. The SOFR export is byte-compared on every verification. SciPy solves separate first-order conditions. |
| [Dates](../crates/multicurve-core/src/dates.rs) and [market](../crates/multicurve-core/src/market.rs) | Explicit schedules, fixings and observation weights, mixed accrued and projected futures, independent collateral and forward curves. Compensated accumulators replace per-leg flow vectors. Reverse log-linear swap gradients coexist with forward-mode derivatives. |
| [Interpolation](../crates/multicurve-core/src/curve.rs) | Natural tension spline solves a tridiagonal curvature system. Small-argument series and scaled exponential ratios protect the limiting cases. Tests check a hand solution, cubic and linear limits, and gradients. SciPy checks cubic interpolation and integrates the Hagan–West forward corrections. |
| [Solver](../crates/multicurve-core/src/solve.rs) | Weighted SVD steps and damped singular-value filter. The final undamped factorization determines identification, quote mapping and leverage. Exact IFT is checked against bump-and-reprice. |
| [Inference](../crates/multicurve-core/src/inference.rs) | Weighted linearized covariance, within-cluster leverage adjustments, Bartlett lag sums and one-step wild bootstrap. Four observations with a common deposit model give hand-computable sandwich checks. Singular cluster corrections fail explicitly. |
| [Historical kernel](../crates/multicurve-core/src/history.rs) | For previous root p, cumulative semiannual DF sum A and half coupon c, solve (1+c)y² + cpy + cA = 1 for the positive root. Store y² and update A by y(p+y). Reverse the two state updates for the complete terminal ladder. No heap allocation in the block kernel. Validate feasibility on row access. |
| [Cross-checks](../crates/multicurve-core/tests/engine.rs) | General SVD calibration matches the direct strip including every terminal derivative at both sample endpoints and the largest published zero discrepancy. Other tests cover negative rates, dates, shifted observations, singularity, payment schedules, FX points and XCCY stripping. |
| [Measurement](../benchmarks/history.py) | Nine batches on Apple M4. Rust scoped threads and C pthreads each run at one and four workers. NumPy and R operate on vectors of dates. Input and output serialization are outside clocks. The [receipt](../benchmarks/results.json) stores raw batch ns, median panel ms, host, versions, input digests, checksum and maximum errors. |

Dependencies are locked. Serde handles book input, flate2 handles gzip, and nalgebra supplies dense SVD and symmetric eigensolvers. Both workspace crates forbid unsafe Rust. [Local verification](../scripts/verify.sh) runs offline after Cargo dependencies are fetched. No hosted workflows are used.

The [manifest](../data/MANIFEST.md) records exact data provenance. Treasury fitted par yields are a public stripping workload. Realized SOFR levels exercise the general fit. Dealer OIS, term and XCCY quotes were unavailable. The benchmark does not measure simultaneous dealer calibration, network latency or any licensed platform. Calibration conventions and hedges need separate validation against the intended portfolio.
