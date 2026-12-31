# multicurve-rs

Calibrate discount, projection and collateral curves together and map swap PV risk back to the input quotes. The Rust workspace uses only the standard library. Both crates forbid unsafe code.

## Quickstart

Use stable Rust with Clippy and rustfmt. The verification script also uses Clang and uv with Python 3.11+, NumPy, SciPy and Ruff.

```sh
cargo test --release --offline
cargo run --release -p multicurve-cli -- annual 1 0.03 0.04
cargo run --release -p multicurve-cli -- steps 1 0.25 0.5 0.02 0.03
bash scripts/verify.sh
```

These examples are mathematical inputs. For `annual`, pass a repeat count, then N annual-pay OIS par rates for maturities 1 through N, then N annual-pay term swap par rates. Each coupon accrues one year. With one maturity the exact integrated forwards are `ln(1.03)` and `ln(1.04)`. For `steps`, pass a repeat count, N regime end times in years and N simple forward rates over consecutive intervals starting at zero. Both return JSON with fitted parameters, inverse Jacobian, iteration count, maximum absolute quote residual and total elapsed nanoseconds after warmup.

For `cubic` or `convex`, pass N, N knot times, N integrated forwards and one or more query times. Output is a JSON array of discount factors.

## Build a market

The [integration tests](crates/multicurve-core/tests/engine.rs) contain executable examples for calibration, schedules and hedging.

1. Add a `Grid` per curve in `Market.grids`. Indices identify curves. For example, use separate grids for €STR discounting and EURIBOR 3M and 6M projection. Supply the appropriate conventions and fixings for SOFR, SONIA, TONA or TIBOR legs. Index names carry no implicit conventions.
2. Generate coupons with `dates::Calendar::schedule` or supply explicit periods and payment times. The calendar uses Saturday and Sunday plus your holiday set. Choose forward or backward generation, month-end anchoring, business-day rolls and payment lag. Use `Date::next_imm` for monthly or quarterly third Wednesdays. The time axis is ACT/365F. Accruals support ACT/360, ACT/365F, ACT/ACT ISDA, 30E/360 and US 30/360.
3. Set each floating leg's discount and projection indices independently. Empty observations use the forward discount ratio, including telescoping OIS. Use `Calendar::overnight` for daily compounding with lookback, observation shift, lockout and historical fixings. Use `Average` for arithmetic fixing averages across meetings. Use `Deposit` for simple deposits or forward-start FRA rates. Futures use 100 minus 100 times the convexity-adjusted rate.
4. Supply one instrument per unknown to `Market::calibrate`. Flatten parameters in grid order. Standard grids store negative log discount factors with an implicit origin. Meeting grids start at zero and store absolute continuously compounded regime rates. Use Newton with backtracking or damped Levenberg–Marquardt. Both solve by orthogonal rotations and require a nonsingular final Jacobian.
5. Call `Market::swap_pv` for a receive-floating swap's PV and gradient. Pass the gradient and signed shocks to `Fit::buckets`. For model quotes Q and parameters x the inverse is dx/dQ = (dQ/dx)⁻¹. Each bucket is the PV gradient times that column times its shock. A +1 bp rate move is +0.0001 for decimal rates and −0.01 for futures prices. Supply FX shocks in outright price units.

FX points equal forward minus spot in domestic units per foreign unit. For constant-notional cross-currency swaps, use spot-equivalent notionals and a foreign discount curve under the chosen collateral agreement. Basis spreads accrue on the first leg. Principal exchanges occur at the accrual boundaries.

## Same-host measurements

[Recorded results](benchmarks/results.json) on Apple M5 Max, Darwin arm64. Median microseconds per calibration including inverse Jacobian, seven batches of 300 warm fits per engine. Process startup, input creation and JSON output are excluded.

| Engine | µs per fit |
| --- | ---: |
| rust | 33.465 |
| scipy | 112.845 |
| clang | 1.840 |

[Python driver](benchmarks/parity.py) derives quotes from two quadratic integrated forward functions. Each system has six annual OIS and six annual term swaps. Rust uses a general cash-flow engine with reverse accumulation for log-linear swaps. SciPy uses a vectorized analytic Jacobian, HYBR and a dense solve. [Clang -O3](benchmarks/reference.c) uses fixed-size arrays, cumulative derivatives and pivoted elimination specialized to this workload. The specialized C implementation is fastest. The comparison covers one schedule shape and one host. No live market feed or commercial engine was used.

Verification checks all parameters, repriced quotes, the full inverse and both interpolators. It leaves the receipt unchanged. To remeasure after verification, run `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --with scipy python benchmarks/parity.py --record` and refresh the table from the new medians.

## Boundaries

- Natural cubic interpolation acts on log discounts. [Hagan and West (2006)](https://bank.uni-hohenheim.de/uploads/media/Hagan_and_West__2006__-_Interpolation_Methods_for_Curve_Construction.pdf) monotone convex interpolation integrates piecewise forward corrections without positive-rate clipping. Neither guarantees positive forwards. Standard grids reject extrapolation. The last meeting regime persists.
- Gradients are analytic within the selected interpolation branch. At a branch change a unique derivative may fail to exist. Risk is first order. The solver uses native quote units, a dense square system and no statistical weighting.
- Supply market holidays, meeting dates, fixing histories, futures convexity and contractual overrides. No live calendar service, FX reset notionals, option model or probabilities of policy decisions are included. Validate conventions and risk against your own book before trading.

MIT licensed. See the [codebase ledger](docs/CODEBASE_LEDGER.md).
