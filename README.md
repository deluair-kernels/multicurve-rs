# multicurve-rs

Calibrate discount, projection and collateral curves together, price a swap, and map its exposure back to native market quotes. The Rust workspace includes a general cash-flow solver and a specialized historical Treasury strip. Both crates forbid unsafe code.

## Run locally

Use stable Rust with rustfmt and Clippy. Fetch locked dependencies once before offline verification. The local checks use Bash, Clang, Ruff, Python 3.11+ with NumPy and SciPy, and R when available. Set `PYTHON` to select an interpreter.

```sh
cargo fetch --locked
cargo build --release --locked
target/release/multicurve-cli fit examples/sofr.json
target/release/multicurve-cli history data/gsw.csv.gz
target/release/multicurve-cli history data/gsw.csv.gz 1 target/panel.bin 4
./scripts/verify.sh
```

`history` accepts plain or gzipped numeric CSV with an increasing Date column and SVENPY01 through SVENPY30 in percent. Extra columns are ignored. Simple quoted cells are accepted. Embedded delimiters and multiline fields are unsupported. Empty, dot, NA, N/A or NaN yields skip a date. Invalid numbers, infinities, duplicate dates and infeasible strips cause CLI errors. Output includes counts, last-date discounts and risk, and batch times in ns. The optional binary file contains 60 little-endian doubles per complete date, 30 annual discounts then 30 derivatives of D(30) per **decimal** par rate. Arguments after the input are runs, output path, workers and panels per batch.

## Empirical results

The [data manifest](data/MANIFEST.md) identifies both snapshots and extraction steps. The [GSW panel](data/gsw.csv.gz) supplies 307,560 Federal Reserve fitted Treasury par yields across 1985–2026. We exclude 463 incomplete dates. Each date uses semiannual payments at half-year intervals, log-linear discount interpolation and an implicit origin of D(0) = 1. The independent comparison column is the published 30Y continuous zero. The gap below is stripped minus published. Rows show the first date, minimum and maximum 10Y minus 2Y slopes, and the last date.

Of 10,252 complete dates, 995 had a 10Y par yield below 2Y. The stripped 30Y continuous zero yield differed from SVENY30 by 0.0297 bp on average in absolute value (maximum 9.6967 bp).

| Date | 2Y par % | 10Y par % | 10Y − 2Y bp | 30Y DF | Zero gap bp |
|---|---:|---:|---:|---:|---:|
| 1985-11-25 | 8.5122 | 9.9044 | 139.22 | 0.0396291 | -0.1159 |
| 2023-07-03 | 4.9898 | 3.9550 | -103.48 | 0.2984181 | 0.0066 |
| 2008-11-03 | 1.2848 | 4.5728 | 328.80 | 0.3180215 | -0.0113 |
| 2026-12-18 | 4.7713 | 5.0447 | 27.34 | 0.1893388 | -0.0009 |

### Full-panel kernel timings

| Engine | Median ms | Time / Rust 1 | Time / Rust 4 | Max absolute difference | Checksum difference |
|---|---:|---:|---:|---:|---:|
| rust-1 | 0.342789 | 1.000× | 2.844× | 0 | 0 |
| rust-4 | 0.120542 | 0.352× | 1.000× | 0 | 0 |
| clang-1 | 0.375563 | 1.096× | 3.116× | 0 | 0 |
| clang-4 | 0.120375 | 0.351× | 0.999× | 0 | 0 |
| R | 8.677125 | 25.313× | 71.984× | 1.066e-14 | 0 |
| numpy | 1.951927 | 5.694× | 16.193× | 1.066e-14 | 0 |

The maximum zero gap occurred on 2011-08-03. Both Rust solvers agree on that date. An annual grid with geometric midpoints need not reconstruct the published continuous fit. The largest absolute par repricing error across the panel was 6.04e-16 in decimal rates.

[Recorded results](benchmarks/results.json) are from one Apple M4, 10 cores, 16 GiB, macOS 27.3.1. Each median is per panel across nine in-process batches of 16 panels after warmup. Times exclude parsing, process and thread startup, and serialization. Native workers process disjoint 128-date blocks with identical padding, using Rust release with native CPU tuning and Clang `-O3 -mcpu=native`. The four-worker clock spans the first worker start to the last finish. NumPy and base R vectorize over dates in one process. Both allocate intermediate arrays during evaluation. Native implementations reuse output buffers.

A ratio above one favors Rust at the indicated worker count. Single-worker Rust beat Clang in this run. Four-worker medians differed by less than 0.2%, with Clang slightly ahead. The 10× target against NumPy required four Rust workers. Results are sensitive to scheduling and cache residency. All 615,120 outputs are compared to single-worker Rust. The checksum sums those values with Python `math.fsum`. Complex-step differentiation checks all 30 buckets every 257th date. These timings cover the Treasury strip and its terminal hedge ladder only. No licensed Bloomberg engine or live dealer book was benchmarked.

Run `./scripts/verify.sh --record` on the benchmark Mac to replace the receipt, then copy its printed tables above and rerun ordinary verification. Ordinary verification runs parity without rewriting the receipt. The older six-maturity annual case remains a separate conformance check against SciPy and C.

### Realized SOFR

[The SOFR example](examples/sofr.json) fits two levels to 16 consecutive overnight intervals from December 1 through December 23, 2026. The split on December 10 is a modeling choice. The final observation supplies the end date only. Each fixing has equal weight, ACT/360 accrual and ACT/365F time. Rates are continuously compounded on that time axis.

| Interval starts | Observations | Fitted level |
|---|---:|---:|
| Dec 1–9 | 7 | 3.994440% |
| Dec 10–22 | 9 | 4.223057% |

The maximum absolute fixing residual was 8.0063 bp. This describes realized fixings. It gives no estimate of meeting probabilities. Regenerate the JSON with `python3 scripts/sofr.py > examples/sofr.json`. Verification compares the levels and full linearized inverse to an independent SciPy and NumPy calculation.

## Build a market

The [integration tests](crates/multicurve-core/tests/engine.rs) exercise the library. The JSON command accepts the same [market types](crates/multicurve-core/src/market.rs) via [Request](crates/multicurve-core/src/input.rs). A minimal one-year deposit and forward-start FRA book looks like this.

```json
{
  "market": {
    "grids": [{"knots": [1, 2], "method": "LogLinear"}],
    "instruments": [
      {"Deposit": {"curve": 0, "period": {"start": 0, "end": 1, "accrual": 1}}},
      {"Deposit": {"curve": 0, "period": {"start": 1, "end": 2, "accrual": 1}}}
    ]
  },
  "target": [0.03, 0.035],
  "initial": [0.02, 0.04],
  "weights": [1, 1],
  "options": {"algorithm": {"LevenbergMarquardt": {"lambda": 0.001}}}
}
```

- **Grids** use zero-based indices. Store integrated forwards (−ln DF) at positive knots, flattened in grid order. `MeetingSteps` uses regime starts beginning at zero and absolute continuous rates. Its final regime persists. Other grids reject extrapolation. Choices include `LogLinear`, natural `LogCubic`, [Hagan–West monotone convex](https://bank.uni-hohenheim.de/uploads/media/Hagan_and_West__2006__-_Interpolation_Methods_for_Curve_Construction.pdf) without positivity clipping, and `{"Tension": 2.0}` for a natural hyperbolic spline with tension per year. Zero tension recovers the cubic.
- **Schedules** come from explicit periods or `dates::Calendar` with supplied holidays, rolls, month-end rules, stubs and payment lags. Select ACT/360, ACT/365F, ACT/ACT ISDA, US 30/360 or 30E/360. `Date::next_imm` finds third Wednesdays. Supply conventions for each SOFR, €STR, SONIA, TONA, SARON, EURIBOR, Term SOFR or BBSW index. Names carry no implicit rules.
- **Floating legs** select independent discount and projection grids. Empty observations telescope through the forward discount ratio. `Calendar::overnight` supports fixings, lookback, shift and lockout. `Average` takes arithmetic fixing averages. `Future` uses one simple forward and `CompoundedFuture` combines known and projected observations. Both quote 100 × (1 − rate − supplied convexity).
- **Basis** is the spread on the first leg. Set exchanges for constant-notional cross-currency swaps with spot-equivalent notionals and the appropriate collateral discount curves. Principal exchanges are at accrual boundaries. FX points are forward minus spot, domestic units per foreign unit.
- **Calibration** accepts decimal rates and native futures or FX prices. JSON null targets drop corresponding instruments. Output `active` maps the surviving quote columns to original indices. Optional positive weights multiply squared errors. Scale unlike units explicitly. `Market::calibrate` requires a square fit. `least_squares` accepts additional quotes. Backtracking Newton or Gauss–Newton and damped LM use dense SVD. Singular values at or below machine epsilon × row count × largest singular value are excluded. The final design must have full column rank. Inspect condition number, leverage, target-minus-model residuals and weighted RSS.
- **Risk** uses the exact inverse quote Jacobian at a regular square solution. `Market::zero_ladder` returns zero sensitivities at any supported maturity. `Market::swap_pv` returns receive-floating PV and gradient. `Fit::buckets` multiplies that gradient by the inverse and signed quote shocks. Use +0.0001 for rates, −0.01 for futures, explicit FX units. At nonzero residuals the weighted pseudoinverse gives Gauss–Newton sensitivity, omitting residual curvature. At interpolation branch changes a unique derivative may fail to exist.
- **Inference** for overidentified fits uses `Fit::covariance` or `standard_errors` with HC0–HC3, CRV1–CRV3, Bartlett HAC or a seeded one-step wild bootstrap. HAC uses input order. Cluster corrections assume identity working covariance after weighting. CRV3 uses the uncentered (G−1)/G correction. Bootstrap draws use independent signs on linearized residual scores. Choose a defensible sampling model before interpreting these errors. Exact strips have no residual degrees of freedom.

Legacy CLI modes remain available. `annual 1 0.03 0.04` fits one annual-pay discount and one projection swap. `steps 1 0.25 0.5 0.02 0.03` fits two consecutive simple forwards. Both take repeat count then paired arrays. `cubic` and `convex` accept knot count, knots, integrated forwards and query times.

The general engine is dense and intended for modest curve systems. Supply exchange calendars, futures convexity, contractual conventions and historical fixings. There is no live feed, resettable FX notional model or guaranteed positive-forward constraint. See the [codebase ledger](docs/CODEBASE_LEDGER.md). MIT licensed.
