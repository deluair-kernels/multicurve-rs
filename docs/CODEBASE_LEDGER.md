# Codebase ledger

## 2026-12-30 | Initial implementation

- VERIFIED locally with release tests. The core owns dates, curve construction, market pricing and coupled solving. The CLI uses the core. Cargo.lock lists only these two packages.
- VERIFIED by identities and centered recalibration. Curve parameters are integrated forwards except absolute meeting rates. Quote rows follow instrument order. Inverse rows follow flattened parameters. The risk test bumps every market quote and refits both curves for a receive-floating swap.
- VERIFIED by cross-engine checks in [parity.py](../benchmarks/parity.py). The [receipt](../benchmarks/results.json) records UTC time, raw batch timings, median conversions and maximum absolute errors. SciPy supplies a separate spline and forward quadrature reference. No R or Stata executable was found on the benchmark host.
- VERIFIED against the interpolation method in [Hagan and West, Interpolation Methods for Curve Construction](https://bank.uni-hohenheim.de/uploads/media/Hagan_and_West__2006__-_Interpolation_Methods_for_Curve_Construction.pdf). The implementation omits optional positivity constraints to allow negative rates.
- Intentional boundaries include caller-maintained holidays and market conventions, constant-notional exchanges and square systems. Forward-mode differentiation covers general instruments. Log-linear swaps with telescoped coupons use reverse accumulation.
- COULD NOT CONFIRM parity against licensed dealer systems or live fixings. No such data was supplied. The conformance cases are analytical.
- Release builds retain symbols because the local macOS rust-objcopy could not load LLVM during optional stripping. The receipt uses the retained-symbol profile.
