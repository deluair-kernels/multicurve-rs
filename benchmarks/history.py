"""Same-host in-process GSW benchmark. Run via scripts/verify.sh [--record]."""

import csv
import datetime
import gzip
import hashlib
import json
import math
import platform
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy


def run(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def strip(q):
    roots = np.ones((31, q.shape[1]))
    output = np.empty((60, q.shape[1]))
    ann = np.zeros(q.shape[1])
    for i, c in enumerate(q):
        p = roots[i]
        b = 0.5 * c * p
        v = 1 - c * ann
        y = v / (np.sqrt((1 + c) * v + b * b) + b)
        ann += y * (p + y)
        output[i] = y * y
        output[i + 30] = ann
        roots[i + 1] = y
    dy = 2 * roots[-1]
    da = np.zeros_like(dy)
    for i in reversed(range(30)):
        y = roots[i + 1]
        c = q[i]
        slope = 2 * y + roots[i]
        adj = (da * slope + dy) / (c * slope + 2 * y)
        output[i + 30] *= -0.5 * adj
        da -= c * adj
        dy = y * da
    return output.T


path = Path("data/gsw.csv.gz")
receipt = Path("benchmarks/results.json")
record = sys.argv[1:] == ["--record"]
runs = 9 if record else 1
batch = 16 if record else 1
digest = hashlib.sha256(path.read_bytes()).hexdigest()
assert digest == "3fc29a87e0c28578781c408db58c7a3a617b027d3513ff8ac60d06d167e1c711"
with gzip.open(path, "rt") as src:
    rows = list(csv.reader(src))[1:]
complete = [row for row in rows if "NA" not in row]
q = np.array([row[1:31] for row in complete], dtype="<f8") / 200
n = len(q)
assert (len(rows), n) == (10715, 10252)
q.tofile("target/input.bin")
times = {}
outputs = {}
for threads in (1, 4):
    key = f"rust-{threads}"
    dst = f"target/{key}.bin"
    rust = json.loads(
        run(
            "target/release/multicurve-cli",
            "history",
            path,
            str(runs),
            dst,
            str(threads),
            str(batch),
        )
    )
    assert (rust["dates"], rust["skipped"]) == (n, len(rows) - n)
    times[key] = rust["ns"]
    outputs[key] = np.fromfile(dst, "<f8").reshape(n, 60)
for key, cmd, args in [
    ("clang-1", ["target/history"], ["1"]),
    ("clang-4", ["target/history"], ["4"]),
    ("R", ["Rscript", "--vanilla", "benchmarks/history.R"], []),
]:
    if key == "R" and not shutil.which("Rscript"):
        continue
    dst = f"target/{key}.bin"
    times[key] = list(
        map(
            int,
            run(
                *cmd, str(n), str(runs), "target/input.bin", dst, *args, str(batch)
            ).split(),
        )
    )
    outputs[key] = np.fromfile(dst, "<f8").reshape(n, 60)
cols = np.ascontiguousarray(q.T)
times["numpy"] = []
fit = strip(cols)
for _ in range(runs):
    start = time.perf_counter_ns()
    for _ in range(batch):
        fit = strip(cols)
    times["numpy"].append(time.perf_counter_ns() - start)
outputs["numpy"] = fit

# Independent par repricing, plus complex-step checks of every risk bucket.
base = outputs["rust-1"]
d = base[:, :30]
prior = np.column_stack([np.ones(n), d[:, :-1]])
repriced = (1 - d) / np.cumsum(d + np.sqrt(d * prior), axis=1)
par_error = float(np.max(abs(2 * (repriced - q))))
probe = cols[:, ::257].astype(complex)


def terminal(q):
    p = 1
    a = 0
    for c in q:
        b = c * p / 2
        prev = p
        p = (np.sqrt(b * b + (1 + c) * (1 - c * a)) - b) / (1 + c)
        a += p * (prev + p)
    return p * p


def check_risk(i):
    shocked = probe.copy()
    shocked[i] += 0.5e-20j
    return np.max(abs(terminal(shocked).imag / 1e-20 - base[::257, 30 + i]))


risk_error = float(max(map(check_risk, range(30))))
assert max(risk_error, par_error) <= 1e-10, (risk_error, par_error)
checks = {key: math.fsum(a.ravel()) for key, a in outputs.items()}
engines = {}
for key, a in outputs.items():
    diff = np.abs(a - base)
    err = float(diff.max())
    delta = abs(checks[key] - checks["rust-1"])
    assert np.isfinite(a).all() and max(err, delta) <= 1e-10, (key, err, delta)
    assert len(times[key]) == runs and min(times[key]) > 0
    engines[key] = dict(
        samples_ns=times[key],
        median_ms=statistics.median(times[key]) / batch / 1e6,
        vs_four=statistics.median(times[key]) / statistics.median(times["rust-4"]),
        speedup=statistics.median(times[key]) / statistics.median(times["rust-1"]),
        checksum=checks[key],
        checksum_diff=delta,
        max_abs=err,
        df_max_abs=float(diff[:, :30].max()),
        risk_max_abs=float(diff[:, 30:].max()),
    )
spread = 20000 * (q[:, 9] - q[:, 1])
error = (
    -np.log(d[:, -1]) / 30 * 10000 - np.array([float(r[-1]) for r in complete]) * 100
)
observations = []
for i in [0, int(spread.argmin()), int(spread.argmax()), n - 1]:
    observations.append(
        dict(
            date=complete[i][0],
            par2_pct=q[i, 1] * 200,
            par10_pct=q[i, 9] * 200,
            slope_bp=spread[i],
            df30=d[i, -1],
            zero_gap_bp=error[i],
        )
    )
stats = dict(
    dates=n,
    quotes=q.size,
    skipped=len(rows) - n,
    first=complete[0][0],
    last=complete[-1][0],
    inverted=int((spread < 0).sum()),
    zero_mae_bp=float(np.mean(abs(error))),
    zero_max_date=complete[int(np.argmax(abs(error)))][0],
    zero_max_bp=float(np.max(abs(error))),
    examples=observations,
)
print("dates, skipped, par quotes", n, len(rows) - n, q.size)
print("max par and complex-step errors", par_error, risk_error)
print(
    {
        k: (v["median_ms"], v["speedup"], v["max_abs"], v["checksum_diff"])
        for k, v in engines.items()
    }
)


def report(data):
    s = data["statistics"]
    lines = [
        f"Of {s['dates']:,} complete dates, {s['inverted']:,} had a 10Y par yield below 2Y. The stripped 30Y continuous zero yield differed from SVENY30 by {s['zero_mae_bp']:.4f} bp on average in absolute value (maximum {s['zero_max_bp']:.4f} bp).",
        "",
        "| Date | 2Y par % | 10Y par % | 10Y − 2Y bp | 30Y DF | Zero gap bp |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for v in s["examples"]:
        lines.append(
            "| {date} | {par2_pct:.4f} | {par10_pct:.4f} | {slope_bp:.2f} | {df30:.7f} | {zero_gap_bp:.4f} |".format(
                **v
            )
        )
    lines.extend(
        [
            "",
            "### Full-panel kernel timings",
            "",
            "| Engine | Median ms | Time / Rust 1 | Time / Rust 4 | Max absolute difference | Checksum difference |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for k, v in data["engines"].items():
        lines.append(
            f"| {k} | {v['median_ms']:.6f} | {v['speedup']:.3f}× | {v['vs_four']:.3f}× | {v['max_abs']:.4g} | {v['checksum_diff']:.4g} |"
        )
    return "\n".join(lines)


if record:
    data = dict(
        utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        host=dict(
            os=platform.platform(),
            cpu=run("sysctl", "-n", "machdep.cpu.brand_string"),
            cores=int(run("sysctl", "-n", "hw.physicalcpu")),
            ram_bytes=int(run("sysctl", "-n", "hw.memsize")),
        ),
        versions=dict(
            rust=run("rustc", "-V"),
            clang=run("clang", "--version").splitlines()[0],
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            R=run("Rscript", "--version") if "R" in engines else None,
        ),
        flags=dict(rust="--release -C target-cpu=native", clang="-O3 -mcpu=native"),
        file=str(path),
        batch=batch,
        sha256=digest,
        sofr_sha256=hashlib.sha256(
            Path("data/fred_h15_sofr_regimes.csv").read_bytes()
        ).hexdigest(),
        statistics=stats,
        workload="30 annual DFs and dDF30/dpar for each date, semiannual log-linear, 1 and 4 native workers, vectorized NumPy and R, one warmup, no I/O",
        checksum="math.fsum of all date-major discounts and derivatives",
        par_max_abs=par_error,
        complex_step_max_abs=risk_error,
        engines=engines,
    )
    receipt.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(report(data))
else:
    data = json.loads(receipt.read_text())
    assert (
        data["sha256"] == digest and data["statistics"]["inverted"] == stats["inverted"]
    )
    assert (
        data["batch"] == 16
        and {"rust-1", "rust-4", "clang-1", "clang-4", "numpy"}
        <= data["engines"].keys()
    )
    assert (
        data["sofr_sha256"]
        == hashlib.sha256(
            Path("data/fred_h15_sofr_regimes.csv").read_bytes()
        ).hexdigest()
    )
    assert max(data["complex_step_max_abs"], data["par_max_abs"]) <= 1e-10
    assert report(data) == report(dict(statistics=stats, engines=data["engines"]))
    for key, v in data["engines"].items():
        t = v["samples_ns"]
        assert v["vs_four"] == statistics.median(t) / statistics.median(
            data["engines"]["rust-4"]["samples_ns"]
        )
        assert (
            len(t) == 9 and statistics.median(t) / data["batch"] / 1e6 == v["median_ms"]
        )
        assert v["speedup"] == statistics.median(t) / statistics.median(
            data["engines"]["rust-1"]["samples_ns"]
        )
        assert (
            max(v["max_abs"], v["checksum_diff"], abs(v["checksum"] - checks["rust-1"]))
            <= 1e-10
        )
    assert report(data) in Path("README.md").read_text(), "README benchmark drift"
