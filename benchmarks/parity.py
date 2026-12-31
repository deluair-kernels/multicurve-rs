"""Run from the workspace root. Only --record replaces the benchmark receipt."""

import datetime
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.linalg import solve
from scipy.optimize import root

record = sys.argv[1:] == ["--record"]
n = 6
t = np.arange(1.0, n + 1)
# Exact test functions I_d(t)=.025t+.001t^2 and I_p(t)=I_d(t)+.005t+.0002t^2.
exact = np.stack([0.025 * t + 0.001 * t * t, 0.030 * t + 0.0012 * t * t])
discount = np.exp(-exact[0])
q = np.concatenate(
    [
        (1 - discount) / discount.cumsum(),
        (discount * np.expm1(np.diff(exact[1], prepend=0))).cumsum()
        / discount.cumsum(),
    ]
)
x0 = np.tile(0.02 * t, 2)
identity = np.eye(2 * n)
delta = np.diff(identity.reshape(2, n, 2 * n), axis=1, prepend=np.zeros((2, 1, 2 * n)))


def model(x):
    d = np.exp(-x[:n])
    g = np.expm1(np.diff(x.reshape(2, n), axis=1, prepend=0))
    den = d.cumsum()
    rates = (g * d).cumsum(axis=1) / den
    dnum = (
        d[:, None] * ((1 + g[:, :, None]) * delta - g[:, :, None] * identity[:n])
    ).cumsum(axis=1)
    dden = -(d[:, None] * identity[:n]).cumsum(axis=0)
    jac = (dnum - rates[:, :, None] * dden) / den[:, None]
    return rates.ravel() - q, jac.reshape(2 * n, 2 * n)


def python_fit():
    res = root(model, x0, jac=True, method="hybr", tol=1e-12)
    if not res.success:
        raise RuntimeError(res.message)
    r, j = model(res.x)
    return res.x, solve(j, identity), np.max(np.abs(r))


def run(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def measure(name, reps):
    if name == "scipy":
        python_fit()
        start = time.perf_counter_ns()
        for _ in range(reps):
            p, inv, _ = python_fit()
        ns = time.perf_counter_ns() - start
    else:
        cmd = (
            ["target/ref"]
            if name == "clang"
            else ["target/release/multicurve-cli", "annual"]
        )
        data = json.loads(run(*cmd, str(reps), *map(str, q)))
        p, inv, ns = np.array(data["parameters"]), np.array(data["inverse"]), data["ns"]
    residual, _ = model(p)
    errors = [
        float(np.max(abs(p - exact.ravel()))),
        float(np.max(abs(residual))),
        float(np.max(abs(inv - reference))),
    ]
    if not np.all(np.array(errors) < [1e-11, 1e-12, 1e-9]):
        raise ArithmeticError((name, errors))
    return ns / reps, errors


reference = np.linalg.inv(model(exact.ravel())[1])
receipt = Path("benchmarks/results.json")
reps = 300 if record else 1
engines = ["rust", "scipy", "clang"]
samples = {k: [] for k in engines}
errors = {}
for i in range(7 if record else 1):
    for key in engines[i % 3 :] + engines[: i % 3]:
        elapsed, errors[key] = measure(key, reps)
        samples[key].append(elapsed)
print("max abs errors [parameter, quote, inverse]", errors)
if record:
    data = dict(
        utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        os=platform.system(),
        arch=platform.machine(),
        python=platform.python_version(),
        rust=run("rustc", "--version"),
        clang=run("clang", "--version").splitlines()[0],
        scipy=scipy.__version__,
        numpy=np.__version__,
        repeats_per_sample=reps,
        quotes=q.tolist(),
        max_abs_errors_parameter_quote_inverse=errors,
        ns_per_fit=samples,
        median_us={k: statistics.median(v) / 1000 for k, v in samples.items()},
    )
    if os.getenv("BENCH_CPU"):
        data["cpu"] = os.environ["BENCH_CPU"]
    receipt.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(data["median_us"])
else:
    data = json.loads(receipt.read_text())
    np.testing.assert_allclose(q, data["quotes"], atol=1e-15, rtol=0)
    for k in engines:
        v = statistics.median(data["ns_per_fit"][k]) / 1000
        if (
            v != data["median_us"][k]
            or f"| {k} | {v:.3f} |" not in Path("README.md").read_text()
        ):
            raise ValueError("benchmark table drift")

# Independent checks against natural splines and quadrature of piecewise forwards.


def convex_discount(knots, y, at):
    h = np.diff(knots)
    avg = np.diff(y) / h
    inner = (h[1:] * avg[:-1] + h[:-1] * avg[1:]) / (h[:-1] + h[1:])
    f = np.r_[1.5 * avg[0] - 0.5 * inner[0], inner, 1.5 * avg[-1] - 0.5 * inner[-1]]
    i = np.searchsorted(knots[1:], at)
    a, b = f[i : i + 2] - avg[i]
    split = []
    if a * b > 0:
        e = b / (a + b)
        mid = -a * e
        split = [e]
    elif abs(b) > 2 * abs(a):
        e = 1 + 3 * a / (b - a)
        split = [e]
    elif abs(a) > 2 * abs(b):
        e = 3 * b / (b - a)
        split = [e]

    def forward(x):
        if a * b > 0:
            return mid + (
                (a - mid) * (1 - x / e) ** 2
                if x < e
                else (b - mid) * ((x - e) / (1 - e)) ** 2
            )
        if abs(b) > 2 * abs(a):
            return a + (b - a) * (max(0, x - e) / (1 - e)) ** 2
        if abs(a) > 2 * abs(b):
            return b + (a - b) * (max(0, e - x) / e) ** 2
        return a - (4 * a + 2 * b) * x + 3 * (a + b) * x * x

    z = (at - knots[i]) / h[i]
    area = quad(forward, 0, z, points=split)[0]
    return np.exp(-y[i] - h[i] * (avg[i] * z + area))


knots = np.array([0.0, 0.4, 1.0, 2.0, 3.0, 5.0])
times = np.linspace(0, 5, 101)
for values in [
    [0, 0.01, 0.032, 0.048, 0.11, 0.18],
    [0, 0.004, 0.016, 0.039, 0.095, 0.105],
]:
    for mode in ["cubic", "convex"]:
        actual = json.loads(
            run(
                "target/release/multicurve-cli",
                mode,
                "5",
                *map(str, [*knots[1:], *values[1:], *times]),
            )
        )
        expected = (
            np.exp(-CubicSpline(knots, values, bc_type="natural")(times))
            if mode == "cubic"
            else [convex_discount(knots, values, s) for s in times]
        )
        np.testing.assert_allclose(actual, expected, atol=2e-14, rtol=0)
