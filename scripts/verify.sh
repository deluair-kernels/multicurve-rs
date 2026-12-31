#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export RUFF_CACHE_DIR="$PWD/target/ruff"
export RUSTFLAGS="-C target-cpu=native"
python="${PYTHON:-/tmp/sota-venv/bin/python}"
if ! command -v "$python" >/dev/null; then python=python3; fi
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != "--record" ) ]]; then
    echo "usage: scripts/verify.sh [--record]" >&2
    exit 2
fi
if git ls-files | grep -E '(^|/)(target/|__pycache__/|\.(status|prompt\.txt|runner\.sh|run\.log|events\.jsonl|last\.md)$)|\.(DONE|dta|log)$'; then
    echo "tracked runner or build output" >&2
    exit 1
fi
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows -type f -print -quit)" ]]; then
    echo "CI must run locally" >&2
    exit 1
fi
if grep -REn '\.(expect|unwrap)[[:space:]]*\(' crates/multicurve-core/src; then
    exit 1
fi
cargo fmt --all -- --check
cargo build --workspace --locked --offline --release
cargo test --workspace --locked --offline --release
cargo clippy --workspace --locked --offline --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --workspace --offline --locked
ruff check --isolated --select I,F,E4,E7,E9 benchmarks/*.py scripts/*.py
ruff format --isolated --check benchmarks/*.py scripts/*.py
flags=(-O3 -mcpu=native -Wall -Wextra -Werror)
clang "${flags[@]}" benchmarks/reference.c -lm -o target/ref
clang "${flags[@]}" benchmarks/history.c -pthread -lm -o target/history
"$python" scripts/sofr.py | cmp - examples/sofr.json
"$python" benchmarks/parity.py
"$python" benchmarks/history.py "$@"
"$python" - <<'PY'
import os, re, tomllib
from pathlib import Path
lock = tomllib.loads(Path("Cargo.lock").read_text())
local = sorted(x["name"] for x in lock["package"] if "source" not in x)
if local != ["multicurve-cli","multicurve-core"]:
    raise SystemExit("unexpected local Rust package")
for pkg in lock["package"]:
    if "source" in pkg and ("checksum" not in pkg or not pkg["source"].startswith("registry+")):
        raise SystemExit("unverified Rust source")
pattern = re.compile(rb"(/[U]sers/|/[h]ome/|/private/t[m]p/|/t[m]p/|[A-Za-z]:\\Users\\|gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[\w]{30,}|AKIA[A-Z0-9]{16}|-----BEGIN [A-Z ]*PRIVATE KEY-----|sk-[\w-]{30,})")
for root, dirs, files in os.walk("."):
    dirs[:] = [d for d in dirs if d not in (".git","target",".venv",".ruff_cache","__pycache__")]
    for name in files:
        path = Path(root)/name
        if path.parent == Path(".") and name in {".events.jsonl",".run.log",".runner.sh",".prompt.txt",".last.md",".status"}:
            continue
        if path.stat().st_size > 3000000:
            raise SystemExit(f"oversize file in {path}")
        body = path.read_bytes()
        if path == Path("scripts/verify.sh"):
            body = body.replace(b"/tmp/sota-venv/bin/python", b"")
        if name.startswith(".env") or pattern.search(body):
            raise SystemExit(f"possible secret or machine path in {path}")
print("local verification passed")
PY
