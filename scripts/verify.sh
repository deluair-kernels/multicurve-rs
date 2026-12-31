#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export RUFF_CACHE_DIR="$PWD/target/ruff"
export UV_TOOL_DIR="${UV_TOOL_DIR:-$PWD/target/uv-tools}"
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows -type f -print -quit)" ]]; then
    echo "CI must run locally" >&2
    exit 1
fi
if grep -REn '\.(expect|unwrap)[[:space:]]*\(' crates/multicurve-core/src; then
    exit 1
fi
rustfmt --edition 2021 --check crates/multicurve-cli/src/main.rs crates/multicurve-core/src/lib.rs crates/multicurve-core/tests/*.rs
cargo build --workspace --locked --offline --release
cargo test --workspace --locked --offline --release
cargo clippy --workspace --locked --offline --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --workspace --offline --locked
uvx ruff check --isolated --select I,F,E4,E7,E9 benchmarks/parity.py
uvx ruff format --isolated --check benchmarks/parity.py
clang -O3 -Wall -Wextra -Werror benchmarks/reference.c -lm -o target/ref
uv run --no-project --with scipy python benchmarks/parity.py
uv run --no-project python - <<'PY'
import os, re, tomllib
from pathlib import Path
lock = tomllib.loads(Path("Cargo.lock").read_text())
if sorted(x["name"] for x in lock["package"]) != ["multicurve-cli","multicurve-core"]:
    raise SystemExit("unexpected Rust dependency")
pattern = re.compile(rb"(/[U]sers/|/[h]ome/|/private/t[m]p/|/t[m]p/|[A-Za-z]:\\Users\\|gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[\w]{30,}|AKIA[A-Z0-9]{16}|-----BEGIN [A-Z ]*PRIVATE KEY-----|sk-[\w-]{30,})")
for root, dirs, files in os.walk("."):
    dirs[:] = [d for d in dirs if d not in (".git","target",".venv","__pycache__")]
    for name in files:
        path = Path(root)/name
        if path.parent == Path(".") and name in {".events.jsonl",".runner.sh",".prompt.txt",".last.md",".status"}:
            continue
        if name.startswith(".env") or pattern.search(path.read_bytes()):
            raise SystemExit(f"possible secret or machine path in {path}")
print("local verification passed")
PY
