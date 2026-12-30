"""Single-command reproducibility runner for Paper A exact verification checks
and generic_tangles cross-run deduplication.

Usage:
    .venv\\Scripts\\python.exe run_reproduce.py

Runs every core verification script, records exit codes, runtime, and SHA-256
checksums into RESULTS.md. Zero external dependencies beyond .venv.
"""
import hashlib
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable

CHECKS = [
    ("sub1: H_0 = 0 (86/86 coprime slopes)", "v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/03_prove_H0_vanishing.py"),
    ("sub1: Beatty & Piece1/2 identities (249/249)", "v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/12_verify_all_proof_identities.py"),
    ("h3b: Gamma0(2) rank & hw checks (530/530)", "v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py"),
    ("odd-ab: real hits & mult parity audit", "v9_deep_structure/proof_attack_final6/exclude_odd_ab/06_audit_real_hits_and_mult_table.py"),
    ("3-weightings: exact Mor orthogonality", "v9_deep_structure/proof_attack_final6/three_weightings_and_2comp/01_three_weightings_mor.py"),
    ("generic_tangles: cross-run deduplication", "v9_deep_structure/generic_tangles/deduplicate_all.py"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def main():
    commit = "unknown"
    git_candidates = [
        r"C:\Users\30690\AppData\Local\hermes\tools\git-2.56.1+1-win32-x64\cmd\git.exe",
        "git",
    ]
    for g in git_candidates:
        try:
            r = subprocess.run([g, "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
                               capture_output=True, text=True, timeout=5)
            if r.returncode == 0 and r.stdout.strip():
                commit = r.stdout.strip()
                break
        except Exception:
            pass

    lines = [
        "# Reproducibility Results (`run_reproduce.py`)",
        "",
        f"- **Generated (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}",
        f"- **Repo HEAD:** `{commit}`",
        f"- **Python:** `{sys.version.split()[0]}`",
        "",
        "> Note: These are **machine-checked computational cross-checks** (not formal proofs for all slopes or all `n`).",
        "",
        "| Check | Script | Exit | Time (s) | Script SHA-256 (prefix) | Tail Output |",
        "|---|---|---:|---:|---|---|",
    ]

    all_ok = True
    for label, rel in CHECKS:
        path = ROOT / rel
        digest = sha256_file(path)
        t0 = time.time()
        proc = subprocess.run([PY, str(path)], capture_output=True, text=True, timeout=300)
        dt = time.time() - t0
        tail = " / ".join(ln.strip() for ln in (proc.stdout or proc.stderr).splitlines() if ln.strip()[-60:])
        tail = tail[-110:].replace("|", "/") if tail else ""
        status = f"`{proc.returncode}`"
        if proc.returncode != 0:
            all_ok = False
        print(f"[{proc.returncode}] {dt:5.2f}s  {label}")
        lines.append(f"| {label} | `{rel}` | {status} | {dt:.2f} | `{digest}` | {tail} |")

    lines.append("")
    lines.append(f"**Overall status:** {'ALL CHECKS PASSED (`0` failures)' if all_ok else 'ONE OR MORE CHECKS FAILED'}")
    (ROOT / "RESULTS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {ROOT / 'RESULTS.md'}")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
