#!/usr/bin/env python3
"""Run a minimal Mpox demo for PathoLin.

Default behavior:
- Runs Mpox preprocessing only.

Optional behavior:
- Also runs one-month static lineage division (heavier).
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def run(cmd: list[str], cwd: Path) -> None:
    print(f"[run] cwd={cwd} cmd={' '.join(cmd)}")
    subprocess.run(cmd, cwd=str(cwd), check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run minimal Mpox demo for PathoLin.")
    parser.add_argument(
        "--with-static",
        action="store_true",
        help="Also run one-month static lineage division demo.",
    )
    parser.add_argument("--year", type=int, default=2024, help="Year for static demo.")
    parser.add_argument("--month", type=int, default=11, help="Month for static demo.")
    parser.add_argument(
        "--static-workdir",
        default="minimal_demo_workdir",
        help="Temporary work directory name used by static_div script.",
    )
    args = parser.parse_args()

    month = f"{args.month:02d}"
    repo_root = Path(__file__).resolve().parent.parent
    mpox_dir = repo_root / "Mpox"
    process_mut_dir = mpox_dir / "original_mut" / "process_mut"
    process_mut_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: preprocessing
    run([sys.executable, "data_process/meta_process_24.py"], cwd=mpox_dir)
    run(
        [sys.executable, "data_process/mut_filter.py", "original_mut/process_mut", "."],
        cwd=mpox_dir,
    )

    if args.with_static:
        run(
            [
                "bash",
                "static_div/script_monkey_mcan.sh",
                ".",
                args.static_workdir,
                str(args.year),
                month,
            ],
            cwd=mpox_dir,
        )
        print(
            f"[done] static demo finished. Expected output directory: "
            f"Mpox/Static_division/{args.year}_{month}"
        )
    else:
        print("[done] preprocessing demo finished.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
