#!/usr/bin/env python3
"""Verify expected output files for PathoLin minimal demo."""

from __future__ import annotations

import argparse
from pathlib import Path


def is_non_empty_file(path: Path) -> bool:
    return path.exists() and path.is_file() and path.stat().st_size > 0


def verify_minimal_mpox(repo_root: Path) -> tuple[bool, list[str]]:
    expected = [
        repo_root / "Mpox" / "meta_total.txt",
        repo_root / "Mpox" / "original_mut" / "process_mut" / "Mutation.txt",
        repo_root / "Mpox" / "Mutation.txt",
    ]
    missing = [str(p) for p in expected if not is_non_empty_file(p)]
    return len(missing) == 0, missing


def verify_mpox_static(repo_root: Path, year: int, month: int) -> tuple[bool, list[str]]:
    month_text = f"{month:02d}"
    out_dir = repo_root / "Mpox" / "Static_division" / f"{year}_{month_text}"
    expected = [
        out_dir / "sequence_lineage_ontology.csv",
        out_dir / "group_lineage_ontology.csv",
        out_dir / "lineage_link_ontology.csv",
    ]
    missing = [str(p) for p in expected if not is_non_empty_file(p)]
    return len(missing) == 0, missing


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify PathoLin minimal demo outputs.")
    parser.add_argument(
        "--mode",
        choices=["minimal-mpox", "mpox-static"],
        default="minimal-mpox",
        help="Validation mode.",
    )
    parser.add_argument("--year", type=int, default=2024, help="Year for mpox-static mode.")
    parser.add_argument("--month", type=int, default=11, help="Month for mpox-static mode.")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent

    if args.mode == "minimal-mpox":
        ok, missing = verify_minimal_mpox(repo_root)
    else:
        ok, missing = verify_mpox_static(repo_root, args.year, args.month)

    if ok:
        print(f"[ok] {args.mode} output verification passed.")
        return 0

    print(f"[fail] {args.mode} output verification failed.")
    print("[missing-or-empty]")
    for path in missing:
        print(f"- {path}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())

