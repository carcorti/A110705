#!/usr/bin/env python3
"""Independent sieve reproduction for OEIS A110705.

This script intentionally does not use the production C binary.  It rebuilds
the survivor sets with Python + sympy using modular arithmetic for

    P(n) = 1 + 42*(100^(n+1)-1)/99.

The only structural rule handled outside modular inverses is p = 11:
P(n) is divisible by 11 exactly when n == 5 (mod 11).  The p = 3 case is never
a rejection because P(n) == 1 (mod 3).
"""

from __future__ import annotations

import argparse
import csv
import difflib
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "runs"
VALIDATION = ROOT / "validation"
SIEVE_BOUND = 100_000


def primes_for_modular_sieve() -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for p in sp.primerange(2, SIEVE_BOUND + 1):
        if p in (3, 11):
            continue
        out.append((int(p), pow(99, -1, int(p))))
    return out


PRIMES_INV99 = primes_for_modular_sieve()


def structurally_rejected(n: int) -> bool:
    return n % 11 == 5


def survives(n: int) -> bool:
    if structurally_rejected(n):
        return False
    for p, inv99 in PRIMES_INV99:
        repunit_mod = ((pow(100, n + 1, p) - 1) * inv99) % p
        residue = (1 + 42 * repunit_mod) % p
        if residue == 0:
            return False
    return True


def read_ledger(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_campaign_survivors(segment: str, n_start: str, n_end: str) -> list[int]:
    path = RUNS / f"a110705_seg_{segment}_{n_start}_{n_end}_survivors.tsv"
    with path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        return [int(row["n"]) for row in reader]


def write_lines(path: Path, values: list[int]) -> None:
    path.write_text("".join(f"{v}\n" for v in values))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ledger", default=str(RUNS / "a110705_segments.tsv"))
    parser.add_argument("--outdir", default=str(VALIDATION / "independent_sieve"))
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows = read_ledger(Path(args.ledger))
    summary_rows: list[list[str]] = [[
        "segment",
        "n_start",
        "n_end",
        "campaign_survivors",
        "independent_survivors",
        "match",
        "diff_file",
    ]]

    all_ok = True
    for row in rows:
        if row["status"] == "pending":
            continue
        segment = row["segment"]
        n_start = int(row["n_start"])
        n_end = int(row["n_end"])
        campaign = read_campaign_survivors(segment, str(n_start), str(n_end))
        independent = [n for n in range(n_start, n_end + 1) if survives(n)]

        independent_file = outdir / f"a110705_seg_{segment}_{n_start}_{n_end}_independent_survivors.txt"
        campaign_file = outdir / f"a110705_seg_{segment}_{n_start}_{n_end}_campaign_survivors.txt"
        diff_file = outdir / f"a110705_seg_{segment}_{n_start}_{n_end}_survivors.diff"

        write_lines(independent_file, independent)
        write_lines(campaign_file, campaign)

        diff = list(difflib.unified_diff(
            [f"{x}\n" for x in campaign],
            [f"{x}\n" for x in independent],
            fromfile=str(campaign_file),
            tofile=str(independent_file),
        ))
        diff_file.write_text("".join(diff))

        match = campaign == independent
        all_ok = all_ok and match
        summary_rows.append([
            segment,
            str(n_start),
            str(n_end),
            str(len(campaign)),
            str(len(independent)),
            "true" if match else "false",
            str(diff_file.relative_to(ROOT)),
        ])

    summary_file = VALIDATION / "a110705_independent_sieve_27680_45000_summary.tsv"
    with summary_file.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerows(summary_rows)

    print(f"summary\t{summary_file.relative_to(ROOT)}")
    print(f"segments_checked\t{len(summary_rows) - 1}")
    print(f"match_all\t{'true' if all_ok else 'false'}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
