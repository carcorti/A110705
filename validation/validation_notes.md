# Validation notes

This raw GitHub package excludes bulky local campaign logs by design. The local
workspace contains the full `runs/` artifacts; the public package preserves
structured summaries, manifests, checksums, and validation reports.

Included validation files:

- `run_manifest.tsv`: segment-level production ledger through `n = 45000`.
- `final_campaign_summary.md`: final campaign summary.
- `independent_validation_report.md`: post-45000 validation report.
- `a110705_independent_sieve_27680_45000_summary.tsv`: independent survivor-set reproduction.
- `a110705_candidate_42158_gmpy2_fingerprint.tsv`: exact integer fingerprint.
- `a110705_validation_artifacts.sha256`: checksums for validation artifacts.
- `independent_sieve/`: per-segment survivor lists and empty diffs.
- `prp42_mr_bpsw/`: supplemental GMP BPSW and strong Miller-Rabin validation for `P(42158)`.

Important caveat:

The independent Python/sympy sieve reproduction is a PASS for all 29 segments.
The b-file is extended by `n = 42158`. A direct PFGW `-a2` run outside the
project C wrapper confirmed the `3-PRP` label for `P(42158)`. PARI/GP full
PRP confirmation was attempted but did not complete in a practical interactive
window. A supplemental GMP-based validation passed base-2 strong Miller-Rabin,
GMP Baillie-PSW, and 32 random-base strong Miller-Rabin rounds. Do not
describe `P(42158)` as proven prime unless a proof certificate is later
supplied.
