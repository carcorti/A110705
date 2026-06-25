# A110705 final campaign summary through n = 45000

## Scope

Production campaign:

```text
sequence: OEIS A110705
formula: P(n) = 1 + 42*(100^(n+1)-1)/99
range searched: 27680..45000
sieve bound: 100000
external PRP engine: pfgw64
retry policy: --retry-a 2,3
```

## Main result

The campaign found one new term supported by PRP-level evidence:

```text
n = 42158
PFGW label: 3-PRP
status: b-file term with PFGW 3-PRP evidence
```

Supplemental positive-term validation also passed base-2 strong Miller-Rabin,
GMP Baillie-PSW, and 32 random-base strong Miller-Rabin rounds.

It was found in segment 0027 and confirmed by isolated rerun. Public evidence
is recorded in:

```text
validation/run_manifest.tsv
results/A110705_new_terms.tsv
validation/a110705_candidate_42158_pfgw_direct_a2_summary.txt
```

No primality proof certificate is included in this package.

## Negative intervals certified by the campaign

The campaign found no PRP/proven/trivial term in:

```text
27680..42157
42159..45000
```

Therefore, after the new term at `n = 42158`, the next possible term is:

```text
n >= 45001
```

## Gap impact

Previous known term before the campaign:

```text
27679
```

New term:

```text
42158
```

Gap closed:

```text
42158 - 27679 = 14479
```

Lower bound on the next gap after the new term:

```text
45001 - 42158 = 2843
```

## Segment ledger

Authoritative ledger:

```text
validation/run_manifest.tsv
```

The `checksum_file` column records the corresponding local campaign artifact
checksum filenames. The raw `runs/` directory is not included in this public
package.

## Post-campaign status

Production search is stopped at:

```text
n = 45000
```

Public post-campaign validation status is tracked in:

```text
validation/independent_validation_report.md
validation/validation_summary.md
```

## Independent validation status

Post-45000 validation report:

```text
validation/independent_validation_report.md
```

Current status:

```text
independent sieve reproduction: PASS
gmpy2 integer fingerprint: PASS
PARI/GP full PRP confirmation: INCOMPLETE
direct PFGW outside wrapper: PASS
GMP BPSW + strong Miller-Rabin validation: PASS
overall validation: operational PRP confirmation PASS, not proof-level
```

The b-file term is `42158`; the certification note is that `P(42158)` has
operational PRP confirmation, supplemental GMP BPSW/Miller-Rabin support, but
no primality proof certificate in this package.
