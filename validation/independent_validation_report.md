# A110705 independent validation report through n = 45000

## Verdict

Independent validation status:

```text
SIEVE REPRODUCTION: PASS
INTEGER FINGERPRINT: PASS
PARI/GP FULL PRP CONFIRMATION: INCOMPLETE
DIRECT PFGW OUTSIDE WRAPPER: PASS
GMP BPSW / STRONG MR VALIDATION: PASS
COMPOSITE SURVIVOR RECLASSIFICATION: NOT RUN
OVERALL: OPERATIONAL PRP CONFIRMATION PASS; not proof-level validation
```

The b-file extension is:

```text
n = 42158
```

The certification note is that `P(42158)` has operational PRP confirmation,
but this package does not contain a primality proof certificate.

## Environment

Recorded in:

```text
validation/a110705_environment.txt
```

Key tools:

```text
Python 3.12.3
gmpy2 available
sympy 1.12
PARI/GP 2.15.4
```

## Integer fingerprint with gmpy2

File:

```text
validation/a110705_candidate_42158_gmpy2_fingerprint.tsv
```

Result:

```text
n = 42158
digits = 84318
decimal_sha256 = 29d2ad4569e2b1c253a2cc6849050832d6f42baf779c02ebaa0cef7a1f0c3814
```

This independently constructs the exact integer

```text
P(n) = 1 + 42*(100^(n+1)-1)/99
```

and records stable fingerprints. This validates formula/indexing identity; it
is not a primality certificate.

## PARI/GP PRP attempt for \(P(42158)\)

Files:

```text
validation/a110705_candidate_42158_pari_gp.gp
validation/a110705_candidate_42158_pari_gp.txt
validation/a110705_candidate_42158_pari_gp_attempt_status.txt
```

Status:

```text
INCOMPLETE
```

PARI/GP successfully constructed \(P(42158)\) and printed:

```text
n = 42158
digits = 84318
```

but the full base-3 PRP computation did not complete in a practical interactive
window and was interrupted. This is not evidence against the term or the PFGW label; it only
means this general-purpose validation route is operationally unsuitable here.

Therefore, PARI/GP PRP confirmation is not counted as passed. This does not
change the b-file extension; it only records a validation route that was not
practical at this size.

## Direct PFGW check outside the project wrapper

Public file:

```text
validation/a110705_candidate_42158_pfgw_direct_a2_summary.txt
```

The underlying `runs/a110705_candidate_42158_pfgw_direct_a2_*` files are local
run artifacts and are excluded from the GitHub-ready package by design. Their
command, result, timing, resource summary, and checksum pointer are preserved in
the public summary file above.

Command:

```bash
pfgw64 -a2 runs/a110705_candidate_42158_pfgw_direct_a2_expr.txt
```

Result:

```text
1+(100^(1+42158)-1)*42/99 is 3-PRP! (22.7202s+0.0003s)
direct PFGW -a2 exit code: 0
```

This bypasses the project C wrapper, generator, parser, manifest writer, and
retry orchestration. It is therefore an operationally independent confirmation
of the PRP label, although it still uses PFGW and is not a primality proof
certificate.

## Supplemental GMP BPSW and strong Miller-Rabin validation

Files:

```text
validation/prp42_mr_bpsw/prp42.c
validation/prp42_mr_bpsw/Makefile
validation/prp42_mr_bpsw/results_claude.txt
validation/prp42_mr_bpsw/results_codex_rerun.txt
validation/prp42_mr_bpsw/validation_report.md
```

Result:

```text
strong base-2 Miller-Rabin: PASS
GMP probab_prime_p -> 1 (probable prime)
32 random-base strong MR rounds: 0 failures
result: PROBABLE PRIME
```

The Codex rerun rebuilt the validation program from source with GCC and
reproduced the same positive result. The local GMP 6.3.0 documentation states
that `mpz_probab_prime_p` performs trial division, a Baillie-PSW probable-prime
test, and then Miller-Rabin tests according to the `reps` parameter.

This is additional PRP-level evidence for `P(42158)`. It validates the
positive integer only; it is not an independent reclassification of all 5545
survivors and is not a primality proof certificate.

## Independent sieve reproduction

Script:

```text
validation/a110705_independent_sieve.py
```

Summary:

```text
validation/a110705_independent_sieve_27680_45000_summary.tsv
```

Result:

```text
segments checked: 29
range covered: 27680..45000
all survivor sets match: true
total campaign survivors: 5545
```

The independent script uses Python plus `sympy` prime generation and modular
arithmetic only. It does not use the production C binary.

It reproduces all campaign survivor sets exactly, including segment 0027 where
the new term `42158` appears.

This validates:

- tested-index generation boundaries;
- the structural rejection rule for divisibility by 11;
- modular sieve reproduction up to `p <= 100000`;
- exact survivor TSV consistency for all 29 segments.

## Certification boundary

The package supports the b-file extension by `42158` with production PFGW
evidence, isolated rerun, direct PFGW outside the wrapper, exact fingerprint,
supplemental GMP BPSW / strong Miller-Rabin validation, and independent
survivor-set reproduction. It does not contain a proof certificate for the
primality of `P(42158)`.

Recommended compact comment wording:

```text
P(42158) is reported by PFGW as 3-PRP and passes additional GMP BPSW/Miller-Rabin checks; no primality proof certificate is included.
```

Avoid claiming:

```text
P(42158) has been proven prime.
```

## Files to checksum

Validation checksums are recorded in:

```text
validation/a110705_validation_artifacts.sha256
```
