# A110705 supplemental PRP validation for P(42158)

Date: 2026-06-24

## Scope

This directory records a supplemental probable-prime validation of

```text
P(42158) = 1 + (100^(1+42158) - 1) * 42 / 99
```

The test is independent of the project PFGW wrapper. It validates the positive
integer `P(42158)` only; it is not an independent reclassification of all
5545 sieve survivors and does not by itself certify the negative interval.

## Files

- `prp42.c`: C17/OpenMP/GMP validation source.
- `Makefile`: build recipe used for the validation binary.
- `results_claude.txt`: original Claude-assisted validation log.
- `results_codex_rerun.txt`: Codex rerun log from the same source and command.

The compiled binary is intentionally not part of the public package.

## Method

The validation program:

1. constructs `P(42158)` exactly;
2. checks the decimal length and leading/trailing digits;
3. performs trial division by divisors of the form `6k +/- 1` up to `1000000`;
4. runs a strong base-2 Miller-Rabin test;
5. calls GMP 6.3.0 `mpz_probab_prime_p`, whose local documentation states that
   it performs trial division, a Baillie-PSW probable-prime test, and then
   Miller-Rabin tests according to the `reps` parameter;
6. runs 32 additional random-base strong Miller-Rabin rounds in parallel.

## Result

Both the original run and the Codex rerun returned:

```text
84318 decimal digits
head=42424242 ... tail=42424243
strong base-2 Miller-Rabin: PASS
GMP probab_prime_p -> 1 (probable prime)
32 random-base strong MR rounds: 0 failures
result: PROBABLE PRIME
```

Codex rerun timing:

```text
MR-2: 314.82s
GMP/BPSW: 1252.92s
32 random MR rounds: 1372.68s
total wall: 2941.12s
```

## Boundary

This is additional PRP-level evidence for the b-file term `42158`.
It is not a deterministic primality proof and no ECPP/APR-CL certificate is
claimed.
