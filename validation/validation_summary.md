# Validation summary

Date: 2026-06-24

Scope:

```text
OEIS A110705
P(n) = 1 + 42*(100^(n+1)-1)/99
production range: 27680..45000
```

Production result:

```text
new b-file term: n = 42158
PFGW label: 3-PRP
no additional PRP/proven/trivial rows through n = 45000
```

Independent validation:

```text
independent sieve reproduction: PASS, 29/29 segments match
gmpy2 integer fingerprint: PASS
PARI/GP full PRP confirmation: INCOMPLETE
direct PFGW outside wrapper: PASS
GMP BPSW + strong Miller-Rabin validation: PASS
overall: operational PRP confirmation PASS; no primality proof certificate
```

Raw package checksum file:

```text
validation/package_checksums.sha256
```

This checksum file intentionally covers the computational audit package only:
source, data, results, and validation artifacts. The manuscript
files in `paper/` are excluded so that paper-only edits or PDF regeneration do
not change the computational artifact audit.

Build/test command already run successfully from the project root:

```bash
make -C GitHub/src -f Makefile clean
make -C GitHub/src -f Makefile test
make -C GitHub/src -f Makefile clean
```

Supplemental positive-term validation:

```text
validation/prp42_mr_bpsw/results_claude.txt
validation/prp42_mr_bpsw/results_codex_rerun.txt
```
