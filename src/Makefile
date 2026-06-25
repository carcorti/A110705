ifeq ($(origin CC),default)
CC := gcc
endif
PFGW ?= pfgw64
TARGET_FLAGS ?= -march=znver4 -mtune=znver4
MAKEFILE_DIR := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
RUNS_DIR := $(abspath $(MAKEFILE_DIR)../runs)

CSTD := -std=c17
WARN := -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wstrict-prototypes -Wdouble-promotion -Wformat=2
STRICT_WARN := $(WARN)
RELEASE_OPT := -O3 -DNDEBUG -flto -funroll-loops -fomit-frame-pointer $(TARGET_FLAGS)
DEBUG_OPT := -Og -g3 -fsanitize=address,undefined
GMP_LIBS := -lgmp

SRC := $(MAKEFILE_DIR)A110705.c
BUILD_DIR := $(abspath $(MAKEFILE_DIR)../build/A110705)
DEBUG_BIN := $(BUILD_DIR)/debug/A110705
RELEASE_BIN := $(BUILD_DIR)/release/A110705
STRICT_BIN := $(BUILD_DIR)/strict/A110705
TEST_DIR := $(BUILD_DIR)/test
PRP_MISSING_STUB := $(TEST_DIR)/pfgw_one_prp_stub.sh
PFGW_NEGATIVE_PRP_STUB := $(TEST_DIR)/pfgw_negative_prp_stub.sh
PFGW_SUFFIX_JUNK_STUB := $(TEST_DIR)/pfgw_suffix_junk_stub.sh
BAD_BFILE_NEGATIVE := $(TEST_DIR)/bad_bfile_negative.txt
BAD_BFILE_TRAILING := $(TEST_DIR)/bad_bfile_trailing.txt
BAD_BFILE_INDEX := $(TEST_DIR)/bad_bfile_index.txt
BAD_BFILE_EMPTY := $(TEST_DIR)/bad_bfile_empty.txt

.PHONY: all debug release strict test prp-missing-regression pfgw-negative-prp-regression pfgw-suffix-junk-regression bfile-fail-safe-regression max-prp-regression zero-processed-regression pfgw-smoke pfgw-positive-smoke post-known-smoke clean

all: release

debug: $(DEBUG_BIN)

release: $(RELEASE_BIN)

strict: $(STRICT_BIN)

$(DEBUG_BIN): $(SRC)
	@mkdir -p $(dir $@)
	$(CC) $(CSTD) $(WARN) $(DEBUG_OPT) $< -o $@ $(GMP_LIBS)

$(RELEASE_BIN): $(SRC)
	@mkdir -p $(dir $@)
	$(CC) $(CSTD) $(WARN) $(RELEASE_OPT) $< -o $@ $(GMP_LIBS)

$(STRICT_BIN): $(SRC)
	@mkdir -p $(dir $@)
	$(CC) $(CSTD) $(STRICT_WARN) -O2 $(TARGET_FLAGS) $< -o $@ $(GMP_LIBS)

$(PRP_MISSING_STUB):
	@mkdir -p $(dir $@)
	@printf '%s\n' \
		'#!/bin/sh' \
		'expr_path=' \
		'for arg do expr_path=$$arg; done' \
		'while IFS= read -r expr; do' \
		'  if [ -n "$$expr" ]; then' \
		'    printf "%s is PRP! (0.1s+0.0s)\n" "$$expr"' \
		'    break' \
		'  fi' \
		'done < "$$expr_path"' \
		'exit 1' > $@
	@chmod +x $@

$(PFGW_NEGATIVE_PRP_STUB):
	@mkdir -p $(dir $@)
	@printf '%s\n' \
		'#!/bin/sh' \
		'expr_path=' \
		'for arg do expr_path=$$arg; done' \
		'while IFS= read -r expr; do' \
		'  if [ -n "$$expr" ]; then' \
		'    printf "%s is not PRP! (0.1s+0.0s)\n" "$$expr"' \
		'  fi' \
		'done < "$$expr_path"' \
		'exit 0' > $@
	@chmod +x $@

$(PFGW_SUFFIX_JUNK_STUB):
	@mkdir -p $(dir $@)
	@printf '%s\n' \
		'#!/bin/sh' \
		'expr_path=' \
		'for arg do expr_path=$$arg; done' \
		'while IFS= read -r expr; do' \
		'  if [ -n "$$expr" ]; then' \
		'    printf "%s is PRP! actually composite\n" "$$expr"' \
		'  fi' \
		'done < "$$expr_path"' \
		'exit 0' > $@
	@chmod +x $@

$(BAD_BFILE_NEGATIVE) $(BAD_BFILE_TRAILING) $(BAD_BFILE_INDEX) $(BAD_BFILE_EMPTY):
	@mkdir -p $(dir $@)
	@: > $@

test: debug release prp-missing-regression pfgw-negative-prp-regression pfgw-suffix-junk-regression bfile-fail-safe-regression max-prp-regression zero-processed-regression
	@mkdir -p $(RUNS_DIR)
	LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --self-test
	@! LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --stop-after-seconds nan --n-start 0 --n-end 0 >/dev/null 2>&1
	@! LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --stop-after-seconds inf --n-start 0 --n-end 0 >/dev/null 2>&1
	@! LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --stop-after-seconds +1 --n-start 0 --n-end 0 >/dev/null 2>&1
	@! LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --stop-after-seconds " 1" --n-start 0 --n-end 0 >/dev/null 2>&1

prp-missing-regression: release $(PRP_MISSING_STUB)
	@mkdir -p $(RUNS_DIR)
	@rc=0; $(RELEASE_BIN) --pfgw-campaign --n-start 10000 --n-end 10020 --sieve-bound 100000 --prefix $(RUNS_DIR)/a110705_prp_missing_regression --bfile $(MAKEFILE_DIR)../data/b110705.txt --pfgw $(PRP_MISSING_STUB) --retry-a 2,3 > $(RUNS_DIR)/a110705_prp_missing_regression.stdout 2>&1 || rc=$$?; test $$rc -eq 1
	@grep -q '"status": "incomplete_or_mismatch"' $(RUNS_DIR)/a110705_prp_missing_regression_manifest.json
	@grep -Eq '"missing_count": [1-9][0-9]*' $(RUNS_DIR)/a110705_prp_missing_regression_manifest.json
	@grep -q '"partial_classification": true' $(RUNS_DIR)/a110705_prp_missing_regression_manifest.json
	@grep -q '"complete_negative_interval": false' $(RUNS_DIR)/a110705_prp_missing_regression_manifest.json

pfgw-negative-prp-regression: release $(PFGW_NEGATIVE_PRP_STUB)
	@mkdir -p $(RUNS_DIR)
	@rc=0; $(RELEASE_BIN) --pfgw-campaign --n-start 10000 --n-end 10000 --sieve-bound 100000 --prefix $(RUNS_DIR)/a110705_negative_prp_regression --bfile $(MAKEFILE_DIR)../data/b110705.txt --pfgw $(PFGW_NEGATIVE_PRP_STUB) --retry-a 2 > $(RUNS_DIR)/a110705_negative_prp_regression.stdout 2>&1 || rc=$$?; test $$rc -eq 1
	@jq -e '.status == "incomplete_or_mismatch" and .expected_survivor_count == 1 and .prp_count == 0 and .proven_prime_count == 0 and .trivial_prime_count == 0 and .missing_count == 1 and .malformed_count == 2 and .complete_negative_interval == false' $(RUNS_DIR)/a110705_negative_prp_regression_manifest.json >/dev/null
	@awk -F '\t' 'NR == 2 { ok = ($$1 == 10000 && $$3 == "MISSING" && $$4 == "") } END { exit !(NR == 2 && ok) }' $(RUNS_DIR)/a110705_negative_prp_regression_results.tsv

pfgw-suffix-junk-regression: release $(PFGW_SUFFIX_JUNK_STUB)
	@mkdir -p $(RUNS_DIR)
	@rc=0; $(RELEASE_BIN) --pfgw-campaign --n-start 10000 --n-end 10000 --sieve-bound 100000 --prefix $(RUNS_DIR)/a110705_suffix_junk_regression --bfile $(MAKEFILE_DIR)../data/b110705.txt --pfgw $(PFGW_SUFFIX_JUNK_STUB) --retry-a 2 > $(RUNS_DIR)/a110705_suffix_junk_regression.stdout 2>&1 || rc=$$?; test $$rc -eq 1
	@jq -e '.status == "incomplete_or_mismatch" and .expected_survivor_count == 1 and .prp_count == 0 and .proven_prime_count == 0 and .trivial_prime_count == 0 and .missing_count == 1 and .malformed_count == 2 and .complete_negative_interval == false' $(RUNS_DIR)/a110705_suffix_junk_regression_manifest.json >/dev/null
	@awk -F '\t' 'NR == 2 { ok = ($$1 == 10000 && $$3 == "MISSING" && $$4 == "") } END { exit !(NR == 2 && ok) }' $(RUNS_DIR)/a110705_suffix_junk_regression_results.tsv

bfile-fail-safe-regression: release $(BAD_BFILE_NEGATIVE) $(BAD_BFILE_TRAILING) $(BAD_BFILE_INDEX) $(BAD_BFILE_EMPTY)
	@printf '1 -1\n' > $(BAD_BFILE_NEGATIVE)
	@printf '1 0 garbage\n2 1\n' > $(BAD_BFILE_TRAILING)
	@printf '99 0\n100 1\n' > $(BAD_BFILE_INDEX)
	@! $(RELEASE_BIN) --known-only --n-start 0 --n-end 1 --bfile $(BAD_BFILE_NEGATIVE) --hits $(TEST_DIR)/bad_negative_hits.tsv --manifest $(TEST_DIR)/bad_negative_manifest.json >/dev/null 2>&1
	@! $(RELEASE_BIN) --known-only --n-start 0 --n-end 1 --bfile $(BAD_BFILE_TRAILING) --hits $(TEST_DIR)/bad_trailing_hits.tsv --manifest $(TEST_DIR)/bad_trailing_manifest.json >/dev/null 2>&1
	@! $(RELEASE_BIN) --known-only --n-start 0 --n-end 1 --bfile $(BAD_BFILE_INDEX) --hits $(TEST_DIR)/bad_index_hits.tsv --manifest $(TEST_DIR)/bad_index_manifest.json >/dev/null 2>&1
	@! $(RELEASE_BIN) --known-only --n-start 0 --n-end 1 --bfile $(BAD_BFILE_EMPTY) --hits $(TEST_DIR)/bad_empty_hits.tsv --manifest $(TEST_DIR)/bad_empty_manifest.json >/dev/null 2>&1

max-prp-regression: release
	@mkdir -p $(RUNS_DIR)
	$(RELEASE_BIN) --known-only --n-start 1 --n-end 4 --bfile $(MAKEFILE_DIR)../data/b110705.txt --hits $(RUNS_DIR)/a110705_max_prp_one_hits.tsv --manifest $(RUNS_DIR)/a110705_max_prp_one_manifest.json --max-prp-calls 1
	@jq -e '.status == "max_prp_calls_reached" and .replay_status == "not_established" and .n_start == 1 and .n_end == 4 and .max_prp_calls == 1 and .candidate_count == 1 and .candidate_count == (.structural_reject_count + .modular_reject_count + .survivor_count) and .processed_any == true and .last_n_processed == 1 and .structural_reject_count == 0 and .modular_reject_count == 0 and .survivor_count == 1 and .known_bfile_terms_in_range == 1 and .known_terms_survived_sieve == 1 and .known_terms_prp_or_prime == 1 and .prp_call_count == 1 and .prp_or_prime_hit_count == 1 and .known_terms_sieve_survival_ok == false and .known_bfile_replay_ok == false and .exhaustive_interval_replay_ok == false and .start_value_fnv1a64_decimal == "0x317ca8d88928e792" and .end_value_fnv1a64_decimal == "0x317ca8d88928e792" and .hit_stream_fnv1a64 == "0xba383e173fae959d"' $(RUNS_DIR)/a110705_max_prp_one_manifest.json >/dev/null
	@test "$$(wc -l < $(RUNS_DIR)/a110705_max_prp_one_hits.tsv)" -eq 2
	$(RELEASE_BIN) --known-only --n-start 1 --n-end 4 --bfile $(MAKEFILE_DIR)../data/b110705.txt --hits $(RUNS_DIR)/a110705_max_prp_multiple_hits.tsv --manifest $(RUNS_DIR)/a110705_max_prp_multiple_manifest.json --max-prp-calls 2
	@jq -e '.status == "max_prp_calls_reached" and .replay_status == "not_established" and .max_prp_calls == 2 and .candidate_count == 2 and .candidate_count == (.structural_reject_count + .modular_reject_count + .survivor_count) and .processed_any == true and .last_n_processed == 2 and .structural_reject_count == 0 and .modular_reject_count == 0 and .survivor_count == 2 and .known_bfile_terms_in_range == 2 and .known_terms_survived_sieve == 2 and .known_terms_prp_or_prime == 2 and .prp_call_count == 2 and .prp_or_prime_hit_count == 2 and .known_terms_sieve_survival_ok == false and .known_bfile_replay_ok == false and .exhaustive_interval_replay_ok == false and .start_value_fnv1a64_decimal == "0x317ca8d88928e792" and .end_value_fnv1a64_decimal == "0xd4997a9f116ee290" and .hit_stream_fnv1a64 == "0x3eae1e3ccbb4aa9e"' $(RUNS_DIR)/a110705_max_prp_multiple_manifest.json >/dev/null
	@test "$$(wc -l < $(RUNS_DIR)/a110705_max_prp_multiple_hits.tsv)" -eq 3
	$(RELEASE_BIN) --known-only --n-start 1 --n-end 4 --bfile $(MAKEFILE_DIR)../data/b110705.txt --hits $(RUNS_DIR)/a110705_max_prp_completed_hits.tsv --manifest $(RUNS_DIR)/a110705_max_prp_completed_manifest.json
	@jq -e '.status == "completed" and .replay_status == "ok" and .max_prp_calls == 0 and .candidate_count == 4 and .candidate_count == (.structural_reject_count + .modular_reject_count + .survivor_count) and .processed_any == true and .last_n_processed == 4 and .structural_reject_count == 0 and .modular_reject_count == 0 and .survivor_count == 4 and .known_bfile_terms_in_range == 4 and .known_terms_survived_sieve == 4 and .known_terms_prp_or_prime == 4 and .prp_call_count == 4 and .prp_or_prime_hit_count == 4 and .known_terms_sieve_survival_ok == true and .known_bfile_replay_ok == true and .exhaustive_interval_replay_ok == false and .start_value_fnv1a64_decimal == "0x317ca8d88928e792" and .end_value_fnv1a64_decimal == "0xacf6a552b4502930" and .hit_stream_fnv1a64 == "0xae6c7139151be9a5"' $(RUNS_DIR)/a110705_max_prp_completed_manifest.json >/dev/null
	@test "$$(wc -l < $(RUNS_DIR)/a110705_max_prp_completed_hits.tsv)" -eq 5

zero-processed-regression: release
	@mkdir -p $(RUNS_DIR)
	$(RELEASE_BIN) --known-only --n-start 100 --n-end 110 --bfile $(MAKEFILE_DIR)../data/b110705.txt --hits $(RUNS_DIR)/a110705_zero_processed_hits.tsv --manifest $(RUNS_DIR)/a110705_zero_processed_manifest.json --stop-after-seconds 0.000000001
	@grep -q '"status": "time_budget_reached"' $(RUNS_DIR)/a110705_zero_processed_manifest.json
	@grep -q '"stop_after_seconds": 1.0000000000000001e-09' $(RUNS_DIR)/a110705_zero_processed_manifest.json
	@grep -q '"candidate_count": 0' $(RUNS_DIR)/a110705_zero_processed_manifest.json
	@grep -q '"processed_any": false' $(RUNS_DIR)/a110705_zero_processed_manifest.json
	@grep -q '"last_n_processed": null' $(RUNS_DIR)/a110705_zero_processed_manifest.json
	@grep -q '"end_value_fnv1a64_decimal": null' $(RUNS_DIR)/a110705_zero_processed_manifest.json
	@jq -e '.replay_status == "not_established" and .max_prp_calls == 0 and .known_terms_sieve_survival_ok == false and .known_bfile_replay_ok == false and .exhaustive_interval_replay_ok == false and .start_value_fnv1a64_decimal == "0xd8e6615afd8c9b30" and .hit_stream_fnv1a64 == "0xcbf29ce484222325"' $(RUNS_DIR)/a110705_zero_processed_manifest.json >/dev/null
	@test "$$(wc -l < $(RUNS_DIR)/a110705_zero_processed_hits.tsv)" -eq 1

pfgw-smoke: debug
	@mkdir -p $(RUNS_DIR)
	LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --pfgw-campaign --n-start 10000 --n-end 10020 --sieve-bound 100000 --prefix $(RUNS_DIR)/a110705_smoke_10000_10020 --bfile $(MAKEFILE_DIR)../data/b110705.txt --pfgw $(PFGW) --retry-a 2,3

pfgw-positive-smoke: debug
	@mkdir -p $(RUNS_DIR)
	@rc=0; LSAN_OPTIONS=detect_leaks=0 $(DEBUG_BIN) --pfgw-campaign --n-start 7 --n-end 7 --sieve-bound 100000 --prefix $(RUNS_DIR)/a110705_positive_smoke_7 --bfile $(MAKEFILE_DIR)../data/b110705.txt --pfgw $(PFGW) --retry-a 2,3 > $(RUNS_DIR)/a110705_positive_smoke_7.stdout 2>&1 || rc=$$?; test $$rc -eq 2
	@jq -e '.status == "pfgw_hit_detected" and .expected_survivor_count == 1 and .prp_count == 1 and .proven_prime_count == 0 and .trivial_prime_count == 0 and .missing_count == 0 and .malformed_count == 0 and .complete_negative_interval == false' $(RUNS_DIR)/a110705_positive_smoke_7_manifest.json >/dev/null
	@awk -F '\t' 'NR == 2 { ok = ($$1 == 7 && $$3 == "PRP" && $$4 == "3-PRP") } END { exit !(NR == 2 && ok) }' $(RUNS_DIR)/a110705_positive_smoke_7_results.tsv

post-known-smoke: release
	@mkdir -p $(RUNS_DIR)
	$(RELEASE_BIN) --pfgw-campaign --n-start 27680 --n-end 27750 --sieve-bound 100000 --prefix $(RUNS_DIR)/a110705_post_27680_27750 --bfile $(MAKEFILE_DIR)../data/b110705.txt --pfgw $(PFGW) --retry-a 2,3

clean:
	rm -rf $(BUILD_DIR)
