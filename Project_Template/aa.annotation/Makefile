# Standalone wrapper for the integrated EviAnn annotation module.
# The Makefile path itself must not contain whitespace or Make metacharacters.
SHELL := /bin/bash
.SHELLFLAGS := -eu -o pipefail -c
.DEFAULT_GOAL := help

MODULE_DIR ?= $(patsubst %/,%,$(dir $(lastword $(MAKEFILE_LIST))))
MODULE_SCRIPT ?= $(MODULE_DIR)/LRSDAY.aa.annotation.sh
OUTPUT_DIR ?= $(MODULE_DIR)
LOG_DIR ?= $(OUTPUT_DIR)/logs
ASSEMBLY_DIR ?= $(MODULE_DIR)/../04.Reference-guided_Assembly_Scaffolding
TABLE ?=
PREFIX ?=
ASSEMBLY ?=
ROW ?=
ROWS ?=
THREADS ?= 8
EVIANN_ROUNDS ?= 1
RESUME ?= yes
CHRMT_TAG ?= chrMT
INCLUDE_MITO ?= yes
MITO_GENETIC_CODE ?= 3
PROTEINORTHO_SEARCH ?= diamond
X_COMPLETENESS_CUTOFF ?= 300
Y_COMPLETENESS_CUTOFF ?= 3500

# Pass settings via the environment, without reconstructing shell assignments.
export OUTPUT_DIR LOG_DIR INCLUDE_MITO MITO_GENETIC_CODE PROTEINORTHO_SEARCH
export X_COMPLETENESS_CUTOFF Y_COMPLETENESS_CUTOFF
# aa.annotation uses Perl on PATH; do not forward another module's override.
unexport PERL_BIN
# Optional reference/path overrides stay unset unless supplied by the caller.
OPTIONAL_SETTINGS := LRSDAY_HOME CENTROMERE_QUERY TRANSCRIPT_EVIDENCE PROTEIN_EVIDENCE \
    TE_LIBRARY LTR_LIBRARY X_HMM_QUERY Y_QUERY REF_POFF_FAA REF_POFF_GFF CDHIT_BIN CDHIT_MEMORY_MB
$(foreach setting,$(OPTIONAL_SETTINGS),$(if $(filter undefined,$(origin $(setting))),,$(eval export $(setting))))

shq = '$(subst ','"'"',$(1))'

# Quote spaces in generated file targets as well as in shell arguments.
empty :=
space := $(empty) $(empty)
make_path = $(subst $(space),\$(space),$(1))
RESUME_SETTINGS := THREADS EVIANN_ROUNDS CHRMT_TAG INCLUDE_MITO MITO_GENETIC_CODE \
    PROTEINORTHO_SEARCH X_COMPLETENESS_CUTOFF Y_COMPLETENESS_CUTOFF $(OPTIONAL_SETTINGS)
REFERENCE_SETTINGS := CENTROMERE_QUERY TRANSCRIPT_EVIDENCE PROTEIN_EVIDENCE \
    TE_LIBRARY LTR_LIBRARY X_HMM_QUERY Y_QUERY REF_POFF_FAA REF_POFF_GFF

# Validate table values before creating Make targets. Only column 1 is consumed,
# matching the reference annotation workflow; blank lines are rejected.
ifneq ($(filter all run,$(MAKECMDGOALS)),)
ifneq ($(strip $(TABLE)),)
ifneq ($(strip $(PREFIX)$(ASSEMBLY)),)
$(error use TABLE or PREFIX/ASSEMBLY, not both)
endif
ifneq ($(strip $(ROW)),)
ifneq ($(strip $(ROWS)),)
$(error specify ROW or ROWS, not both)
endif
endif
ALL_PREFIXES := $(shell awk -F '\t' '{ sub(/\r$$/, "", $$1); if ($$1 !~ /^[A-Za-z0-9_][A-Za-z0-9_.]*$$/ || seen[$$1]++) { bad=1; exit } p=p " " $$1 } END { if (bad || !NR) print "INVALID"; else print p }' $(call shq,$(TABLE)) 2>/dev/null)
ifeq ($(strip $(ALL_PREFIXES)),)
$(error TABLE is missing or unreadable: $(TABLE))
endif
ifneq ($(filter INVALID,$(ALL_PREFIXES)),)
$(error TABLE must be headerless TSV with nonempty unique safe prefixes in column 1)
endif
REQUESTED_ROWS := $(if $(strip $(ROW)),$(ROW),$(ROWS))
ifneq ($(strip $(REQUESTED_ROWS)),)
SELECTED_PREFIXES := $(shell awk -v rows=$(call shq,$(REQUESTED_ROWS)) -v prefixes=$(call shq,$(ALL_PREFIXES)) 'BEGIN { n=split(prefixes,p," "); m=split(rows,r,","); for (i=1;i<=m;i++) { if (r[i] !~ /^[1-9][0-9]*$$/ || r[i]>n || seen[r[i]]++) { print "INVALID"; exit } selected=selected " " p[r[i]] } print selected }')
ifneq ($(filter INVALID,$(SELECTED_PREFIXES)),)
$(error ROW/ROWS must select distinct existing positive row numbers)
endif
else
SELECTED_PREFIXES := $(ALL_PREFIXES)
endif
else
ifneq ($(strip $(ROW)$(ROWS)),)
$(error ROW/ROWS requires TABLE)
endif
VALID_PREFIX := $(shell printf '%s\n' $(call shq,$(PREFIX)) | awk '/^[A-Za-z0-9_][A-Za-z0-9_.]*$$/ {print "yes"}')
ifneq ($(VALID_PREFIX),yes)
$(error supply a safe PREFIX and ASSEMBLY, or TABLE)
endif
ifeq ($(strip $(ASSEMBLY)),)
$(error ASSEMBLY is required with PREFIX)
endif
SELECTED_PREFIXES := $(PREFIX)
endif
endif

JOBS := $(addprefix sample-,$(SELECTED_PREFIXES))
DONE_MARKERS := $(foreach prefix,$(SELECTED_PREFIXES),$(call make_path,$(LOG_DIR)/$(prefix).annotation.done))
.PHONY: help all run $(JOBS) FORCE
.PRECIOUS: $(DONE_MARKERS)

help:
	@printf '%s\n' \
	    'Single assembly (preview, then remove -n to run):' \
	    '  make -f /path/to/aa.annotation/Makefile -n run PREFIX=SAMPLE ASSEMBLY=/absolute/path/assembly.fa' \
	    'Batch (preview, then remove -n to run):' \
	    '  make -f /path/to/aa.annotation/Makefile -n all TABLE=/absolute/path/prefixes.tsv ROWS=1,2' \
	    '  make -j2 -k -f /path/to/aa.annotation/Makefile all TABLE=/absolute/path/prefixes.tsv ROWS=1,2' \
	    'TABLE: headerless TSV; only column 1 is read; no blank lines or duplicate prefixes.' \
	    'Omit ROW/ROWS to run all table rows; ROW is one-based; ROWS is comma-separated.' \
	    'Batch input: ASSEMBLY_DIR/PREFIX.assembly.final.fa (default: sibling Module 04).' \
	    'THREADS=8 CHRMT_TAG=chrMT INCLUDE_MITO=yes MITO_GENETIC_CODE=3 PROTEINORTHO_SEARCH=diamond' \
	    'EVIANN_ROUNDS=1 (1, 2, or 3): later rounds use PoFF transcripts and CD-HIT-clustered previous + bundled proteins.' \
	    'CDHIT_BIN=cd-hit CDHIT_MEMORY_MB=16000: needed only when EVIANN_ROUNDS exceeds 1.' \
	    'MODULE_DIR, MODULE_SCRIPT, OUTPUT_DIR, LOG_DIR, ASSEMBLY_DIR and module reference settings can be overridden.' \
	    'Perl is selected from PATH after loading the LRSDAY environment.' \
	    'Final GFF3: OUTPUT_DIR/PREFIX.annotation.gff3.' \
	    'Also retain module-15 nuclear/mitochondrial tidy FASTA, GFF3, CDS/proteins, reports and chrMT list.' \
	    'Logs/errors: LOG_DIR/PREFIX.annotation.log and PREFIX.annotation.error (default: OUTPUT_DIR/logs).'  \
	    'Markers: LOG_DIR/PREFIX.annotation.done; RESUME=yes skips current completed samples; RESUME=no forces reruns.' \
	    'Missing outputs or changed inputs/settings rerun a sample; table edits do not invalidate other samples.' \
	    'Annotation starts at Round 1; only the final round is integrated; successful retries remove stale .error files.' \
	    'make -jN runs N samples, each using THREADS threads; per-prefix locks protect work and marker publication.' \
	    'Makefile path: no whitespace or Make metacharacters. Quoted data/path overrides may contain spaces.'

all run: $(JOBS)

$(JOBS): sample-%: $(call make_path,$(LOG_DIR))/%.annotation.done

# Always recheck completion against outputs, settings, and per-sample inputs.
# The table is not a prerequisite: adding/reordering rows keeps finished work.
FORCE:

$(DONE_MARKERS): $(call make_path,$(LOG_DIR))/%.annotation.done: FORCE
	@set -euo pipefail; \
	prefix=$(call shq,$@); prefix=$${prefix##*/}; prefix=$${prefix%.annotation.done}; \
	assembly=$(if $(strip $(TABLE)),$(call shq,$(ASSEMBLY_DIR))/"$$prefix.assembly.final.fa",$(call shq,$(ASSEMBLY))); \
	script=$(call shq,$(MODULE_SCRIPT)); \
	mkdir -p -- "$$OUTPUT_DIR" "$$LOG_DIR"; \
	error_file="$$LOG_DIR/$$prefix.annotation.error"; \
	done_file="$$LOG_DIR/$$prefix.annotation.done"; \
	[[ ! -d "$$error_file" ]] || { echo "Error destination is a directory: $$error_file" >&2; exit 1; }; \
	capture=$$(mktemp "$$LOG_DIR/.$$prefix.annotation.make.XXXXXX"); \
	marker_tmp=; make_lock=; \
	finish() { \
	    status=$$?; trap - EXIT; \
	    cat -- "$$capture"; \
	    if (( status != 0 )); then \
	        [[ -z "$$make_lock" ]] || rm -f -- "$$done_file"; \
	        printf '\nSample %s failed (exit %s).\n' "$$prefix" "$$status" >> "$$capture"; \
	        mv -f -- "$$capture" "$$error_file"; \
	        echo "Failure details: $$error_file" >&2; \
	    else \
	        rm -f -- "$$capture" "$$error_file"; \
	    fi; \
	    [[ -z "$$marker_tmp" ]] || rm -f -- "$$marker_tmp"; \
	    [[ -z "$$make_lock" ]] || rmdir -- "$$make_lock"; \
	    exit "$$status"; \
	}; \
	trap finish EXIT; \
	trap 'exit 129' HUP; trap 'exit 130' INT; trap 'exit 131' QUIT; trap 'exit 143' TERM; \
	{ \
	case $(call shq,$(RESUME)) in yes|no) ;; *) echo 'RESUME must be yes or no' >&2; exit 2 ;; esac; \
	[[ ! -d "$$done_file" ]] || { echo "Marker destination is a directory: $$done_file" >&2; exit 1; }; \
	lock_path="$$OUTPUT_DIR/.$$prefix.annotation.make.lock"; \
	mkdir -- "$$lock_path" || { echo "Another Make run may be active, or a stale lock exists: $$lock_path" >&2; exit 1; }; \
	make_lock="$$lock_path"; \
	[[ -r "$$assembly" && -s "$$assembly" ]] || { echo "Assembly missing or empty: $$assembly" >&2; exit 1; }; \
	[[ -r "$$script" && -f "$$script" ]] || { echo "Module script missing: $$script" >&2; exit 1; }; \
	signature=$$(printf '%s\0' "$$PWD" "$$assembly" "$$script" "$$OUTPUT_DIR" "$$LOG_DIR" \
	    $(foreach setting,$(RESUME_SETTINGS),$(call shq,$(setting)=$($(setting)))) | cksum); \
	has_mito=no; \
	if awk -v tags=$(call shq,$(CHRMT_TAG)) 'BEGIN { n=split(tags,a,";"); for(i=1;i<=n;i++) wanted[a[i]]=1 } /^>/ { if(substr($$1,2) in wanted) found=1 } END { exit !found }' "$$assembly"; then has_mito=yes; fi; \
	outputs_valid() { \
	    local compartment suffix path; \
	    [[ -f "$$OUTPUT_DIR/$$prefix.annotation.gff3" && -s "$$OUTPUT_DIR/$$prefix.annotation.gff3" && \
	       -f "$$OUTPUT_DIR/$$prefix.assembly.chrMT.list" && -s "$$OUTPUT_DIR/$$prefix.assembly.chrMT.list" && \
	       -f "$$LOG_DIR/$$prefix.annotation.log" && -s "$$LOG_DIR/$$prefix.annotation.log" ]] || return 1; \
	    for compartment in nuclear mitochondrial; do \
	        for suffix in fa gff3 cds.fa trimmed_cds.fa pep.fa trimmed_cds.log manual_check.list; do \
	            if [[ "$$compartment" == mitochondrial ]]; then \
	                [[ "$$has_mito" == yes ]] || continue; \
	                [[ "$$INCLUDE_MITO" == yes || "$$suffix" == fa ]] || continue; \
	            fi; \
	            path="$$OUTPUT_DIR/$$prefix.$${compartment}_genome.tidy.$$suffix"; \
	            [[ -f "$$path" && -r "$$path" ]] || return 1; \
	            case "$$suffix" in fa|gff3) [[ -s "$$path" ]] || return 1 ;; esac; \
	        done; \
	        if [[ "$$compartment" == mitochondrial && ( "$$has_mito" == no || "$$INCLUDE_MITO" == no ) ]]; then continue; fi; \
	        path="$$OUTPUT_DIR/$$prefix.$${compartment}_genome.tidy"; \
	        if [[ -s "$$path.cds.fa" ]]; then \
	            [[ -s "$$path.trimmed_cds.fa" && -s "$$path.pep.fa" ]] || return 1; \
	        fi; \
	    done; \
	}; \
	if [[ $(call shq,$(RESUME)) == yes && -f "$$done_file" && ! -L "$$done_file" && \
	      $$(cat -- "$$done_file") == "$$signature" ]] && outputs_valid; then \
	    current=yes; \
	    for input_file in "$$assembly" "$$script" \
	        $(foreach setting,$(REFERENCE_SETTINGS),$(if $(strip $($(setting))),$(call shq,$($(setting))))); do \
	        if [[ ! -r "$$input_file" || ! -s "$$input_file" || "$$input_file" -nt "$$done_file" ]]; then current=no; break; fi; \
	    done; \
	    if [[ "$$current" == yes ]]; then printf 'Skipping completed sample %s (marker: %s)\n' "$$prefix" "$$done_file"; exit 0; fi; \
	fi; \
	rm -f -- "$$done_file"; \
	bash "$$script" "$$prefix" "$$assembly" $(call shq,$(CHRMT_TAG)) $(call shq,$(THREADS)) $(call shq,$(EVIANN_ROUNDS)); \
	outputs_valid || { echo "Expected annotation outputs missing for $$prefix" >&2; exit 1; }; \
	marker_tmp=$$(mktemp "$$LOG_DIR/.$$prefix.annotation.done.XXXXXX"); \
	printf '%s\n' "$$signature" > "$$marker_tmp"; \
	mv -f -- "$$marker_tmp" "$$done_file"; marker_tmp=; \
	} > "$$capture" 2>&1
