# SPDX-License-Identifier: MIT
OPAM_EXEC := $(if $(OPAM_SWITCH),opam exec --switch="$(OPAM_SWITCH)" --,opam exec --)
ROCQ_SWITCH ?= atome-rocq
ROCQ_EXEC := opam exec --switch="$(ROCQ_SWITCH)" --
.PHONY: help build dev-build test bench fmt fmt-check rocq rocq-clean \
	check-ocaml-style check-rocq-style check-axioms check-axioms-strict \
	check-assumptions check-rocq-switch check-bridge-map check-status-claims check-rocq-all check-all

help:
	@echo "atome-ndgen targets:"
	@echo "  make build              Release build (dune build --profile release)"
	@echo "  make dev-build          Dev build with warnings as errors (dune build)"
	@echo "  make test               Run all 116 OxCaml + QCheck tests"
	@echo "  make bench              Run in-process OxCaml kernel microbenchmark suite"
	@echo "  make fmt                Format OxCaml sources (dune fmt)"
	@echo "  make fmt-check          Verify ocamlformat compliance (dune build @fmt)"
	@echo "  make rocq               Out-of-tree Rocq build (ROCQ_SWITCH=$(ROCQ_SWITCH))"
	@echo "  make rocq-clean         Remove rocq/_build/"
	@echo "  make check-ocaml-style  Enforce SPDX, canonical banners, .mli docs, zero Obj.magic"
	@echo "  make check-rocq-style   Enforce SPDX, 80-col, canonical banners, ASCII <=/>="
	@echo "  make check-axioms       Fail-closed code-position axiom scan"
	@echo "  make check-axioms-strict Require Qed. in every .v file"
	@echo "  make check-assumptions  Fail-closed 21/21 Print Assumptions audit"
	@echo "  make check-rocq-switch  Verify 10/10 packages in ROCQ_SWITCH lock"
	@echo "  make check-bridge-map   Verify 21/21 doc/BRIDGE-MAP.md bijection and paths"
	@echo "  make check-status-claims Verify README/BRIDGE-MAP/CI version & proof claims"
	@echo "  make check-rocq-all     Run rocq build + style + strict axioms + assumptions + switch + bridge"
	@echo "  make check-all          Run fmt-check, shell syntax, style, strict axioms, bridge, build, test, CLI"

build:
	$(OPAM_EXEC) dune build --profile release

dev-build:
	$(OPAM_EXEC) dune build

test:
	$(OPAM_EXEC) dune runtest --profile release

bench:
	$(OPAM_EXEC) dune exec --profile release bench/bench_ndgen.exe -- --fixtures test/fixtures

fmt:
	$(OPAM_EXEC) dune fmt

fmt-check:
	$(OPAM_EXEC) dune build @fmt

rocq:
	@if command -v dune >/dev/null 2>&1 && command -v rocq >/dev/null 2>&1; then \
		dune build --root rocq; \
	elif command -v opam >/dev/null 2>&1 && opam switch list --color=never --short 2>/dev/null | grep -qx "$(ROCQ_SWITCH)"; then \
		$(ROCQ_EXEC) dune build --root rocq; \
	else \
		echo "error: neither 'dune'+'rocq' in PATH nor opam switch '$(ROCQ_SWITCH)' found."; \
		exit 1; \
	fi

rocq-clean:
	rm -rf rocq/_build

check-ocaml-style:
	./scripts/check_ocaml_style.sh

check-rocq-style:
	./scripts/check_rocq_style.sh

check-axioms:
	./scripts/check_rocq_axioms.sh

check-axioms-strict:
	./scripts/check_rocq_axioms.sh --strict

check-assumptions:
	@if command -v rocq >/dev/null 2>&1; then \
		./scripts/check_rocq_assumptions.sh; \
	else \
		$(ROCQ_EXEC) ./scripts/check_rocq_assumptions.sh; \
	fi

check-status-claims:
	./scripts/check_status_claims.sh

check-rocq-switch:
	ROCQ_SWITCH="$(ROCQ_SWITCH)" ./scripts/check_rocq_switch.sh

check-bridge-map:
	./scripts/check_bridge_map.sh

check-rocq-all: rocq check-rocq-style check-axioms-strict check-assumptions check-rocq-switch check-bridge-map

check-all: fmt-check check-ocaml-style check-rocq-style check-axioms-strict check-bridge-map check-status-claims
	bash -n scripts/*.sh scripts/lib/*.sh
	@if command -v clang-format >/dev/null 2>&1; then \
		clang-format --dry-run -Werror lib/atome_bundle/hdf5_stubs.c; \
	fi
	./scripts/colab_jeff33_pipeline.sh --dry-run --no-njoy --skip-openmc >/dev/null
	$(MAKE) dev-build
	$(MAKE) build
	$(MAKE) test
	$(OPAM_EXEC) dune exec --profile release -- atome-ndgen reconr-check
	$(OPAM_EXEC) dune exec --profile release -- atome-ndgen inventory-info
	@GOT="$$($(OPAM_EXEC) dune exec --profile release -- atome-ndgen version)"; \
		echo "version: $$GOT"; \
		test "$$GOT" = "atome-ndgen 0.2.0"
