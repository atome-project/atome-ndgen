# SPDX-License-Identifier: MIT
OPAM_EXEC := $(if $(OPAM_SWITCH),opam exec --switch="$(OPAM_SWITCH)" --,opam exec --)
.PHONY: help build dev-build test bench fmt fmt-check \
	check-ocaml-style check-status-claims check-all

help:
	@echo "atome-ndgen targets:"
	@echo "  make build              Release build (dune build --profile release)"
	@echo "  make dev-build          Dev build with warnings as errors (dune build)"
	@echo "  make test               Run all OxCaml + QCheck tests"
	@echo "  make bench              Run in-process OxCaml kernel microbenchmark suite"
	@echo "  make fmt                Format OxCaml sources (dune fmt)"
	@echo "  make fmt-check          Verify ocamlformat compliance (dune build @fmt)"
	@echo "  make check-ocaml-style  Enforce SPDX, canonical banners, .mli docs, zero Obj.magic"
	@echo "  make check-status-claims Verify dune-project/Makefile/CI/README version lock"
	@echo "  make check-all          Run fmt-check, shell syntax, style, status claims, build, test, CLI"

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

check-ocaml-style:
	./scripts/check_ocaml_style.sh

check-status-claims:
	./scripts/check_status_claims.sh

check-all: fmt-check check-ocaml-style check-status-claims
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
