# SPDX-License-Identifier: MIT
OPAM_EXEC := $(if $(OPAM_SWITCH),opam exec --switch="$(OPAM_SWITCH)" --,opam exec --)
.PHONY: help build test fmt fmt-check check-all

help:
	@echo "atome-ndgen targets:"
	@echo "  make build       Release build (dune build --profile release)"
	@echo "  make test        Run all 74 OxCaml + QCheck tests"
	@echo "  make fmt         Format OxCaml sources (dune fmt)"
	@echo "  make fmt-check   Verify ocamlformat compliance (dune build @fmt)"
	@echo "  make check-all   Run fmt-check, bash syntax checks, build, test, and version check"

build:
	$(OPAM_EXEC) dune build --profile release

test:
	$(OPAM_EXEC) dune runtest --profile release

fmt:
	$(OPAM_EXEC) dune fmt

fmt-check:
	$(OPAM_EXEC) dune build @fmt

check-all: fmt-check
	bash -n scripts/*.sh scripts/lib/*.sh
	$(MAKE) build
	$(MAKE) test
	@GOT="$$($(OPAM_EXEC) dune exec --profile release -- atome_service_a version)"; \
		echo "version: $$GOT"; \
		test "$$GOT" = "atome_service_a 0.1.0"
