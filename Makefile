# SPDX-License-Identifier: MIT
OPAM_EXEC := $(if $(OPAM_SWITCH),opam exec --switch="$(OPAM_SWITCH)" --,opam exec --)
.PHONY: build test fmt fmt-check

build:
	$(OPAM_EXEC) dune build --profile release

test:
	$(OPAM_EXEC) dune runtest --profile release

fmt:
	$(OPAM_EXEC) dune fmt

fmt-check:
	$(OPAM_EXEC) dune build @fmt
