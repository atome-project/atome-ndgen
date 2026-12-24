(lang dune 3.22)

(version 0.1.0)

(generate_opam_files true)

(source (github atome-project/atome-ndgen))

(license MIT)

(authors "atome-project <contact@buzzybis.com>" "BuzzY_ <contact@buzzybis.com>")

(maintainers "atome-project <contact@buzzybis.com>" "BuzzY_ <contact@buzzybis.com>")

(package
 (name atome_service_a)
 (synopsis "Atome nuclear data compiler (OxCaml JEFF/ENDF pipeline)")
 (depends
  (ocaml (>= 5.4))
  base
  capsule
  dune-configurator
  ppx_log
  sexplib0
  yojson
  digestif
  (alcotest :with-test)
  (qcheck-core :with-test)
  (qcheck-alcotest :with-test)
  (ocamlformat (and :with-dev-setup (= 0.29.0+ox)))))
