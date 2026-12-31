@@ (* SPDX-License-Identifier: MIT *) portable

(** Centralized OxCaml error definitions for [atome-ndgen].

    Organized by layer temperature:
    - Hot compute kernels: [immediate] status enums returned in unboxed tuples
      [#(status * float#)] or [#(status * int)] with zero heap allocation;
    - Core domain & validation modules: closed variants annotated [: immutable_data] so
      errors cross [portable] and [contended] domain boundaries automatically, carrying
      unboxed [float#] fields inline to avoid extra float heap boxes;
    - Cold orchestration / CLI boundary: [App.t] composing subsystem variants for
      single-edge formatting.

    Values carrying [float#] fields are mixed blocks: polymorphic [compare], [(=)],
    [Hashtbl.hash] and [Marshal] raise [Invalid_argument] on them. Match on constructors
    or use each submodule's [equal] function (or rendered [to_string]) instead. *)

(* - modules section - *)

(** Zero-alloc status enum for unboxed annular chord calculations. *)
module Annulus_status : module type of Error_endf.Annulus_status

(** Zero-alloc status enum for CSR structural and finiteness checks. *)
module Csr_status : module type of Error_endf.Csr_status

(** Nuclide ZAI bounds errors. *)
module Nuclide_id : module type of Error_endf.Nuclide_id

(** ENDF-6 fixed-format card, CONT, LIST, and ZA/LISO parsing errors. *)
module Endf_record : module type of Error_endf.Endf_record

(** ENDF-6 TAB1/TAB2 interpolation table errors. *)
module Endf_tab : module type of Error_endf.Endf_tab

(** ENDF-6 MF=2/MT=151 resonance parameter parsing and evaluation errors. *)
module Mf2_resonance : module type of Error_endf.Mf2_resonance

(** RECONR resonance reconstruction and linearization errors. *)
module Reconr : module type of Error_endf.Reconr

(** BROADR exact SIGMA1 Doppler-broadening errors. *)
module Broadr : module type of Error_endf.Broadr

(** PURR unresolved-resonance probability-table errors. *)
module Purr : module type of Error_endf.Purr

(** ENDF-6 MF=1 nubar and MF=4/5/6 secondary distribution parsing errors. *)
module Mf456 : module type of Error_endf.Mf456

(** ENDF-6 MF=1/MT=458 fission-energy-release parsing errors. *)
module Mf1_mt458 : module type of Error_endf.Mf1_mt458

(** ENDF-6 MF=8/MT=454 and MT=459 fission product yield parsing errors. *)
module Mf8_mt454_459 : module type of Error_endf.Mf8_mt454_459

(** ENDF-6 MF=8/MT=457 decay-chain and RTYP decoding errors. *)
module Mf8_mt457 : module type of Error_endf.Mf8_mt457

(** NJOY2016 ERRORR tape parsing errors. *)
module Errorr : module type of Error_endf.Errorr

(** NJOY2016 GROUPR GENDF parsing and temperature-merging errors. *)
module Gendf : module type of Error_endf.Gendf

(** Native GROUPR multigroup collapse errors. *)
module Groupr : module type of Error_bundle.Groupr

(** Continuous-energy Schema 3.0.0-ce validation and I/O errors. *)
module Ce_validate : module type of Error_bundle.Ce_validate

(** Wigner-Bell-Dancoff escape cross section domain errors. *)
module Escape_xs : module type of Error_validate.Escape_xs

(** Pre-emission bundle and CSR validation errors. *)
module Validate : module type of Error_validate.Validate

(** Atomic bundle writer errors. *)
module Writer : module type of Error_bundle.Writer

(** Bundle directory read-back errors ([Reader.read_bundle]). *)
module Reader : module type of Error_bundle.Reader

(** Fine-group whole-core spectrum solver errors ([Core_spectrum]). *)
module Core_spectrum : module type of Error_bundle.Core_spectrum

(** Slowing-down solver and group-collapse errors. *)
module Collapse : module type of Error_bundle.Collapse

(** Multigroup covariance assembly and factorization errors. *)
module Covariance : module type of Error_bundle.Covariance

(** SPH factor and OpenMC tally / JSON errors. *)
module Sph : module type of Error_bundle.Sph

(** NJOY2016 and OpenMC deck-generator errors. *)
module External_decks : module type of Error_bundle.External_decks

(** Orchestration and config-loading errors in [Pipeline]. *)
module Pipeline : module type of Error_bundle.Pipeline

(** Top-level error sum composing all subsystem domain errors for orchestration and CLI. *)
module App : module type of Error_bundle.App
