@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal immutable [iarray] bundle and region-solution snapshots for mode-checked
    parallel [Collapse] workers via [Par.map]. *)

open Types
open Collapse_shielding

(* - types section - *)

(** Immutable [iarray]-backed snapshot of a [bundle] safe to share across domains. *)
type frozen_bundle : immutable_data

(** Immutable [iarray]-backed snapshot of a [region_spectrum_data] value. *)
type frozen_region_sol : immutable_data

(* - functions section - *)

(** Copies a mutable [bundle] into an immutable cross-domain snapshot. *)
val freeze_bundle : bundle -> frozen_bundle

(** Materializes a fresh mutable [bundle] copy for one worker domain. *)
val thaw_bundle : frozen_bundle -> bundle

(** Copies a [region_spectrum_data] solution into an immutable cross-domain snapshot. *)
val freeze_region_sol : region_spectrum_data -> frozen_region_sol

(** Materializes a fresh mutable [region_spectrum_data] referencing [all_nuclides]. *)
val thaw_region_sol : nuclide_data array -> frozen_region_sol -> region_spectrum_data
