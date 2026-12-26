@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=3] smooth/background reaction cross-section types and parser. *)

open Atome_units

(* - types section - *)

(** One parsed [MF=3/MT] section carrying reaction Q-values and its [TAB1] curve. *)
type mf3_section =
  { mt : int
  ; qm_ev : Units.ev Units.qty
  ; qi_ev : Units.ev Units.qty
  ; lr : int
  ; table : Endf_tab.tab1
  }

(** Linearized pointwise cross-section curve on a strictly ascending energy grid. *)
type pointwise_grid =
  { energies_ev : Units.ev Units.qty array
  ; sigma_b : Units.barn Units.qty array
  (** Total cross section at each union knot (sum of partials when any [MT <> 1] exists,
      otherwise [MT = 1]). *)
  }

(* - functions section - *)

(** Parses all MF=3 sections from [tape]. Skips SEND (MF=3, MT=0) and FEND/TEND cards. *)
val parse_tape : Endf_record.tape -> (mf3_section list, Atome_error.Endf_tab.t) result

(** Parses all [MF=3] cross-section tables from raw ENDF-6 ASCII text. *)
val parse_string : string -> (mf3_section list, Atome_error.Endf_tab.t) result

(** Reads and parses all [MF=3] cross-section tables from an ENDF-6 file on disk. *)
val parse_file : string -> (mf3_section list, Atome_error.Endf_tab.t) result

(** Evaluates a single MF=3 section at energy [e_ev], returning barns. Returns [Ok 0.0]
    for finite energies outside the section's domain (threshold reactions), and
    [Error Out_of_range_query] for non-finite queries. *)
val eval_section : mf3_section -> float -> (float, Atome_error.Endf_tab.t) result

(** Evaluates [sec] at [e_ev], snapping queries within [tol] relative distance of section
    endpoints so union-grid deduplication never drops a boundary knot to [0.0]. *)
val eval_section_snapped
  :  mf3_section
  -> tol:float
  -> float
  -> (float, Atome_error.Endf_tab.t) result

(** Merges multiple MF=3 sections onto a sorted union energy grid with tolerance clamping
    and endpoint snapping ([rel_tol <= 1e-12]). Out-of-domain queries return 0.0. When
    partial reactions ([MT <> 1]) are present, [MT = 1] is excluded from the summed total
    [sigma_b] to avoid double counting. Returns the union grid and one sigma array per
    input section. *)
val union_grid
  :  mf3_section list
  -> (pointwise_grid * float array list, Atome_error.Endf_tab.t) result
