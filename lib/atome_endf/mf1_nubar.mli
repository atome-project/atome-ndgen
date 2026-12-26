@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=1/MT=452,455,456] fission neutron multiplicity ([nubar]) parser.

    Supports both polynomial ([LNU=1]) and tabulated ([LNU=2]) representations, plus
    [MT=455] delayed precursor decay constants [lambda_i]. *)

(* - types section - *)

type nubar_data =
  | Polynomial of float array
  | Tabulated of Endf_tab.tab1

(** Parsed ENDF-6 [MF=1] neutron multiplicity section ([MT=452/455/456]). *)
type nubar_section =
  { mt : int
  ; data : nubar_data
  ; delayed_lambda_s_inv : float array
  }

(* - functions section - *)

(** Parses [MF=1] sections for [MT=452] (total), [MT=455] (delayed), and [MT=456]
    (prompt). *)
val parse_tape : Endf_record.tape -> (nubar_section list, Atome_error.Mf456.t) result

(** Parses [MF=1/MT=452,455,456] nubar sections from raw ENDF-6 ASCII text. *)
val parse_string : string -> (nubar_section list, Atome_error.Mf456.t) result

(** Evaluates [nubar(e_ev)]. *)
val eval_nubar : nubar_section -> float -> (float, Atome_error.Mf456.t) result

(** Returns a [TAB1] representation for [Schema 3.0.0-ce] serialization (converting
    polynomial curves onto a compact energy grid if needed). *)
val to_tab1 : nubar_section -> Endf_tab.tab1
