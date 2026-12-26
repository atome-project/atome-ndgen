@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=5] secondary energy distribution parser and spectrum evaluator.

    Supports arbitrary tabulated ([LF=1]), general evaporation ([LF=5]), Maxwellian
    fission ([LF=7]), evaporation ([LF=9]), Watt ([LF=11]), and Madland-Nix ([LF=12])
    laws, including delayed fission spectra ([MT=455]). *)

(* - types section - *)

type energy_law =
  | Tabulated_lf1 of Endf_tab.tab2
  | General_evap_lf5 of
      { u : float
      ; theta : Endf_tab.tab1
      ; g : Endf_tab.tab1
      }
  | Maxwellian_lf7 of
      { u : float
      ; theta : Endf_tab.tab1
      }
  | Evaporation_lf9 of
      { u : float
      ; theta : Endf_tab.tab1
      }
  | Watt_lf11 of
      { u : float
      ; a : Endf_tab.tab1
      ; b : Endf_tab.tab1
      }
  | Madland_nix_lf12 of
      { efl : float
      ; efh : float
      ; tm : Endf_tab.tab1
      }

(** One partial secondary energy distribution subsection with fractional yield [p_e]. *)
type subsection =
  { lf : int
  ; p_e : Endf_tab.tab1
  ; law : energy_law
  }

(** Parsed ENDF-6 [MF=5] secondary energy distribution section for one [MT]. *)
type mf5_section =
  { mt : int
  ; subsections : subsection array
  }

(* - functions section - *)

(** Parses all [MF=5] sections from [tape]. *)
val parse_tape : Endf_record.tape -> (mf5_section list, Atome_error.Mf456.t) result

(** Parses all [MF=5] secondary energy distribution sections from raw ENDF-6 ASCII text. *)
val parse_string : string -> (mf5_section list, Atome_error.Mf456.t) result

(** Evaluates normalized secondary energy PDF [f(e_in -> e_out)]. *)
val eval_spectrum : mf5_section -> e_in_ev:float -> e_out_ev:float -> float

(** Integrates and normalizes the spectrum into descending energy bounds
    [E_0 > E_1 > ... > E_G] (sum equals [1.0]). *)
val group_spectrum : mf5_section -> e_in_ev:float -> float array -> float array
