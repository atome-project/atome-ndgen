@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=6] correlated energy-angle distribution parser.

    Supports unknown ([LAW=0]), continuum energy-angle ([LAW=1]), two-body discrete
    ([LAW=2]), isotropic two-body ([LAW=3]), discrete recoil ([LAW=4]), charged-particle
    elastic ([LAW=5]), n-body phase space ([LAW=6]), and LAB double-differential tables
    ([LAW=7]). *)

(* - types section - *)

type cont_energy_entry =
  { e_in_ev : float
  ; nd : int
  ; e_out_ev : float array
  ; b_coeffs : float array array (** [b_0, b_1, ...] or Kalbach-Mann [[f_0; r]] *)
  }

type law_data =
  | Unknown_law0
  | Continuum_law1 of
      { lang : int
      ; lep : int
      ; entries : cont_energy_entry array
      }
  | Two_body_law2 of
      { lang : int
      ; entries : (float * float array) array
      }
  | Isotropic_two_body_law3
  | Discrete_recoil_law4
  | Charged_elastic_law5 of { entries : (float * float array) array }
  | N_body_law6 of
      { apsx : float
      ; npsx : int
      }
  | Lab_table_law7 of Endf_tab.tab2 array

(** One emitted reaction product with yield table and correlated law payload. *)
type product =
  { zap : float
  ; awp : float
  ; lip : int
  ; law : int
  ; yield : Endf_tab.tab1
  ; data : law_data
  }

(** Parsed ENDF-6 [MF=6] correlated energy-angle section for one [MT]. *)
type mf6_section =
  { mt : int
  ; frame_lab : bool
  ; products : product array
  }

(* - functions section - *)

(** Parses all [MF=6] sections from [tape]. *)
val parse_tape : Endf_record.tape -> (mf6_section list, Atome_error.Mf456.t) result

(** Parses all [MF=6] correlated energy-angle sections from raw ENDF-6 ASCII text. *)
val parse_string : string -> (mf6_section list, Atome_error.Mf456.t) result

(** Computes Legendre [l = 0..max_l] outgoing-group transfer vector for incident energy
    [e_in_ev] into descending energy bounds [E_0 > ... > E_G] (first neutron product).
    Optional [za] and [awr] enable ENDF-6 §6.2.3.2 Kalbach-Mann ([LANG=2]) slope
    systematics and CM-to-LAB kinematics. *)
val transfer_moments
  :  ?za:int
  -> ?awr:float
  -> mf6_section
  -> e_in_ev:float
  -> bounds_ev:float array
  -> max_l:int
  -> float array array
