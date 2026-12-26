@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=4] angular distribution parser and Legendre evaluator.

    Supports isotropic ([LTT=0]), Legendre polynomial ([LTT=1]), tabulated probability
    ([LTT=2]), and mixed ([LTT=3]) sections in LAB ([LCT=1]) or CM ([LCT=2]) frame. *)

(* - types section - *)

type lct_frame =
  | Lab
  | Cm

(** Legendre angular expansion coefficients at a single incident energy [eV]. *)
type legendre_energy =
  { energy_ev : float
  ; coeffs : float array (** [a_1, a_2, ..., a_NL] (with implicit [a_0 = 1]) *)
  }

type angle_data =
  | Isotropic
  | Legendre of legendre_energy array
  | Tabulated of Endf_tab.tab2
  | Mixed of legendre_energy array * Endf_tab.tab2

(** Parsed ENDF-6 [MF=4] angular distribution section for one reaction [MT]. *)
type mf4_section =
  { mt : int
  ; frame : lct_frame
  ; data : angle_data
  }

(* - functions section - *)

(** Parses all [MF=4] sections from [tape]. *)
val parse_tape : Endf_record.tape -> (mf4_section list, Atome_error.Mf456.t) result

(** Parses all [MF=4] angular distribution sections from raw ENDF-6 ASCII text. *)
val parse_string : string -> (mf4_section list, Atome_error.Mf456.t) result

(** Zero-alloc unboxed Legendre polynomial [P_l(mu)] evaluator ([float#],
    [[@@zero_alloc]]) keeping Bonnet recurrence accumulators in FP registers for inner
    scattering-quadrature loops; see [legendre_p] for the boxed wrapper. *)
val legendre_p_u : int -> float# -> float#
[@@zero_alloc]

(** Evaluates Legendre polynomial [P_l(mu)] for [l >= 0] (Bonnet recurrence). *)
val legendre_p : int -> float -> float

(** Returns Legendre moments [[a_0 = 1; a_1; ...; a_max_l]] at incident neutron energy
    [e_ev] (eV). *)
val legendre_moments : mf4_section -> max_l:int -> float -> float array

(** Evaluates normalized angular PDF [p(mu | e_ev)] at incident energy [e_ev] (eV) and
    scattering cosine [mu in [-1, 1]], satisfying [int_{-1}^{1} p(mu) dmu = 1]. *)
val eval_pdf : mf4_section -> e_ev:float -> mu:float -> float
