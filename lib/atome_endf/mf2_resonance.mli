@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=2/MT=151] resolved/unresolved resonance parameters and
    [SLBW]/[MLBW]/[Reich-Moore]/[RML] evaluators.

    Supports [SLBW] ([LRF=1]), [MLBW] ([LRF=2]), [Reich-Moore] ([LRF=3]), and R-Matrix
    Limited ([LRF=7], [KRM=3] Reich-Moore approximation), plus structured [LRU=2]
    unresolved-resonance parsing ([LRF=1] with [LFW=0/1], [LRF=2]) feeding [Purr],
    scattering-radius-only ranges ([LRU=0]), and energy-dependent scattering radius tables
    ([NRO=1]). [NRO] values other than [0] or [1] return [Unsupported_nro].

    {[
      match Mf2_resonance.parse_string tape_text with
      | Ok (sec :: _) -> Mf2_resonance.eval_section sec 6.674
      | _ -> Error (Atome_error.Mf2_resonance.Truncated_section "missing MF=2")
    ]} *)

open Atome_units

(* - types section - *)

(** Resolved-resonance formalism selector ([LRF = 1, 2, 3, 7]). *)
type formalism =
  | Slbw
  | Mlbw
  | Reich_moore
  | Rml

(** Single/multi-level Breit-Wigner resonance record ([LRF = 1, 2]). *)
type bw_resonance =
  { er_ev : Units.ev Units.qty
  ; aj : float
  ; gt_ev : float
  ; gn_ev : float
  ; gg_ev : float
  ; gf_ev : float
  }

(** Reich-Moore reduced R-matrix resonance record ([LRF = 3]). *)
type rm_resonance =
  { er_ev : Units.ev Units.qty
  ; aj : float
  ; gn_ev : float
  ; gg_ev : float
  ; gfa_ev : float
  ; gfb_ev : float
  }

(** Orbital angular-momentum block inside one resolved-resonance range ([LRF = 1, 2, 3]). *)
type l_wave =
  { l : int
  ; awri : float
  ; qx_ev : float
  ; apl_1e12cm : float
  (** Optional [l]-dependent scattering radius from [LRF=3] [LIST.C2]; [0.0] falls back to
      [resolved_range.ap_1e12cm]. *)
  ; resonances_bw : bw_resonance array
  ; resonances_rm : rm_resonance array
  }

(** R-Matrix Limited ([LRF = 7]) particle-pair description. *)
type rml_particle_pair =
  { ma : float
  ; mb : float
  ; za : float
  ; zb : float
  ; ia : float
  ; ib : float
  ; q_ev : float
  ; pnt : int
  ; shf : int
  ; mt : int
  ; pa : float
  ; pb : float
  }

(** R-Matrix Limited ([LRF = 7]) channel definition inside a spin group. *)
type rml_channel =
  { ppi : int
  ; l : int
  ; sch : float
  ; bnd : float
  ; ape : float
  ; apt : float
  }

(** R-Matrix Limited ([LRF = 7]) resonance record. *)
type rml_resonance =
  { er_ev : Units.ev Units.qty
  ; gammas : float array
  }

(** R-Matrix Limited ([LRF = 7]) spin-parity group. *)
type rml_spin_group =
  { aj : float
  ; pj : float
  ; channels : rml_channel array
  ; resonances : rml_resonance array
  }

(** Complete R-Matrix Limited ([LRF = 7]) payload. *)
type rml_data =
  { ifg : int
  ; krm : int
  ; krl : int
  ; pairs : rml_particle_pair array
  ; spin_groups : rml_spin_group array
  }

(** One resolved-resonance energy interval ([LRU = 1]). *)
type resolved_range =
  { e_lo_ev : Units.ev Units.qty
  ; e_hi_ev : Units.ev Units.qty
  ; formalism : formalism
  ; naps : int
  (** [0]: default channel radius for [P_l]/[S_l], file [AP] for [phi_l]. [1]: file [AP]
      for both. [2]: constant [AP] for [P_l]/[S_l], [AP(E)] for [phi_l]. *)
  ; spin : float
  ; ap_1e12cm : float
  (** Scattering radius in 10^-12 cm (ENDF-6 AP units). Not femtometers. *)
  ; ap_tab : Endf_tab.tab1 option
  (** Optional energy-dependent scattering radius table [AP(E)] when [NRO = 1]. *)
  ; l_waves : l_wave array
  ; rml : rml_data option
  }

(** Average unresolved-resonance parameters at one energy knot ([LRU = 2]). *)
type urr_energy_point =
  { energy_ev : Units.ev Units.qty
  ; d_ev : float
  ; gx_ev : float
  ; gn_ev : float
  ; gg_ev : float
  ; gf_ev : float
  }

(** One unresolved-resonance [(l, J)] spin group ([LRU = 2]). *)
type urr_j_group =
  { l : int
  ; aj : float
  ; awri : float
  ; amux : float
  ; amun : float
  ; amug : float
  ; amuf : float
  ; interp : Endf_tab.interp_law
  ; points : urr_energy_point array
  }

(** One unresolved-resonance energy interval ([LRU = 2]). *)
type unresolved_range =
  { e_lo_ev : Units.ev Units.qty
  ; e_hi_ev : Units.ev Units.qty
  ; lrf : int
  ; lssf : int
  ; spin : float
  ; ap_1e12cm : float
  ; points : urr_energy_point array
  ; groups : urr_j_group array
  }

(** Parsed [MF=2/MT=151] resonance section for one nuclide. *)
type mf2_section =
  { zai : Nuclide_id.t
  ; awr : float (** Atomic weight ratio from section [HEAD.C2]. *)
  ; abn : float (** Isotopic atomic abundance from isotope [CONT.C2]. *)
  ; resolved : resolved_range array
  ; unresolved : unresolved_range array
  }

(* - channel kinematics section - *)

(** Wave number [k] in (10^-12 cm)^-1 at energy [e_ev] for isotope mass [awri]. *)
val wave_number : float -> float -> float

(** [rho = k * a] (dimensionless) where [a] is the effective scattering radius in 10^-12
    cm. *)
val rho : float -> float -> float -> float

(** Penetrability [P_l(rho)] for any orbital angular momentum [l >= 0]. *)
val penetrability : int -> float -> (float, Atome_error.Mf2_resonance.t) result

(** Shift factor [S_l(rho)] for any orbital angular momentum [l >= 0]. *)
val shift_factor : int -> float -> (float, Atome_error.Mf2_resonance.t) result

(** Hard-sphere phase shift [phi_l(rho)] for any orbital angular momentum [l >= 0]
    (continuous [atan2] recurrence for [l >= 2]). *)
val phase_shift : int -> float -> (float, Atome_error.Mf2_resonance.t) result

(** Default scattering radius [a = 0.123 * AWRI^(1/3) + 0.08] in 10^-12 cm. *)
val default_scattering_radius : float -> float

(** Effective scattering radius (used for [phi_l]): file [AP] when positive, default
    formula otherwise. *)
val effective_radius : float -> float -> float

(** Channel radius (used for [P_l]/[S_l]): file [AP] when [naps = 1] and positive, default
    formula otherwise. *)
val channel_radius : int -> float -> float -> float

(* - resonance evaluation section - *)

(** Statistical spin factor [g_J = (2J+1) / (2*(2I+1))]. *)
val spin_factor : float -> float -> float

(** Reusable caller-owned scratch workspace eliminating per-energy array allocations
    during resonance reconstruction ([SLBW]/[MLBW]/[Reich-Moore]/[RML]). *)
type eval_scratch =
  { mutable grp_j2 : int array
  ; mutable grp_aj : float array
  ; mutable grp_g : float array
  ; mutable grp_h : float array
  ; mutable grp_head : int array
  ; mutable grp_has_fa : bool array
  ; mutable grp_has_fb : bool array
  ; mutable res_next : int array
  ; r_re : float array
  ; r_im : float array
  ; m_re : float array
  ; m_im : float array
  ; w_re : float array
  ; w_im : float array
  ; amps_buf : float array
  ; mutable rml_parts : int array
  ; mutable rml_caps : int array
  ; mutable rml_p_e : float array
  ; mutable rml_phi : float array
  ; mutable rml_is_fis : bool array
  ; mutable rml_amps : float array
  ; mutable rml_r_re : float array
  ; mutable rml_r_im : float array
  ; mutable rml_m_re : float array
  ; mutable rml_m_im : float array
  ; mutable rml_a_re : float array
  ; mutable rml_a_im : float array
  ; mutable rml_w_re : float array
  ; mutable rml_w_im : float array
  ; out_buf : float array
  ; mutable out_el : float
  ; mutable out_cap : float
  ; mutable out_fis : float
  }

(** Precomputed immutable SoA resonance group for [SLBW]/[MLBW] ([LRF = 1, 2]). *)
type prepared_bw_group =
  { aj : float
  ; g_j : float
  ; er : float iarray
  ; gn_over_per : float iarray
  ; shift_const : float iarray
  ; gn_over_2per : float iarray
  ; gg : float iarray
  ; gf : float iarray
  ; gg_plus_gf : float iarray
  }

(** Precomputed immutable SoA resonance group for [Reich-Moore] ([LRF = 3]). *)
type prepared_rm_group =
  { g_j : float
  ; has_fa : bool
  ; has_fb : bool
  ; dim : int
  ; er : float iarray
  ; sqrt_half_gn_over_per : float iarray
  ; amp_fa : float iarray
  ; amp_fb : float iarray
  ; half_gg : float iarray
  }

(** Precomputed immutable [l]-wave block ([LRF = 1, 2, 3]). *)
type prepared_l_wave =
  { l : int
  ; awri : float
  ; naps : int
  ; k_scale : float
  ; a_ch : float
  ; a_sc : float
  ; ap_tab_x : float iarray
  ; ap_tab_y : float iarray
  ; use_ap_tab_for_sc : bool
  ; weight_l : float
  ; sum_g : float
  ; bw_groups : prepared_bw_group iarray
  ; rm_groups : prepared_rm_group iarray
  }

(** Precomputed immutable channel definition for R-Matrix Limited ([LRF = 7]). *)
type prepared_rml_channel =
  { l : int
  ; pnt : int
  ; is_fis : bool
  ; a_ch : float
  ; a_sc : float
  }

(** Precomputed immutable resonance record for R-Matrix Limited ([LRF = 7]). *)
type prepared_rml_resonance =
  { er : float
  ; half_gg : float
  ; amp_const : float iarray
  ; amp_use_sqrt_pe : bool iarray
  }

(** Precomputed immutable spin-parity group for R-Matrix Limited ([LRF = 7]). *)
type prepared_rml_spin_group =
  { g_j : float
  ; i_inc : int
  ; channels : prepared_rml_channel iarray
  ; resonances : prepared_rml_resonance iarray
  }

(** Precomputed immutable R-Matrix Limited payload ([LRF = 7]). *)
type prepared_rml =
  { ifg : int
  ; k_scale : float
  ; spin_groups : prepared_rml_spin_group iarray
  }

(** Precomputed immutable resolved-resonance energy interval. *)
type prepared_range =
  { e_lo : float
  ; e_hi : float
  ; formalism : formalism
  ; l_waves : prepared_l_wave iarray
  ; rml : prepared_rml option
  }

(** Immutable, [portable]-safe prepared [MF=2/MT=151] resonance section using SoA
    [float iarray] storage so multi-domain workers share one read-only copy. *)
type prepared_section =
  { zai : Nuclide_id.t
  ; awr : float
  ; ranges : prepared_range iarray
  }

(** Precomputes immutable SoA resonance parameters, penetrabilities, shift constants, and
    fission amplitudes once up front, validating [awri > 0], [l >= 0], [|Er| > 0], and
    [P_l(Er) > 0]. *)
val prepare_section
  :  mf2_section
  -> (prepared_section, Atome_error.Mf2_resonance.t) result

(** Evaluates a prepared section at unboxed energy [e_ev] using caller-owned [scratch],
    writing [(elastic, capture, fission)] into [out.(offset)], [out.(offset + 1)], and
    [out.(offset + 2)] with specialized [[@zero_alloc]] [float#] kernels. *)
val eval_prepared_into_arr
  :  eval_scratch
  -> prepared_section
  -> float#
  -> float array
  -> offset:int
  -> Atome_error.Mf2_resonance.t option

(** Grid-reconstruction variant of [eval_prepared_into_arr] using half-open resolved
    ranges [[e_lo, e_hi)] (closed at the global upper bound [e_max_grid]) so adjacent
    [MF=2]/[MF=3] boundaries are not double-counted. *)
val eval_prepared_grid_into_arr
  :  eval_scratch
  -> prepared_section
  -> float#
  -> e_max_grid:float
  -> float array
  -> offset:int
  -> Atome_error.Mf2_resonance.t option

(** Allocates a fresh domain-local [eval_scratch] workspace. *)
val make_eval_scratch : unit -> eval_scratch

(** Evaluates [sec] at unboxed energy [e_ev] using caller-owned [scratch], writing
    [(elastic, capture, fission)] into [out.(offset)], [out.(offset + 1)], and
    [out.(offset + 2)] with zero per-evaluation heap allocation on the hot path. *)
val eval_section_into_arr
  :  eval_scratch
  -> mf2_section
  -> float#
  -> float array
  -> offset:int
  -> Atome_error.Mf2_resonance.t option

(** Evaluates [sec] at [e_ev] using caller-owned [scratch], writing
    [(elastic, capture, fission)] into [scratch.out_el], [scratch.out_cap],
    [scratch.out_fis]. *)
val eval_section_into
  :  eval_scratch
  -> mf2_section
  -> float
  -> Atome_error.Mf2_resonance.t option

(** Total resolved-resonance cross sections (elastic, capture, fission) in barns at energy
    [e_ev], summed over all resolved ranges in the section. Supports [SLBW] ([LRF=1]),
    [MLBW] ([LRF=2]), [Reich-Moore] ([LRF=3]), and [RML] ([LRF=7]). *)
val eval_section
  :  mf2_section
  -> float
  -> (float * float * float, Atome_error.Mf2_resonance.t) result

(* - MF=2/MT=151 tape parser section - *)

(** Parses all MF=2/MT=151 sections from [tape]. Handles resolved ranges ([LRU=1]:
    [LRF=1, 2, 3, 7]) and unresolved ranges ([LRU=2]: [LRF=1, 2]). *)
val parse_tape
  :  Endf_record.tape
  -> (mf2_section list, Atome_error.Mf2_resonance.t) result

(** Parses all [MF=2/MT=151] sections from raw ENDF-6 ASCII text. *)
val parse_string : string -> (mf2_section list, Atome_error.Mf2_resonance.t) result

(** Reads and parses all [MF=2/MT=151] sections from an ENDF-6 file on disk. *)
val parse_file : string -> (mf2_section list, Atome_error.Mf2_resonance.t) result
