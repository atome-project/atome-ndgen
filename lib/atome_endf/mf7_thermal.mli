@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=7] thermal neutron scattering law parser, kinematic [(alpha, beta)]
    evaluator, free-gas fallback, and moderator presets ([H2O], [D2O], [Graphite], [BeO]).

    Supports coherent elastic Bragg scattering ([MT=2, LTHR=1]), incoherent elastic
    Debye-Waller scattering ([MT=2, LTHR=2]), and incoherent inelastic [S(alpha, beta, T)]
    ([MT=4]). Detailed balance uses the ENDF-6 energy-loss sign convention
    [beta = (E - E') / (k_B T)], satisfying
    [S(alpha, -beta) = exp(-beta) * S(alpha, beta)] (so upscatter [E' > E] corresponds to
    [beta < 0] and is suppressed by [exp(beta)]).

    {[
      let h2o = Mf7_thermal.make_preset Mf7_thermal.H2O in
      let d2s =
        Mf7_thermal.double_diff_inelastic
          h2o.inelastic
          ~temp_k:293.6
          ~e_in_ev:0.05
          ~e_out_ev:0.08
          ~mu:0.2
      in
      ignore d2s
    ]} *)

(* - constants section - *)

(** Boltzmann constant [k_B] in [eV / K]. *)
val k_boltzmann_ev_per_k : float

(** ENDF-6 reference thermal temperature [T_0 = 293.6 K] ([LAT = 1]). *)
val reference_temp_k : float

(* - types section - *)

(** Built-in thermal moderator presets. *)
type moderator_preset =
  | H2O
  | D2O
  | Graphite
  | BeO

(** Coherent elastic Bragg scattering data ([MF=7/MT=2, LTHR=1]). *)
type coherent_elastic =
  { bragg_edges_ev : float array (** Strictly ascending Bragg edge energies [eV]. *)
  ; temps_k : float array (** Strictly ascending temperatures [K]. *)
  ; structure_factors : float array array
  (** [structure_factors.(it).(ie)] = cumulative [S(E_i, T_k)] in [eV * barn]. *)
  }

(** Incoherent elastic Debye-Waller scattering data ([MF=7/MT=2, LTHR=2]). *)
type incoherent_elastic =
  { bound_xs_b : float (** Characteristic bound scattering XS [SB] in barns. *)
  ; debye_waller : Endf_tab.tab1 (** [W'(T)] in [eV^-1] as a function of [T] [K]. *)
  }

(** Elastic scattering representation inside [MF=7/MT=2]. *)
type elastic_data =
  | Coherent of coherent_elastic
  | Incoherent of incoherent_elastic

(** Parsed [MF=7/MT=2] elastic thermal scattering section. *)
type mt2_section =
  { za : int
  ; awr : float
  ; lthr : int
  ; data : elastic_data
  }

(** One [S(alpha, beta, T)] block at a fixed [beta] value inside [MF=7/MT=4]. *)
type beta_table =
  { beta : float
  ; alphas : float array (** Ascending dimensionless momentum transfer [alpha]. *)
  ; temps_k : float array (** Ascending temperatures [K]. *)
  ; values : float array array
  (** [values.(it).(ia)] = [S(alpha_i, beta, T_k)] (already exponentiated if [LLN=1]). *)
  }

(** Parsed [MF=7/MT=4] incoherent inelastic thermal scattering section. *)
type mt4_section =
  { za : int
  ; awr : float
  ; lat : int (** [0]: scaled by actual [T]; [1]: scaled by [T_0 = 293.6 K]. *)
  ; lasym : int (** [0]: symmetric table [beta >= 0]; [1]: asymmetric table. *)
  ; lln : int (** [0]: [S] stored directly; [1]: [ln(S)] stored on tape. *)
  ; b_params : float array (** Raw [LIST] constants [B(1..NPL)]. *)
  ; bound_xs_b : float (** Effective principal bound scattering XS [barns]. *)
  ; principal_a0 : float (** Effective mass ratio [A_0] of principal scatterer. *)
  ; e_max_ev : float (** Upper thermal cutoff energy [eV] (typically [4.0 eV]). *)
  ; beta_tables : beta_table array (** Ascending in [beta]. *)
  }

(** Combined thermal scattering material ([MT=2] optional + [MT=4] inelastic). *)
type thermal_material =
  { name : string
  ; preset : moderator_preset option
  ; za : int
  ; awr : float
  ; elastic : mt2_section option
  ; inelastic : mt4_section
  }

(* - parsing section - *)

(** Parses an [MF=7/MT=2] elastic thermal scattering section from [tape], if present. *)
val parse_mt2_tape : Endf_record.tape -> (mt2_section option, Atome_error.Mf456.t) result

(** Parses an [MF=7/MT=4] incoherent inelastic section from [tape], if present. *)
val parse_mt4_tape : Endf_record.tape -> (mt4_section option, Atome_error.Mf456.t) result

(** Parses both [MF=7/MT=2] and [MF=7/MT=4] from [tape]. *)
val parse_tape
  :  Endf_record.tape
  -> (mt2_section option * mt4_section option, Atome_error.Mf456.t) result

(** Parses [MF=7] sections from raw ENDF-6 card text. *)
val parse_string
  :  string
  -> (mt2_section option * mt4_section option, Atome_error.Mf456.t) result

(* - kinematics and evaluation section - *)

(** Exact ENDF-6 kinematic [(alpha, beta)] with [beta = (e_in - e_out) / (k_B T)]. *)
val alpha_beta
  :  awr:float
  -> temp_k:float
  -> e_in_ev:float
  -> e_out_ev:float
  -> mu:float
  -> float * float

(** Symmetric free-gas thermal scattering law
    [S_fg_sym(alpha, beta) = exp(-(alpha^2 + beta^2) / (4 alpha)) / sqrt(4 pi alpha)]. *)
val free_gas_s_sym : alpha:float -> beta:float -> float

(** Asymmetric free-gas thermal scattering law obeying detailed balance
    [S_fg(alpha, -beta) = exp(-beta) * S_fg(alpha, beta)]. *)
val free_gas_s_alpha_beta : alpha:float -> beta:float -> float

(** Evaluates coherent/incoherent elastic thermal scattering XS [barns] from [MT=2]. *)
val eval_mt2_xs : mt2_section -> temp_k:float -> e_ev:float -> float

(** Zero-alloc unboxed incoherent inelastic [S(alpha, beta, T)] evaluator ([float#],
    [[@@zero_alloc]]) for inner thermal-transfer quadrature loops in [Thermr]; avoids
    boxing inputs/outputs on every [(E, E', mu)] sample. *)
val eval_s_alpha_beta_u
  :  mt4_section
  -> temp_k:float#
  -> alpha:float#
  -> beta:float#
  -> float#
[@@zero_alloc]

(** Precomputed temperature brackets for evaluating an [MT=4] section at a fixed
    temperature across repeated [(alpha, beta)] quadrature samples. *)
type temp_prepared

(** Precomputes per-[beta]-table temperature brackets for [sec] at fixed [temp_k]. *)
val prepare_mt4_temp : mt4_section -> temp_k:float -> temp_prepared

(** Resolves the [beta] interpolation bracket and detailed-balance factor
    [exp(0.5 * beta)] once per [(E, E')] pair so angular quadrature loops avoid repeating
    [beta] binary searches and [exp] evaluations across [mu] nodes. Returns
    [#(lo, hi, t_beta, exp_half_beta)] with [lo = -1] when [beta] falls outside the
    tabulated domain. *)
val find_beta_bracket_u : temp_prepared -> beta:float# -> #(int * int * float# * float#)
[@@zero_alloc]

(** Evaluates [S(alpha, beta, T)] at one [alpha] sample using a precomputed
    [temp_prepared] table and [beta] bracket from [find_beta_bracket_u], bit-identical to
    [eval_s_alpha_beta_u]. *)
val eval_prepared_alpha_u
  :  temp_prepared
  -> lo:int
  -> hi:int
  -> tb:float#
  -> exp_hb:float#
  -> alpha:float#
  -> beta:float#
  -> float#
[@@zero_alloc]

(** Evaluates incoherent inelastic [S(alpha, beta, T)] from [MT=4] with exact detailed
    balance [S(alpha, -beta) = exp(-beta) * S(alpha, beta)] when [lasym = 0], falling back
    smoothly to [free_gas_s_alpha_beta] outside the tabulated domain. *)
val eval_s_alpha_beta : mt4_section -> temp_k:float -> alpha:float -> beta:float -> float

(** Evaluates the symmetric part [S_sym(alpha, |beta|, T) = exp(-beta/2) * S(alpha, beta)]
    directly, guaranteeing exact symmetry [S_sym(alpha, -beta) = S_sym(alpha, beta)]. *)
val eval_s_sym : mt4_section -> temp_k:float -> alpha:float -> beta:float -> float

(** Double-differential inelastic scattering XS [d^2 sigma / (dE' dmu)] in [b / eV]. *)
val double_diff_inelastic
  :  mt4_section
  -> temp_k:float
  -> e_in_ev:float
  -> e_out_ev:float
  -> mu:float
  -> float

(* - moderator presets section - *)

(** Returns the canonical name of a moderator preset. *)
val preset_name : moderator_preset -> string

(** Builds a physical thermal scattering material preset for [H2O], [D2O], [Graphite], or
    [BeO] with detailed-balance-exact [S(alpha, beta, T)] and Bragg edges for crystalline
    moderators ([Graphite], [BeO]). *)
val make_preset : moderator_preset -> thermal_material
