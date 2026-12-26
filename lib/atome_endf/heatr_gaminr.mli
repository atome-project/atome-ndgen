@@ (* SPDX-License-Identifier: MIT *) portable

(** Native OxCaml [HEATR] kinematic KERMA / NRT Lindhard damage energy ([MT=301/443/444])
    and [GAMINR] photon production parser ([MF=12/13/15]), neutron-to-photon transfer
    matrix collapse, and Klein-Nishina gamma heating.

    {[
      let k_el =
        Heatr_gaminr.elastic_recoil_kerma
          ~awr:55.845
          ~energy_ev:1.0e6
          ~mu_bar_cm:0.0
          ~sigma_el_b:3.0
      in
      let d =
        Heatr_gaminr.elastic_damage_mt444
          ~z:26
          ~a:55.845
          ~ed_ev:40.0
          ~energy_ev:1.0e6
          ~sigma_el_b:3.0
          ()
      in
      ignore (k_el, d.dpa_xs_b)
    ]} *)

(* - constants section - *)

(** Electron rest-mass energy [m_e c^2] in [eV]. *)
val electron_rest_mass_ev : float

(* - types section - *)

(** Per-reaction input for kinematic KERMA heating ([MT=301/443]). *)
type kerma_reaction =
  { mt : int
  ; q_ev : float
  ; sigma_b : float
  ; avg_e_neutron_out_ev : float
  ; avg_e_gamma_out_ev : float
  ; mu_bar_cm : float (** Used for exact elastic recoil [MT=2]. *)
  }

(** Computed KERMA heating summary at one incident neutron energy [e_ev]. *)
type kerma_result =
  { energy_ev : float
  ; mt301_total_ev_b : float (** Total local KERMA (including prompt gamma energy). *)
  ; mt443_kinematic_ev_b : float
  (** Kinematic KERMA (neutron recoil + charged-particle kinetic energy, excluding
      escaping prompt photons). *)
  ; elastic_recoil_ev_b : float
  }

(** NRT Lindhard damage energy / DPA evaluation result ([MT=444]). *)
type damage_result =
  { recoil_energy_ev : float
  ; damage_energy_ev : float (** Partitioned Lindhard damage energy [T_dam]. *)
  ; nrt_displacements : float (** NRT displacement count [nu_NRT(T_dam)]. *)
  ; mt444_damage_xs_ev_b : float (** [sigma_dam(E)] in [eV * barn]. *)
  ; dpa_xs_b : float (** [0.8 * sigma_dam(E) / (2 E_d)] in [barn]. *)
  }

(** One photon entry inside [MF=12] (multiplicity [Y(E)]) or [MF=13] (production XS). *)
type photon_entry =
  { eg_ev : float (** Photon energy (or binding energy if [lp = 2]). *)
  ; es_ev : float (** Level energy of origin. *)
  ; lp : int (** Primary photon flag ([0/1]: fixed [eg_ev]; [2]: [eg_ev + A/(A+1) E]). *)
  ; lf : int (** Law flag ([1]: continuum in [MF=15]; [2]: discrete). *)
  ; table : Endf_tab.tab1 (** [Y_k(E)] for [MF=12] or [sigma_gamma_k(E)] for [MF=13]. *)
  }

(** Parsed [MF=12] photon production multiplicity section. *)
type mf12_section =
  { mt : int
  ; za : int
  ; awr : float
  ; lo : int (** [1] : multiplicities; [2]: transition probability arrays. *)
  ; total_yield : Endf_tab.tab1 option
  ; entries : photon_entry array
  }

(** Parsed [MF=13] photon production cross-section section. *)
type mf13_section =
  { mt : int
  ; za : int
  ; awr : float
  ; total_xs : Endf_tab.tab1 option
  ; entries : photon_entry array
  }

(** One continuum subsection of [MF=15]. *)
type mf15_subsection =
  { lf : int
  ; p_e : Endf_tab.tab1
  ; spectrum : Endf_tab.tab2
  }

(** Parsed [MF=15] continuous photon energy distribution section. *)
type mf15_section =
  { mt : int
  ; za : int
  ; awr : float
  ; subsections : mf15_subsection array
  }

(** Result of collapsing [MF=12/13/15] into a neutron-to-photon transfer CSR matrix. *)
type gaminr_collapse_result =
  { neutron_bounds_ev : float array
  ; photon_bounds_ev : float array
  ; transfer_csr : Gendf.csr_scatter
  (** Direct CSR with [n_rows = G_gamma (dst)] and [n_cols = G_neutron (src)], in [barn]. *)
  ; emitted_photon_energy_ev_b : float array
  (** Exact emitted photon energy rate per neutron group [eV * barn]. *)
  ; collapsed_photon_energy_ev_b : float array
  (** Sum over photon groups [sum_g E_bar_g * transfer(g, src)] in [eV * barn]. *)
  ; gamma_heating_ev_b : float array
  (** Deposited gamma KERMA per photon group [eV * barn] (zero when no photon XS given). *)
  }

(* - HEATR KERMA and NRT Lindhard section - *)

(** Exact elastic recoil KERMA factor:
    [k_el(E) = (2 A / (A + 1)^2) * (1 - mu_bar_cm) * E * sigma_el] in [eV * barn]. *)
val elastic_recoil_kerma
  :  awr:float
  -> energy_ev:float
  -> mu_bar_cm:float
  -> sigma_el_b:float
  -> float

(** Evaluates total ([MT=301]) and kinematic ([MT=443]) KERMA factors in [eV * barn] from
    a list of reaction contributions at neutron energy [energy_ev]. *)
val compute_kerma : awr:float -> energy_ev:float -> kerma_reaction list -> kerma_result

(** Robinson/Lindhard damage energy partition [T_dam(T_recoil)] in [eV] for a self-ion of
    atomic number [z] and mass number [a]. Strictly monotonically increasing in
    [recoil_energy_ev]. *)
val lindhard_damage_energy : z:int -> a:float -> recoil_energy_ev:float -> float

(** NRT displacement count [nu_NRT(T_dam)] for threshold displacement energy [ed_ev]. *)
val nrt_displacements : ed_ev:float -> damage_energy_ev:float -> float

(** Computes [MT=444] damage energy cross section ([eV * barn]) and DPA cross section
    ([barn]) for elastic scattering at neutron energy [energy_ev]. *)
val elastic_damage_mt444
  :  z:int
  -> a:float
  -> ed_ev:float
  -> energy_ev:float
  -> sigma_el_b:float
  -> ?mu_bar_cm:float
  -> unit
  -> damage_result

(* - GAMINR MF=12/13/15 parser section - *)

(** Parses all [MF=12] sections from [tape]. *)
val parse_mf12_tape : Endf_record.tape -> (mf12_section list, Atome_error.Mf456.t) result

(** Parses all [MF=13] sections from [tape]. *)
val parse_mf13_tape : Endf_record.tape -> (mf13_section list, Atome_error.Mf456.t) result

(** Parses all [MF=15] sections from [tape]. *)
val parse_mf15_tape : Endf_record.tape -> (mf15_section list, Atome_error.Mf456.t) result

(** Convenience parser returning all [(mf12, mf13, mf15)] sections from ENDF-6 text. *)
val parse_gaminr_string
  :  string
  -> ( mf12_section list * mf13_section list * mf15_section list
       , Atome_error.Mf456.t )
       result

(* - GAMINR collapse and gamma heating section - *)

(** Exact Klein-Nishina Compton energy-transfer fraction [sigma_tr / sigma_C] at photon
    energy [e_gamma_ev]. *)
val klein_nishina_energy_transfer_fraction : e_gamma_ev:float -> float

(** Evaluates photon KERMA factor [eV * barn] at photon energy [e_gamma_ev] from
    photoelectric, Compton scattering, and pair-production cross sections [barns]. *)
val gamma_kerma
  :  e_gamma_ev:float
  -> sigma_pe_b:float
  -> sigma_compton_b:float
  -> sigma_pair_b:float
  -> float

(** Collapses [MF=12/13/15] photon production data onto descending neutron and photon
    group bounds, producing a neutron-to-photon transfer CSR matrix ([dst = photon group],
    [src = neutron group]), exact emitted vs. collapsed photon energies for conservation
    checking, and optional per-photon-group gamma heating. *)
val collapse_gaminr
  :  neutron_bounds_ev:float array
  -> photon_bounds_ev:float array
  -> ?mf3_xs:(int * (float -> float)) list
  -> ?mf12:mf12_section list
  -> ?mf13:mf13_section list
  -> ?mf15:mf15_section list
  -> ?photon_xs:(float -> float * float * float)
  -> unit
  -> (gaminr_collapse_result, Atome_error.Groupr.t) result
