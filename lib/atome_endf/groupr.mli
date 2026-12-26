@@ (* SPDX-License-Identifier: MIT *) portable

(** Native OxCaml [GROUPR] multigroup cross-section and Legendre transfer-matrix collapser
    (native replacement for [NJOY2016 GROUPR]).

    Supports [iwt=4] analytic weighting and [iwt=-4] 1D narrow-resonance slowing-down flux
    calculation, exact two-body CM->LAB elastic kinematics, [P0..P_L] scattering CSR
    matrices ([row = dst, col = src]), [MT=259] [1/v] (in [s/m]), actinide [nubar]
    ([MT=452/455/456]), and emits [Gendf.gendf_temp_block] / [Gendf.gendf_nuclide]
    directly into the existing [Collapse] + [Validate] + [Writer] pipeline.

    {[
      let w = Groupr.eval_iwt4 Njoy_pipeline.default_iwt4_params 1.0 in
      match Groupr.collapse_nuclide ~cfg nuclide_inputs with
      | Ok gn -> gn
      | Error _ -> failwith "GROUPR collapse failed"
    ]} *)

open Atome_units

(* - types section - *)

(** Pointwise nuclide inputs for one temperature [temp_k]. *)
type temp_inputs =
  { temp_k : Units.kelvin Units.qty
  ; xs : Reconr.reconstructed_nuclide
  ; urr_tables : Njoy_pipeline.prob_table array
  }

(** Complete per-nuclide inputs for native multigroup collapse. *)
type nuclide_inputs =
  { zai : Nuclide_id.t
  ; awr : float
  ; temps : temp_inputs array
  ; nubars : Mf1_nubar.nubar_section list
  ; mf4 : Mf4_angle.mf4_section list
  ; mf5 : Mf5_energy.mf5_section list
  ; mf6 : Mf6_correlated.mf6_section list
  }

(* - weighting spectra section - *)

(** Continuous [iwt = 4] Maxwellian + 1/E + Cranberg/Watt fission spectrum. *)
val eval_iwt4 : Njoy_pipeline.iwt4_params -> float -> float

(** Solves the 1D narrow-resonance slowing-down integral for [phi(E, sigma0)] on [es]. *)
val solve_slowing_down_flux
  :  awr:float
  -> sigma0_b:float
  -> fehi_ev:float
  -> sigpot_b:float
  -> iwt4:Njoy_pipeline.iwt4_params
  -> energies_ev:float array
  -> sigma_tot_b:float array
  -> sigma_el_b:float array
  -> float array

(* - transfer matrix and collapse section - *)

(** Builds exact two-body elastic Legendre [P0..P_max_l] CSR transfer matrices
    ([row = dst, col = src]) onto descending energy bounds [E_0 > ... > E_G], optionally
    folding [MF=6] continuum transfer moments ([MT=4,16,17,51..91]), discrete inelastic
    levels ([MF=3/4 MT=51..90]), and [MF=5] continuum reactions ([MT=91,16,17]). *)
val elastic_transfer_csr
  :  awr:float
  -> max_l:int
  -> bounds_ev:float array
  -> flux:float array
  -> sigma_el:Reconr.pointwise_xs
  -> mf4_el:Mf4_angle.mf4_section option
  -> ?mf6_sections:Mf6_correlated.mf6_section list
  -> ?sigma_other:Reconr.pointwise_xs
  -> ?mf3:Mf3_xs.mf3_section list
  -> ?iwt4:Njoy_pipeline.iwt4_params
  -> ?mf4:Mf4_angle.mf4_section list
  -> ?mf5:Mf5_energy.mf5_section list
  -> unit
  -> Gendf.csr_scatter array

(** Collapses one temperature block into [Gendf.gendf_temp_block]. When [thermal_csr] is
    supplied with [allow_upscatter = true], the thermal bound-kernel transfer matrices
    ([P0..P_L], allowing [dst < src] upscatter entries) are stored in [scatter_inf_csr] on
    the lowest-temperature block. When [mf3] is provided, explicit [MT=4/16/17/103/107]
    (and [MT=51..91] fallback) are collapsed directly so charged-particle absorption is
    classified into [absorption] rather than scattering. *)
val collapse_temp_block
  :  ?allow_upscatter:bool
  -> ?thermal_csr:Gendf.csr_scatter array
  -> ?mf3:Mf3_xs.mf3_section list
  -> ?urr_lssf:int
  -> cfg:Njoy_pipeline.groupr_config
  -> nuclide_inputs
  -> temp_inputs
  -> is_lowest_temp:bool
  -> (Gendf.gendf_temp_block, Atome_error.Groupr.t) result

(** Collapses one nuclide lazily across [n_temps] ascending temperatures via [next_temp],
    threading [p1_ref] from the lowest-temperature block and merging via
    [Gendf.merge_temp_blocks]. Keeps peak memory bounded to a single broadened temperature
    at a time instead of retaining all temperatures concurrently. *)
val collapse_nuclide_streaming
  :  ?log:Atome_log.t
  -> ?allow_upscatter:bool
  -> ?thermal_csr:Gendf.csr_scatter array
  -> ?mf3:Mf3_xs.mf3_section list
  -> ?urr_lssf:int
  -> cfg:Njoy_pipeline.groupr_config
  -> n_temps:int
  -> zai:Nuclide_id.t
  -> awr:float
  -> nubars:Mf1_nubar.nubar_section list
  -> mf4:Mf4_angle.mf4_section list
  -> mf5:Mf5_energy.mf5_section list
  -> mf6:Mf6_correlated.mf6_section list
  -> on_groupr_err:(Atome_error.Groupr.t -> 'e)
  -> (int -> (temp_inputs, 'e) result)
  -> (Gendf.gendf_nuclide, 'e) result

(** Collapses all temperatures and merges via [Gendf.merge_temp_blocks]. *)
val collapse_nuclide
  :  ?log:Atome_log.t
  -> ?allow_upscatter:bool
  -> ?thermal_csr:Gendf.csr_scatter array
  -> ?mf3:Mf3_xs.mf3_section list
  -> ?urr_lssf:int
  -> cfg:Njoy_pipeline.groupr_config
  -> nuclide_inputs
  -> (Gendf.gendf_nuclide, Atome_error.Groupr.t) result
