@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal Legendre elastic, inelastic, and MF6 correlated transfer-matrix builders for
    [Groupr]. *)

(* - functions section - *)

(** Builds Legendre transfer CSR matrices [P_0 .. P_{max_l}] alongside [S_1] elastic
    transfer moments and optional URR self-shielding diagnostics. *)
val transfer_csr_with_s1
  :  ?allow_upscatter:bool
  -> ?za:int
  -> awr:float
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
  -> ?urr_tables:Njoy_pipeline.prob_table array
  -> ?urr_el_inf:float array
  -> ?urr_lssf:int
  -> unit
  -> Gendf.csr_scatter array * float array * float array

(** Convenience wrapper returning only the Legendre transfer CSR matrices
    [P_0 .. P_{max_l}]. *)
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
