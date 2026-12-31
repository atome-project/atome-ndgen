@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal escape-XS and bundle validation error definitions re-exported by
    [Atome_error]. *)

(* - modules section - *)

(** Wigner-Bell-Dancoff escape cross section domain errors. *)
module Escape_xs : sig
  (* types *)
  type t : immutable_data =
    | Invalid_annular_radii of
        { r_in_cm : float#
        ; r_fo_cm : float#
        }
    | Empty_grid of
        { n_reg : int
        ; n_groups : int
        }
    | Invalid_bell_factor of float#
    | Dancoff_length_mismatch of
        { got : int
        ; expected : int
        }
    | Invalid_mean_chord of
        { reg : int
        ; mean_chord_cm : float#
        }
    | Dancoff_out_of_range of
        { reg : int
        ; group : int
        ; dancoff : float#
        }
    | Non_positive_denominator of
        { reg : int
        ; group : int
        }

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Pre-emission bundle and CSR validation errors. *)
module Validate : sig
  (* types *)
  type csr_context : immutable_data =
    | Scatter_csr of
        { zai : int
        ; legendre : int
        }
    | Chi_matrix_csr of int

  type csr_reason : immutable_data =
    | Dimension_mismatch of
        { rows : int
        ; cols : int
        ; expected : int
        }
    | Indptr_length_mismatch of
        { got : int
        ; expected : int
        }
    | Indptr_nonzero_start of int
    | Indptr_nnz_mismatch of
        { indptr_end : int
        ; nnz : int
        }
    | Values_length_mismatch of
        { values_len : int
        ; indices_len : int
        }
    | Indptr_not_monotonic of int
    | Column_index_out_of_bounds of int
    | Unsorted_column_index of int
    | Non_finite_value of int

  type csr_error : immutable_data =
    { context : csr_context
    ; reason : csr_reason
    }

  type t : immutable_data =
    | Empty_energy_bounds
    | Energy_bounds_not_descending
    | Empty_region_ids
    | Unsafe_region_id
    | Duplicate_region_id
    | Inv_velocity_shape_mismatch
    | Inv_velocity_non_positive
    | Insufficient_grid_entries
    | Non_ascending_temperature_grid
    | Non_monotonic_sigma0_grid
    | Delayed_lambda_non_positive
    | Invalid_escape_xs
    | Invalid_decay_heat_metadata
    | Empty_nuclides
    | Missing_required_rx_names
    | Duplicate_sph_region of string
    | Unknown_sph_region of string
    | Sph_length_mismatch of
        { region : string
        ; got : int
        ; expected : int
        }
    | Sph_factor_non_positive of string
    | Duplicate_pin_recon_region of string
    | Unknown_pin_recon_region of string
    | Pin_recon_empty of string
    | Pin_recon_factor_non_positive of string
    | Pin_recon_mean_not_unit of
        { region : string
        ; mean : float#
        }
    | Duplicate_nuclide_zai of int
    | Invalid_atomic_mass of int
    | Invalid_nuclide_scalar_metadata of int
    | Sigma_inf_shape_mismatch of int
    | Negative_sigma_inf of int
    | F_factors_shape_mismatch of int
    | Non_positive_f_factors of int
    | Chi_prompt_length_mismatch of
        { zai : int
        ; got : int
        ; expected : int
        }
    | Negative_chi_prompt of int
    | Chi_delayed_length_mismatch of
        { zai : int
        ; got : int
        ; expected : int
        }
    | Negative_chi_delayed of int
    | Nu_prompt_length_mismatch of
        { zai : int
        ; got : int
        ; expected : int
        }
    | Invalid_nu_prompt of int
    | Nu_delayed_length_mismatch of
        { zai : int
        ; got : int
        ; expected : int
        }
    | Negative_nu_delayed of int
    | Unphysical_nu_delayed_sum of
        { zai : int
        ; group : int
        ; sum : float#
        }
    | Nu_fission_mismatch of
        { zai : int
        ; group : int
        ; nu_sig_f : float#
        ; expected : float#
        }
    | Scatter_l_length_mismatch of int
    | Csr_error of csr_error
    | Chi_prompt_not_normalized of
        { zai : int
        ; sum : float#
        }
    | Chi_delayed_not_normalized of
        { zai : int
        ; family : int
        }
    | Decay_branching_length_mismatch of int
    | Decay_mode_out_of_range of int
    | Invalid_decay_target_zai of int
    | Decay_branching_ratio_out_of_range of int
    | Decay_branching_not_normalized of
        { zai : int
        ; sum : float#
        }
    | Transmutation_branching_shape_mismatch of int
    | Transmutation_rx_id_out_of_range of int
    | Invalid_transmutation_target_zai of int
    | Isomeric_ratios_out_of_range of int
    | Fission_yields_shape_mismatch of int
    | Invalid_fission_yield_energies of int
    | Invalid_fission_product_zai of int
    | Invalid_sf_product_zai of int
    | Negative_or_non_finite_fission_yield of int
    | Gendf_closure_negative_diagonal of
        { zai : int
        ; group : int
        ; implied : float#
        }
    | Gendf_closure_mismatch of
        { zai : int
        ; group : int
        ; actual : float#
        ; expected : float#
        }
    | Duplicate_region_nuclides of string
    | Unknown_region_nuclides of string
    | Region_nuclides_count_mismatch of
        { region : string
        ; got : int
        ; expected : int
        }
    | Region_nuclides_zai_mismatch of
        { region : string
        ; index : int
        }
    | Cov_duplicate_zai of int
    | Cov_unknown_zai of int
    | Cov_n_groups_mismatch of
        { zai : int
        ; got : int
        ; expected : int
        }
    | Cov_empty_reactions of int
    | Cov_invalid_reaction_code of int
    | Cov_duplicate_reaction_code of int
    | Cov_matrix_shape_mismatch of
        { zai : int
        ; n : int
        }
    | Cov_invalid_clip_frobenius of int
    | Cov_non_finite_entry of int
    | Cov_negative_variance of
        { zai : int
        ; index : int
        }
    | Cov_not_symmetric of
        { zai : int
        ; row : int
        ; col : int
        }
    | Cov_factor_not_lower_triangular of
        { zai : int
        ; row : int
        ; col : int
        }
    | Negative_legendre_order of int
    | Duplicate_rx_name of string
    | Duplicate_rx_ss_name of string
    | Unsorted_fission_product_zais of int
    | Chi_matrix_negative_entry of
        { zai : int
        ; index : int
        }
    | Chi_matrix_column_not_normalized of
        { zai : int
        ; col : int
        ; sum : float#
        }
    | Cov_zais_not_ascending of
        { prev : int
        ; cur : int
        }
    | Cov_factor_negative_diagonal of
        { zai : int
        ; index : int
        }
    | Cov_factor_llt_mismatch of
        { zai : int
        ; max_err : float#
        ; max_diag : float#
        }

  val equal_csr : csr_error -> csr_error -> bool
  val pp_csr : Format.formatter -> csr_error -> unit
  val csr_to_string : csr_error -> string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Atomic bundle writer errors. *)
