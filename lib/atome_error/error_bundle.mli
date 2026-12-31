@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal bundle I/O, collapse, covariance, SPH, pipeline, and application error
    definitions re-exported by [Atome_error]. *)

open Error_endf
open Error_validate

(* - modules section - *)

(** Atomic bundle writer errors. *)
module Writer : sig
  (* types *)
  type t : immutable_data =
    | Validation of Validate.t
    | Manifest_too_large of int
    | Io_error of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Bundle directory read-back errors ([Reader.read_bundle]). *)
module Reader : sig
  (* types *)
  type t : immutable_data =
    | Manifest_error of
        { path : string
        ; detail : string
        }
    | Missing_dataset of string
    | Shape_mismatch of
        { dataset : string
        ; expected : int
        ; got : int
        }
    | Invalid_nuclide of
        { zai : int
        ; cause : Nuclide_id.t
        }
    | Unsafe_region_id of string
    | Checksum_mismatch of
        { expected : string
        ; got : string
        }
    | Validation of Validate.t
    | Hdf5_error of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Fine-group whole-core spectrum solver errors ([Core_spectrum]). *)
module Core_spectrum : sig
  (* types *)
  type t : immutable_data =
    | Invalid_n_active of int
    | Invalid_n_blanket of int
    | Invalid_n_plenum of int
    | Missing_bundle_region of string
    | Empty_or_mismatched_regions
    | Zero_fission_production
    | Non_finite_solution

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Slowing-down solver and group-collapse errors. *)
module Collapse : sig
  (* types *)
  type t : immutable_data =
    | Missing_required_reaction of string
    | Vanishing_scalar_flux
    | Empty_fine_groups
    | Non_positive_temperature
    | Empty_nuclides
    | Empty_groups_or_regions
    | Bundle_contains_covariances
    | Empty_target_bounds
    | Flux_spectrum_length_mismatch of
        { got : int
        ; expected : int
        }
    | Invalid_flux_weights
    | Current_spectrum_length_mismatch of
        { got : int
        ; expected : int
        }
    | Invalid_current_weights
    | Invalid_target_bounds
    | Unaligned_target_bound of float#
    | Target_endpoints_mismatch
    | Sph_length_mismatch of
        { region : string
        ; got : int
        ; g_fine : int
        ; g_coarse : int
        }
    | F_factors_length_mismatch of
        { fn_name : string
        ; zai : int
        ; got : int
        ; expected : int
        }
    | Missing_branch_region of
        { branch : string
        ; region : string
        }
    | Core_spectrum of Core_spectrum.t
    | Validation of Validate.t

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Multigroup covariance assembly and factorization errors. *)
module Covariance : sig
  (* types *)
  type t : immutable_data =
    | Ngn_mismatch of
        { path : string
        ; zai : int
        ; got : int
        ; expected : int
        }
    | Energy_bound_mismatch of
        { path : string
        ; zai : int
        ; idx : int
        ; got_ev : float#
        ; expected_ev : float#
        }
    | Duplicate_cov_block of
        { path : string
        ; zai : int
        ; mt1 : int
        ; mt2 : int
        }
    | Non_finite_cov_block of
        { path : string
        ; zai : int
        ; mt1 : int
        ; mt2 : int
        }
    | Negative_relative_variance of
        { zai : int
        ; variance : float#
        ; mt : int
        ; group : int
        ; max_diag : float#
        }
    | Factor_residual_too_large of
        { zai : int
        ; max_err : float#
        ; max_diag : float#
        }
    | Ql_did_not_converge of int
    | Tape_endf_error of
        { path : string
        ; cause : Endf_record.t
        }
    | Tape_parse_error of
        { path : string
        ; cause : Errorr.t
        }
    | Unknown_bundle_nuclide of
        { path : string
        ; zai : int
        ; za : int
        ; mat : int
        }
    | Attach_empty_source
    | Attach_group_count_mismatch of
        { base_groups : int
        ; cov_groups : int
        }
    | Attach_energy_bound_mismatch of
        { idx : int
        ; base_ev : float#
        ; cov_ev : float#
        }
    | Attach_cov_group_mismatch of
        { zai : int
        ; got : int
        ; expected : int
        }
    | Attach_unknown_zai of int

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** SPH factor and OpenMC tally / JSON errors. *)
module Sph : sig
  (* types *)
  type t : immutable_data =
    | Json_missing_regions
    | Json_parse_error of
        { path : string
        ; detail : string
        }
    | Json_write_error of
        { path : string
        ; detail : string
        }
    | Tally_dataset_not_found of string
    | Tally_invalid_realizations of int
    | Tally_results_shape_mismatch of string
    | Tally_empty_results of int
    | Tally_score_index_out_of_bounds of
        { idx : int
        ; n_scores : int
        ; tally_id : int
        }
    | Tally_score_bins_not_found of string
    | Tally_score_bins_length_mismatch of
        { got : int
        ; expected : int
        }
    | Tally_score_not_found of
        { score : string
        ; path : string
        }
    | Tally_missing_filters of
        { tally_id : int
        ; n_filter_bins : int
        ; path : string
        }
    | Filter_missing_type of string
    | Filter_missing_bins of string
    | Filter_insufficient_bounds of int
    | Filter_non_monotonic_bounds of int
    | Filter_invalid_nbins of string
    | Filter_empty_bins of string
    | Filter_missing_descriptor of int
    | Tally_filter_product_mismatch of
        { tally_id : int
        ; prod : int
        ; n_filter_bins : int
        }
    | Tally_duplicate_energy_filters of int
    | Tally_unidentifiable_filters of int
    | Tally_too_many_filters of
        { tally_id : int
        ; n_filters : int
        }
    | Tally_hdf5_error of string
    | Invalid_sph_dimensions
    | Non_positive_region_vols
    | Flux_length_mismatch
    | Negative_or_non_finite_flux of
        { region : int
        ; group : int
        }
    | Invalid_vw_dimensions
    | Rate_flux_length_mismatch
    | Negative_or_non_finite_entry of
        { field : string
        ; region : int
        ; group : int
        }
    | Invalid_fixed_point_params
    | Fixed_point_did_not_converge of int
    | Tally_length_mismatch
    | Missing_hom_source
    | Norm_region_not_found of string
    | Norm_region_non_positive of string
    | Norm_region_length_mismatch of
        { region : string
        ; got : int
        ; norm_region : string
        ; expected : int
        }
    | Invalid_n_pins
    | Pin_tally_length_mismatch of
        { tally_id : int
        ; len : int
        ; n_pins : int
        }
    | Pin_rates_non_positive of int
    | Pin_mean_non_positive

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** NJOY2016 and OpenMC deck-generator errors. *)
module External_decks : sig
  (* types *)
  type t : immutable_data =
    | Empty_mfcovs
    | Unsupported_mfcovs of int list
    | Duplicate_mfcov
    | Missing_groupr_temperature
    | Io_error of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Orchestration and config-loading errors in [Pipeline]. *)
module Pipeline : sig
  (* types *)
  type t : immutable_data =
    | Internal_outcome_mismatch
    | No_gendf_nuclides
    | Gendf_group_count_mismatch of
        { zai : int
        ; expected : int
        }
    | Gendf_temp_grid_length_mismatch of
        { zai : int
        ; expected : int
        }
    | Gendf_sigma0_grid_length_mismatch of
        { zai : int
        ; expected : int
        }
    | Gendf_energy_bounds_mismatch of
        { zai : int
        ; idx : int
        }
    | Gendf_temp_grid_mismatch of
        { zai : int
        ; idx : int
        }
    | Gendf_sigma0_grid_mismatch of
        { zai : int
        ; idx : int
        }
    | Transmutation_ratio_length_mismatch of
        { zai : int
        ; rx_id : int
        ; got : int
        ; expected : int
        }
    | Unaligned_coarse_bound of float#
    | Region_spectrum_length_mismatch of
        { region : string
        ; got : int
        ; expected : int
        }
    | Invalid_region_spectrum_weights of string
    | Conflicting_sph_sources
    | Missing_mt458_for_fissile of int
    | Missing_collapse_spectrum
    | Unknown_transmutation_rx of string
    | Invalid_transmutation_rx_type
    | Config_json_error of
        { path : string
        ; detail : string
        }
    | Build_io_error of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Top-level error sum composing all subsystem domain errors for orchestration and CLI. *)

(** Native GROUPR multigroup collapse errors. *)
module Groupr : sig
  (* types *)
  type t : immutable_data =
    | Invalid_group_bounds
    | Invalid_legendre_order of int
    | Invalid_weight_params of string
    | Mf456_error of Mf456.t
    | Gendf_error of Gendf.t
    | Empty_reaction_set

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Continuous-energy Schema 3.0.0-ce validation and I/O errors. *)
module Ce_validate : sig
  (* types *)
  type t : immutable_data =
    | Empty_nuclides
    | Empty_temperatures
    | Empty_union_grid
    | Non_ascending_zais
    | Non_ascending_temperatures
    | Non_ascending_energy_grid of int
    | Invalid_union_index of int
    | Negative_or_non_finite_xs of
        { zai : int
        ; mt : int
        }
    | Total_closure_mismatch of
        { zai : int
        ; energy_ev : float#
        }
    | Invalid_urr_table of
        { zai : int
        ; detail : string
        }
    | Io_error of string
    | Manifest_error of string
    | Checksum_mismatch of
        { expected : string
        ; got : string
        }

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Wigner-Bell-Dancoff escape cross section domain errors. *)

(** Top-level error sum composing all subsystem domain errors for orchestration and CLI. *)
module App : sig
  (* types *)
  type t : immutable_data =
    | Nuclide of Nuclide_id.t
    | Endf of Endf_record.t
    | Endf_tab of Endf_tab.t
    | Mf2_resonance of Mf2_resonance.t
    | Reconr of Reconr.t
    | Broadr of Broadr.t
    | Purr of Purr.t
    | Mf456 of Mf456.t
    | Groupr of Groupr.t
    | Ce_validate of Ce_validate.t
    | Mf1_mt458 of Mf1_mt458.t
    | Mf8_mt454_459 of Mf8_mt454_459.t
    | Mf8_mt457 of Mf8_mt457.t
    | Errorr of Errorr.t
    | Gendf of Gendf.t
    | Escape_xs of Escape_xs.t
    | Validate of Validate.t
    | Writer of Writer.t
    | Reader of Reader.t
    | Collapse of Collapse.t
    | Covariance of Covariance.t
    | Sph of Sph.t
    | External_decks of External_decks.t
    | Pipeline of Pipeline.t
    | File_context of
        { path : string
        ; cause : t
        }

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end
