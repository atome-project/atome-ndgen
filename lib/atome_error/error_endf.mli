@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal ENDF/GENDF/ERRORR and kernel-status error definitions re-exported by
    [Atome_error]. *)

(* - helpers section - *)

(** Unboxed float module alias shared by sibling error modules. *)
module F = Stdlib_upstream_compatible.Float_u

(** Structural equality for unboxed [float#] payloads (matching [Float.equal] semantics). *)
val eq_f : float# -> float# -> bool

(* - modules section - *)

(** Zero-alloc status enum for unboxed annular chord calculations. *)
module Annulus_status : sig
  (* types *)
  type t : immediate =
    | Ok
    | Invalid_radii

  (* functions *)
  val equal : t -> t -> bool
end

(** Zero-alloc status enum for CSR structural and finiteness checks. *)
module Csr_status : sig
  (* types *)
  type t : immediate =
    | Ok
    | Dimension_mismatch
    | Indptr_length_mismatch
    | Indptr_nonzero_start
    | Indptr_nnz_mismatch
    | Values_length_mismatch
    | Indptr_not_monotonic
    | Column_index_out_of_bounds
    | Unsorted_column_index
    | Non_finite_value

  (* functions *)
  val equal : t -> t -> bool
end

(** Nuclide ZAI bounds errors. *)
module Nuclide_id : sig
  (* types *)
  type t : immutable_data =
    | Z_out_of_bounds of int
    | A_out_of_bounds of int
    | Isomer_out_of_bounds of int
    | Lfp_zai_out_of_bounds of int

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 fixed-format card, CONT, LIST, and ZA/LISO parsing errors. *)
module Endf_record : sig
  (* types *)
  type t : immutable_data =
    | Invalid_float of
        { raw : string
        ; normalized : string
        }
    | Invalid_int of string
    | Malformed_mat_mf_mt of
        { line : string
        ; cause : t
        }
    | Unexpected_eof_list_header
    | Negative_list_npl of int
    | Truncated_list of
        { need : int
        ; left : int
        }
    | Non_positive_za of int
    | Invalid_nuclide of Nuclide_id.t

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 TAB1/TAB2 interpolation table errors. *)
module Endf_tab : sig
  (* types *)
  type t : immutable_data =
    | Endf_error of Endf_record.t
    | Invalid_interp_code of int
    | Non_ascending_x of
        { idx : int
        ; prev : float#
        ; cur : float#
        }
    | Empty_table
    | Mismatched_xy_length of
        { nx : int
        ; ny : int
        }
    | Invalid_nbt of
        { idx : int
        ; nbt : int
        ; np : int
        }
    | Region_count_mismatch of
        { got : int
        ; expected : int
        }
    | Out_of_range_query of
        { x : float#
        ; lo : float#
        ; hi : float#
        }
    | Invalid_log_argument of
        { law : string
        ; x : float#
        ; y : float#
        }
    | Non_positive_spacing of
        { idx : int
        ; x0 : float#
        ; x1 : float#
        }

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 MF=2/MT=151 resonance parameter parsing and evaluation errors. *)
module Mf2_resonance : sig
  (* types *)
  type t : immutable_data =
    | Endf_error of Endf_record.t
    | Endf_tab_error of Endf_tab.t
    | Invalid_lru of int
    | Invalid_lrf of int
    | Unsupported_formalism of int
    | Unsupported_nro of int
    | Unsupported_l_value of int
    | Negative_width of
        { idx : int
        ; width : float#
        }
    | Non_positive_resonance_energy of float#
    | Invalid_spin of float#
    | Truncated_section of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** RECONR resonance reconstruction and linearization errors. *)
module Reconr : sig
  (* types *)
  type t : immutable_data =
    | Endf_error of Endf_record.t
    | Endf_tab_error of Endf_tab.t
    | Mf2_error of Mf2_resonance.t
    | Linearization_failed of
        { energy_ev : float#
        ; err : float#
        ; tolerance : float#
        }
    | Channel_closure_violation of
        { energy_ev : float#
        ; total_b : float#
        ; sum_partials_b : float#
        }
    | Negative_cross_section of
        { energy_ev : float#
        ; sigma_b : float#
        ; channel : string
        }
    | Empty_grid

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** BROADR exact SIGMA1 Doppler-broadening errors. *)
module Broadr : sig
  (* types *)
  type t : immutable_data =
    | Invalid_temperature of
        { t_ref_k : float#
        ; t_target_k : float#
        }
    | Invalid_awr of float#
    | Invalid_tolerance of float#
    | Empty_grid
    | Non_ascending_grid of int
    | Reconr_error of Reconr.t

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** PURR unresolved-resonance probability-table errors. *)
module Purr : sig
  (* types *)
  type t : immutable_data =
    | Invalid_config of string
    | Invalid_temperature of float#
    | Invalid_urr_params of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 MF=1 nubar and MF=4/5/6 secondary distribution parsing errors. *)
module Mf456 : sig
  (* types *)
  type t : immutable_data =
    | Endf_error of Endf_record.t
    | Endf_tab_error of Endf_tab.t
    | Unsupported_law of
        { mf : int
        ; law : int
        }
    | Invalid_frame of int
    | Invalid_distribution of string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 MF=1/MT=458 fission-energy-release parsing errors. *)
module Mf1_mt458 : sig
  (* types *)
  type t : immutable_data =
    | Truncated_section
    | Insufficient_list_entries of int
    | Endf_error of Endf_record.t

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 MF=8/MT=454 and MT=459 fission product yield parsing errors. *)
module Mf8_mt454_459 : sig
  (* types *)
  type t : immutable_data =
    | Invalid_le_plus_1 of
        { le_plus_1 : int
        ; mt : int
        }
    | Invalid_incident_energy of
        { energy_ev : float#
        ; mt : int
        }
    | Non_ascending_incident_energy of
        { idx : int
        ; mt : int
        }
    | Invalid_nfp of
        { nfp : int
        ; mt : int
        ; zai : int
        }
    | Negative_or_non_finite_yield of
        { yield : float#
        ; mt : int
        }
    | Endf_error of Endf_record.t

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** ENDF-6 MF=8/MT=457 decay-chain and RTYP decoding errors. *)
module Mf8_mt457 : sig
  (* types *)
  type rtyp_error : immutable_data =
    | Non_positive_rtyp of float#
    | Out_of_range_rfs of int
    | Malformed_rtyp of float#
    | Unsupported_primary_code of
        { rtyp : float#
        ; code : int
        }
    | Unsupported_digit of
        { rtyp : float#
        ; digit : char
        }
    | Invalid_target_nuclide of
        { rtyp : float#
        ; z : int
        ; a : int
        ; isomer : int
        ; cause : Nuclide_id.t
        }

  type t : immutable_data =
    | Endf_error of Endf_record.t
    | Invalid_ndk of
        { ndk : int
        ; zai : int
        }
    | Negative_branching_ratio of int
    | Branching_sum_deviation of
        { zai : int
        ; br_sum : float#
        ; dev : float#
        }

  val equal_rtyp : rtyp_error -> rtyp_error -> bool
  val pp_rtyp : Format.formatter -> rtyp_error -> unit
  val rtyp_to_string : rtyp_error -> string

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** NJOY2016 ERRORR tape parsing errors. *)
module Errorr : sig
  (* types *)
  type section : immutable_data =
    { mat : int
    ; mf : int
    ; mt : int
    }

  type t : immutable_data =
    | Endf_error of Endf_record.t
    | List_runs_into_next_section of
        { section : section
        ; npl : int
        ; next : section
        }
    | Group_count_mismatch of
        { section : section
        ; got : int
        ; expected : int
        }
    | Truncated_group_structure of section
    | Invalid_ngn of
        { section : section
        ; ngn : int
        }
    | Bounds_count_mismatch of
        { section : section
        ; got : int
        ; expected : int
        }
    | Invalid_za_awr of
        { section : section
        ; za : int
        ; awr : float#
        }
    | Non_ascending_group_bounds of section
    | Unclosed_covariance_matrix of
        { section : section
        ; mat1 : int
        ; mt1 : int
        ; ngn : int
        }
    | Row_ng2_mismatch of
        { section : section
        ; mat1 : int
        ; mt1 : int
        ; ig : int
        ; ng2 : int
        ; npl : int
        }
    | Row_out_of_order of
        { section : section
        ; mat1 : int
        ; mt1 : int
        ; ig : int
        ; prev_ig : int
        ; ngn : int
        }
    | Row_columns_out_of_range of
        { section : section
        ; mat1 : int
        ; mt1 : int
        ; ig : int
        ; col_lo : int
        ; col_hi : int
        ; ngn : int
        }
    | Negative_nk of
        { section : section
        ; nk : int
        }
    | Trailing_records_after_partners of
        { section : section
        ; nk : int
        }
    | Missing_partner_subsection of
        { section : section
        ; index : int
        ; nk : int
        }
    | Partner_ngn_mismatch of
        { section : section
        ; mat1 : int
        ; mt1 : int
        ; got : int
        ; expected : int
        }
    | Multiple_materials of
        { mat : int
        ; prev_mat : int
        }
    | Section_before_mf1_mt451 of section
    | Duplicate_group_structure of section
    | Duplicate_section of section
    | Duplicate_cov_block of
        { section : section
        ; mt : int
        ; mt1 : int
        }
    | Missing_mf1_mt451

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** NJOY2016 GROUPR GENDF parsing and temperature-merging errors. *)
module Gendf : sig
  (* types *)
  type t : immutable_data =
    | Endf_error of Endf_record.t
    | Invalid_nz of
        { nz : int
        ; mat : int
        }
    | Invalid_ntw of
        { ntw : int
        ; mat : int
        }
    | Invalid_ngn of
        { ngn : int
        ; mat : int
        }
    | Short_mf1_mt451_list of
        { len : int
        ; ntw : int
        ; nz : int
        ; ngn : int
        }
    | Invalid_section_head of
        { mf : int
        ; mt : int
        ; nl : int
        ; nz : int
        ; mat : int
        }
    | Invalid_mf3_fission_ng2 of
        { mt : int
        ; ng2 : int
        }
    | Empty_temp_block_list
    | Non_ascending_temperature of
        { mat : int
        ; temp_cur_k : float#
        ; temp_prev_k : float#
        }
    | Mismatched_group_count of
        { mat : int
        ; got : int
        ; expected : int
        }
    | Mismatched_sigma0_length of
        { mat : int
        ; got : int
        ; expected : int
        }
    | Mismatched_energy_bound of
        { mat : int
        ; idx : int
        }
    | Mismatched_sigma0_value of
        { mat : int
        ; idx : int
        }
    | Invalid_sigma_inf of
        { zai : int
        ; sigma_inf : float#
        ; rx_name : string
        ; g : int
        }
    | Invalid_sigma of
        { zai : int
        ; sigma : float#
        ; rx_name : string
        ; t_idx : int
        ; s0_idx : int
        ; g : int
        }
    | Invalid_f_factor of
        { zai : int
        ; ratio : float#
        ; sigma : float#
        ; sigma_inf : float#
        ; rx_name : string
        ; t_idx : int
        ; s0_idx : int
        ; g : int
        }

  (* functions *)
  val equal : t -> t -> bool
  val pp : Format.formatter -> t -> unit
  val to_string : t -> string
end

(** Native GROUPR multigroup collapse errors. *)
