(* SPDX-License-Identifier: MIT *)

(** Internal ENDF/GENDF/ERRORR and kernel-status error definitions re-exported by
    [Atome_error]. *)

module F = Stdlib_upstream_compatible.Float_u

let eq_f (a : float#) (b : float#) = Float.equal (F.to_float a) (F.to_float b)

(* - modules section - *)

module Annulus_status = struct
  (* types *)
  type t =
    | Ok
    | Invalid_radii

  (* functions *)
  let equal (a : t) (b : t) = a = b
end

module Csr_status = struct
  (* types *)
  type t =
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
  let equal (a : t) (b : t) = a = b
end

module Nuclide_id = struct
  (* types *)
  type t =
    | Z_out_of_bounds of int
    | A_out_of_bounds of int
    | Isomer_out_of_bounds of int
    | Lfp_zai_out_of_bounds of int

  (* functions *)
  let equal (a : t) (b : t) = a = b

  let pp fmt = function
    | Z_out_of_bounds z -> Format.fprintf fmt "Z=%d out of bounds [0, 118]" z
    | A_out_of_bounds a -> Format.fprintf fmt "A=%d out of bounds [0, 300]" a
    | Isomer_out_of_bounds m -> Format.fprintf fmt "isomer=%d out of bounds [0, 9]" m
    | Lfp_zai_out_of_bounds zai ->
      Format.fprintf fmt "LFP ZAI=%d out of bounds [9900000, 9909999]" zai
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Endf_record = struct
  (* types *)
  type t =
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

  let rec pp fmt = function
    | Invalid_float { raw; normalized } ->
      Format.fprintf fmt "invalid ENDF float %S (normalized %S)" raw normalized
    | Invalid_int raw -> Format.fprintf fmt "invalid ENDF integer %S" raw
    | Malformed_mat_mf_mt { line; cause } ->
      Format.fprintf fmt "malformed MAT/MF/MT on line %S: %a" line pp cause
    | Unexpected_eof_list_header ->
      Format.pp_print_string fmt "unexpected EOF reading ENDF LIST header"
    | Negative_list_npl n1 -> Format.fprintf fmt "negative LIST NPL=%d" n1
    | Truncated_list { need; left } ->
      Format.fprintf
        fmt
        "truncated ENDF LIST (need %d data cards, only %d left)"
        need
        left
    | Non_positive_za za -> Format.fprintf fmt "invalid non-positive ZA=%d" za
    | Invalid_nuclide e -> Nuclide_id.pp fmt e
  ;;

  let equal (a : t) (b : t) = a = b
  let to_string err = Format.asprintf "%a" pp err
end

module Endf_tab = struct
  (* types *)
  type t =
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
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | Invalid_interp_code code ->
      Format.fprintf fmt "invalid ENDF interpolation code INT=%d (expected 1..5)" code
    | Non_ascending_x { idx; prev; cur } ->
      Format.fprintf
        fmt
        "non-ascending TAB1 x at knot %d: %.12g <= %.12g"
        idx
        (F.to_float cur)
        (F.to_float prev)
    | Empty_table -> Format.pp_print_string fmt "empty TAB1/TAB2 table (NP=0)"
    | Mismatched_xy_length { nx; ny } ->
      Format.fprintf fmt "TAB1 x/y length mismatch: %d x vs %d y" nx ny
    | Invalid_nbt { idx; nbt; np } ->
      Format.fprintf fmt "invalid NBT=%d at region %d (NP=%d)" nbt idx np
    | Region_count_mismatch { got; expected } ->
      Format.fprintf fmt "TAB1 region count %d != NR=%d" got expected
    | Out_of_range_query { x; lo; hi } ->
      Format.fprintf
        fmt
        "TAB1 query x=%.12g outside [%.12g, %.12g]"
        (F.to_float x)
        (F.to_float lo)
        (F.to_float hi)
    | Invalid_log_argument { law; x; y } ->
      Format.fprintf
        fmt
        "non-positive argument for %s interpolation: x=%.12g y=%.12g"
        law
        (F.to_float x)
        (F.to_float y)
    | Non_positive_spacing { idx; x0; x1 } ->
      Format.fprintf
        fmt
        "non-positive TAB1 spacing at knot %d: x1=%.12g <= x0=%.12g"
        idx
        (F.to_float x1)
        (F.to_float x0)
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Endf_error x, Endf_error y -> Endf_record.equal x y
    | Invalid_interp_code x, Invalid_interp_code y -> x = y
    | Non_ascending_x x, Non_ascending_x y ->
      x.idx = y.idx && eq_f x.prev y.prev && eq_f x.cur y.cur
    | Empty_table, Empty_table -> true
    | Mismatched_xy_length x, Mismatched_xy_length y -> x.nx = y.nx && x.ny = y.ny
    | Invalid_nbt x, Invalid_nbt y -> x.idx = y.idx && x.nbt = y.nbt && x.np = y.np
    | Region_count_mismatch x, Region_count_mismatch y ->
      x.got = y.got && x.expected = y.expected
    | Out_of_range_query x, Out_of_range_query y ->
      eq_f x.x y.x && eq_f x.lo y.lo && eq_f x.hi y.hi
    | Invalid_log_argument x, Invalid_log_argument y ->
      x.law = y.law && eq_f x.x y.x && eq_f x.y y.y
    | Non_positive_spacing x, Non_positive_spacing y ->
      x.idx = y.idx && eq_f x.x0 y.x0 && eq_f x.x1 y.x1
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Mf2_resonance = struct
  (* types *)
  type t =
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
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | Endf_tab_error e -> Endf_tab.pp fmt e
    | Invalid_lru lru -> Format.fprintf fmt "invalid MF=2 LRU=%d (expected 1 or 2)" lru
    | Invalid_lrf lrf -> Format.fprintf fmt "invalid MF=2 LRF=%d" lrf
    | Unsupported_formalism lrf ->
      Format.fprintf
        fmt
        "unsupported MF=2 formalism LRF=%d (supported resolved formalisms: 1=SLBW, \
         2=MLBW, 3=Reich-Moore, 7=RML)"
        lrf
    | Unsupported_nro nro ->
      Format.fprintf fmt "unsupported MF=2 energy-dependent scattering radius NRO=%d" nro
    | Unsupported_l_value l ->
      Format.fprintf fmt "unsupported orbital angular momentum l=%d (supported: 0,1,2)" l
    | Negative_width { idx; width } ->
      Format.fprintf
        fmt
        "negative resonance width at index %d: %.12g"
        idx
        (F.to_float width)
    | Non_positive_resonance_energy e ->
      Format.fprintf fmt "non-positive resonance energy: %.12g eV" (F.to_float e)
    | Invalid_spin s -> Format.fprintf fmt "invalid target spin: %.12g" (F.to_float s)
    | Truncated_section msg -> Format.fprintf fmt "truncated MF=2 section: %s" msg
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Endf_error x, Endf_error y -> Endf_record.equal x y
    | Endf_tab_error x, Endf_tab_error y -> Endf_tab.equal x y
    | Invalid_lru x, Invalid_lru y -> x = y
    | Invalid_lrf x, Invalid_lrf y -> x = y
    | Unsupported_formalism x, Unsupported_formalism y -> x = y
    | Unsupported_nro x, Unsupported_nro y -> x = y
    | Unsupported_l_value x, Unsupported_l_value y -> x = y
    | Negative_width x, Negative_width y -> x.idx = y.idx && eq_f x.width y.width
    | Non_positive_resonance_energy x, Non_positive_resonance_energy y -> eq_f x y
    | Invalid_spin x, Invalid_spin y -> eq_f x y
    | Truncated_section x, Truncated_section y -> x = y
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Reconr = struct
  (* types *)
  type t =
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
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | Endf_tab_error e -> Endf_tab.pp fmt e
    | Mf2_error e -> Mf2_resonance.pp fmt e
    | Linearization_failed { energy_ev; err; tolerance } ->
      Format.fprintf
        fmt
        "RECONR linearization failed at E=%.12g eV: err=%.3e > tol=%.3e"
        (F.to_float energy_ev)
        (F.to_float err)
        (F.to_float tolerance)
    | Channel_closure_violation { energy_ev; total_b; sum_partials_b } ->
      Format.fprintf
        fmt
        "channel closure violated at E=%.12g eV: total=%.12g b != sum partials=%.12g b"
        (F.to_float energy_ev)
        (F.to_float total_b)
        (F.to_float sum_partials_b)
    | Negative_cross_section { energy_ev; sigma_b; channel } ->
      Format.fprintf
        fmt
        "negative cross section at E=%.12g eV in %s: %.12g b"
        (F.to_float energy_ev)
        channel
        (F.to_float sigma_b)
    | Empty_grid -> Format.pp_print_string fmt "empty reconstruction grid"
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Endf_error x, Endf_error y -> Endf_record.equal x y
    | Endf_tab_error x, Endf_tab_error y -> Endf_tab.equal x y
    | Mf2_error x, Mf2_error y -> Mf2_resonance.equal x y
    | Linearization_failed x, Linearization_failed y ->
      eq_f x.energy_ev y.energy_ev && eq_f x.err y.err && eq_f x.tolerance y.tolerance
    | Channel_closure_violation x, Channel_closure_violation y ->
      eq_f x.energy_ev y.energy_ev
      && eq_f x.total_b y.total_b
      && eq_f x.sum_partials_b y.sum_partials_b
    | Negative_cross_section x, Negative_cross_section y ->
      eq_f x.energy_ev y.energy_ev && eq_f x.sigma_b y.sigma_b && x.channel = y.channel
    | Empty_grid, Empty_grid -> true
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Broadr = struct
  (* types *)
  type t =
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
  let pp fmt = function
    | Invalid_temperature { t_ref_k; t_target_k } ->
      Format.fprintf
        fmt
        "invalid BROADR temperature pair: t_ref=%.6g K, t_target=%.6g K"
        (F.to_float t_ref_k)
        (F.to_float t_target_k)
    | Invalid_awr a -> Format.fprintf fmt "invalid BROADR AWR: %.6g" (F.to_float a)
    | Invalid_tolerance e ->
      Format.fprintf fmt "invalid BROADR tolerance: %.3e" (F.to_float e)
    | Empty_grid -> Format.pp_print_string fmt "empty BROADR energy grid"
    | Non_ascending_grid i ->
      Format.fprintf fmt "non-ascending BROADR energy grid at index %d" i
    | Reconr_error e -> Reconr.pp fmt e
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Invalid_temperature x, Invalid_temperature y ->
      eq_f x.t_ref_k y.t_ref_k && eq_f x.t_target_k y.t_target_k
    | Invalid_awr x, Invalid_awr y -> eq_f x y
    | Invalid_tolerance x, Invalid_tolerance y -> eq_f x y
    | Empty_grid, Empty_grid -> true
    | Non_ascending_grid x, Non_ascending_grid y -> x = y
    | Reconr_error x, Reconr_error y -> Reconr.equal x y
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Purr = struct
  (* types *)
  type t =
    | Invalid_config of string
    | Invalid_temperature of float#
    | Invalid_urr_params of string

  (* functions *)
  let pp fmt = function
    | Invalid_config s -> Format.fprintf fmt "invalid PURR config: %s" s
    | Invalid_temperature t ->
      Format.fprintf fmt "invalid PURR temperature: %.6g K" (F.to_float t)
    | Invalid_urr_params s -> Format.fprintf fmt "invalid URR parameters: %s" s
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Invalid_config x, Invalid_config y -> x = y
    | Invalid_temperature x, Invalid_temperature y -> eq_f x y
    | Invalid_urr_params x, Invalid_urr_params y -> x = y
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Mf456 = struct
  (* types *)
  type t =
    | Endf_error of Endf_record.t
    | Endf_tab_error of Endf_tab.t
    | Unsupported_law of
        { mf : int
        ; law : int
        }
    | Invalid_frame of int
    | Invalid_distribution of string

  (* functions *)
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | Endf_tab_error e -> Endf_tab.pp fmt e
    | Unsupported_law { mf; law } ->
      Format.fprintf fmt "unsupported MF=%d secondary law=%d" mf law
    | Invalid_frame lct -> Format.fprintf fmt "invalid MF=4/6 frame LCT=%d" lct
    | Invalid_distribution s -> Format.fprintf fmt "invalid secondary distribution: %s" s
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Endf_error x, Endf_error y -> Endf_record.equal x y
    | Endf_tab_error x, Endf_tab_error y -> Endf_tab.equal x y
    | Unsupported_law x, Unsupported_law y -> x.mf = y.mf && x.law = y.law
    | Invalid_frame x, Invalid_frame y -> x = y
    | Invalid_distribution x, Invalid_distribution y -> x = y
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Mf1_mt458 = struct
  (* types *)
  type t =
    | Truncated_section
    | Insufficient_list_entries of int
    | Endf_error of Endf_record.t

  (* functions *)
  let equal (a : t) (b : t) = a = b

  let pp fmt = function
    | Truncated_section -> Format.pp_print_string fmt "truncated MF=1/MT=458 section"
    | Insufficient_list_entries got ->
      Format.fprintf fmt "MF=1/MT=458 expected >= 18 LIST entries, got %d" got
    | Endf_error e -> Endf_record.pp fmt e
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Mf8_mt454_459 = struct
  (* types *)
  type t =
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
  let pp fmt = function
    | Invalid_le_plus_1 { le_plus_1; mt } ->
      Format.fprintf fmt "invalid LE+1=%d in MF=8/MT=%d" le_plus_1 mt
    | Invalid_incident_energy { energy_ev; mt } ->
      Format.fprintf
        fmt
        "invalid incident energy %g in MF=8/MT=%d"
        (F.to_float energy_ev)
        mt
    | Non_ascending_incident_energy { idx; mt } ->
      Format.fprintf
        fmt
        "non-ascending incident_energies_ev at idx %d in MF=8/MT=%d"
        idx
        mt
    | Invalid_nfp { nfp; mt; zai } ->
      Format.fprintf fmt "invalid NFP=%d in MF=8/MT=%d for ZAI %d" nfp mt zai
    | Negative_or_non_finite_yield { yield; mt } ->
      Format.fprintf
        fmt
        "negative or non-finite yield %g in MF=8/MT=%d"
        (F.to_float yield)
        mt
    | Endf_error e -> Endf_record.pp fmt e
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Invalid_le_plus_1 x, Invalid_le_plus_1 y -> x.le_plus_1 = y.le_plus_1 && x.mt = y.mt
    | Invalid_incident_energy x, Invalid_incident_energy y ->
      eq_f x.energy_ev y.energy_ev && x.mt = y.mt
    | Non_ascending_incident_energy x, Non_ascending_incident_energy y ->
      x.idx = y.idx && x.mt = y.mt
    | Invalid_nfp x, Invalid_nfp y -> x.nfp = y.nfp && x.mt = y.mt && x.zai = y.zai
    | Negative_or_non_finite_yield x, Negative_or_non_finite_yield y ->
      eq_f x.yield y.yield && x.mt = y.mt
    | Endf_error x, Endf_error y -> Endf_record.equal x y
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Mf8_mt457 = struct
  (* types *)
  type rtyp_error =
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

  type t =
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

  let pp_rtyp fmt = function
    | Non_positive_rtyp rtyp ->
      Format.fprintf fmt "non-positive ENDF RTYP=%.3f" (F.to_float rtyp)
    | Out_of_range_rfs rfs -> Format.fprintf fmt "out-of-range daughter isomer RFS=%d" rfs
    | Malformed_rtyp rtyp ->
      Format.fprintf fmt "malformed ENDF RTYP=%.3f" (F.to_float rtyp)
    | Unsupported_primary_code { rtyp; code } ->
      Format.fprintf
        fmt
        "unsupported ENDF RTYP=%.3f (primary code %d outside 1..7)"
        (F.to_float rtyp)
        code
    | Unsupported_digit { rtyp; digit } ->
      Format.fprintf fmt "unsupported ENDF RTYP=%.3f (digit '%c')" (F.to_float rtyp) digit
    | Invalid_target_nuclide { rtyp; z; a; isomer; cause } ->
      Format.fprintf
        fmt
        "RTYP=%.3f invalid target (Z=%d,A=%d,m=%d): %a"
        (F.to_float rtyp)
        z
        a
        isomer
        Nuclide_id.pp
        cause
  ;;

  let rtyp_to_string err = Format.asprintf "%a" pp_rtyp err

  (* functions *)
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | Invalid_ndk { ndk; zai } ->
      Format.fprintf fmt "invalid NDK=%d in MF=8/MT=457 for ZAI %d" ndk zai
    | Negative_branching_ratio zai ->
      Format.fprintf fmt "negative branching ratio for ZAI %d" zai
    | Branching_sum_deviation { zai; br_sum; dev } ->
      Format.fprintf
        fmt
        "ZAI %d decay branching sum %.12g != 1.0 (deviation %.3e > 1e-3)"
        zai
        (F.to_float br_sum)
        (F.to_float dev)
  ;;

  let equal_rtyp (a : rtyp_error) (b : rtyp_error) =
    match a, b with
    | Non_positive_rtyp x, Non_positive_rtyp y -> eq_f x y
    | Out_of_range_rfs x, Out_of_range_rfs y -> x = y
    | Malformed_rtyp x, Malformed_rtyp y -> eq_f x y
    | Unsupported_primary_code x, Unsupported_primary_code y ->
      eq_f x.rtyp y.rtyp && x.code = y.code
    | Unsupported_digit x, Unsupported_digit y -> eq_f x.rtyp y.rtyp && x.digit = y.digit
    | Invalid_target_nuclide x, Invalid_target_nuclide y ->
      eq_f x.rtyp y.rtyp
      && x.z = y.z
      && x.a = y.a
      && x.isomer = y.isomer
      && Nuclide_id.equal x.cause y.cause
    | _, _ -> false
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Endf_error x, Endf_error y -> Endf_record.equal x y
    | Invalid_ndk x, Invalid_ndk y -> x.ndk = y.ndk && x.zai = y.zai
    | Negative_branching_ratio x, Negative_branching_ratio y -> x = y
    | Branching_sum_deviation x, Branching_sum_deviation y ->
      x.zai = y.zai && eq_f x.br_sum y.br_sum && eq_f x.dev y.dev
    | _, _ -> false
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Errorr = struct
  (* types *)
  type section =
    { mat : int
    ; mf : int
    ; mt : int
    }

  type t =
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

  let pp_section fmt s = Format.fprintf fmt "MAT %d MF%d/MT%d" s.mat s.mf s.mt

  (* functions *)
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | List_runs_into_next_section { section; npl; next } ->
      Format.fprintf
        fmt
        "%a: LIST of %d values runs into %a"
        pp_section
        section
        npl
        pp_section
        next
    | Group_count_mismatch { section; got; expected } ->
      Format.fprintf
        fmt
        "%a: %d group values, expected NGN=%d"
        pp_section
        section
        got
        expected
    | Truncated_group_structure section ->
      Format.fprintf fmt "%a: truncated group-structure record" pp_section section
    | Invalid_ngn { section; ngn } ->
      Format.fprintf fmt "%a: invalid NGN=%d" pp_section section ngn
    | Bounds_count_mismatch { section; got; expected } ->
      Format.fprintf
        fmt
        "%a: %d group bounds, expected NGN+1=%d"
        pp_section
        section
        got
        expected
    | Invalid_za_awr { section; za; awr } ->
      Format.fprintf
        fmt
        "%a: invalid ZA=%d / AWR=%g"
        pp_section
        section
        za
        (F.to_float awr)
    | Non_ascending_group_bounds section ->
      Format.fprintf
        fmt
        "%a: group bounds are not finite, non-negative and strictly ascending"
        pp_section
        section
    | Unclosed_covariance_matrix { section; mat1; mt1; ngn } ->
      Format.fprintf
        fmt
        "%a partner MAT1=%d MT1=%d: covariance matrix not closed by row IG=NGN=%d"
        pp_section
        section
        mat1
        mt1
        ngn
    | Row_ng2_mismatch { section; mat1; mt1; ig; ng2; npl } ->
      Format.fprintf
        fmt
        "%a partner MAT1=%d MT1=%d: row IG=%d has NG2=%d but NPL=%d"
        pp_section
        section
        mat1
        mt1
        ig
        ng2
        npl
    | Row_out_of_order { section; mat1; mt1; ig; prev_ig; ngn } ->
      Format.fprintf
        fmt
        "%a partner MAT1=%d MT1=%d: row IG=%d out of order (previous %d, NGN=%d)"
        pp_section
        section
        mat1
        mt1
        ig
        prev_ig
        ngn
    | Row_columns_out_of_range { section; mat1; mt1; ig; col_lo; col_hi; ngn } ->
      Format.fprintf
        fmt
        "%a partner MAT1=%d MT1=%d: row IG=%d columns %d..%d outside 1..%d"
        pp_section
        section
        mat1
        mt1
        ig
        col_lo
        col_hi
        ngn
    | Negative_nk { section; nk } ->
      Format.fprintf fmt "%a: negative NK=%d" pp_section section nk
    | Trailing_records_after_partners { section; nk } ->
      Format.fprintf
        fmt
        "%a: records follow the NK=%d partner subsections"
        pp_section
        section
        nk
    | Missing_partner_subsection { section; index; nk } ->
      Format.fprintf
        fmt
        "%a: partner subsection %d of NK=%d missing"
        pp_section
        section
        index
        nk
    | Partner_ngn_mismatch { section; mat1; mt1; got; expected } ->
      Format.fprintf
        fmt
        "%a: partner MAT1=%d MT1=%d has NGN=%d, expected %d"
        pp_section
        section
        mat1
        mt1
        got
        expected
    | Multiple_materials { mat; prev_mat } ->
      Format.fprintf
        fmt
        "ERRORR tape holds a second material (MAT %d after MAT %d); one material per \
         tape is supported"
        mat
        prev_mat
    | Section_before_mf1_mt451 section ->
      Format.fprintf fmt "%a precedes the MF1/MT451 group structure" pp_section section
    | Duplicate_group_structure section ->
      Format.fprintf fmt "%a: duplicate group structure" pp_section section
    | Duplicate_section section ->
      Format.fprintf fmt "%a: duplicate section" pp_section section
    | Duplicate_cov_block { section; mt; mt1 } ->
      Format.fprintf
        fmt
        "%a: duplicate covariance block (MT %d, MT1 %d)"
        pp_section
        section
        mt
        mt1
    | Missing_mf1_mt451 ->
      Format.pp_print_string
        fmt
        "no MF1/MT451 record: empty tape or not an NJOY ERRORR output tape"
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Invalid_za_awr x, Invalid_za_awr y ->
      x.section = y.section && x.za = y.za && eq_f x.awr y.awr
    | Invalid_za_awr _, _ | _, Invalid_za_awr _ -> false
    | x, y -> x = y
  ;;

  let to_string err = Format.asprintf "%a" pp err
end

module Gendf = struct
  (* types *)
  type t =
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
  let pp fmt = function
    | Endf_error e -> Endf_record.pp fmt e
    | Invalid_nz { nz; mat } ->
      Format.fprintf fmt "invalid NZ=%d in GENDF MF=1/MT=451 HEAD (MAT=%d)" nz mat
    | Invalid_ntw { ntw; mat } ->
      Format.fprintf fmt "invalid NTW=%d in GENDF MF=1/MT=451 HEAD (MAT=%d)" ntw mat
    | Invalid_ngn { ngn; mat } ->
      Format.fprintf fmt "invalid NGN=%d in GENDF MAT=%d" ngn mat
    | Short_mf1_mt451_list { len; ntw; nz; ngn } ->
      Format.fprintf
        fmt
        "GENDF MF=1/MT=451 LIST length %d < ntw(%d)+nz(%d)+ngn(%d)+1"
        len
        ntw
        nz
        ngn
    | Invalid_section_head { mf; mt; nl; nz; mat } ->
      Format.fprintf fmt "invalid MF=%d/MT=%d HEAD NL=%d NZ=%d (MAT=%d)" mf mt nl nz mat
    | Invalid_mf3_fission_ng2 { mt; ng2 } ->
      Format.fprintf
        fmt
        "MF=3/MT=%d expected >= 3 slots (flux/dntc, nu, sig_f), got NG2=%d"
        mt
        ng2
    | Empty_temp_block_list ->
      Format.pp_print_string fmt "cannot merge empty list of GENDF temperature blocks"
    | Non_ascending_temperature { mat; temp_cur_k; temp_prev_k } ->
      Format.fprintf
        fmt
        "GENDF MAT=%d duplicate/non-ascending temperature %.6g K vs %.6g K"
        mat
        (F.to_float temp_cur_k)
        (F.to_float temp_prev_k)
    | Mismatched_group_count { mat; got; expected } ->
      Format.fprintf
        fmt
        "GENDF MAT=%d mismatched group count across temperatures (%d vs %d)"
        mat
        got
        expected
    | Mismatched_sigma0_length { mat; got; expected } ->
      Format.fprintf
        fmt
        "GENDF MAT=%d mismatched sigma0 grid length across temperatures (%d vs %d)"
        mat
        got
        expected
    | Mismatched_energy_bound { mat; idx } ->
      Format.fprintf
        fmt
        "GENDF MAT=%d energy_bounds mismatch across temperatures at k=%d"
        mat
        idx
    | Mismatched_sigma0_value { mat; idx } ->
      Format.fprintf
        fmt
        "GENDF MAT=%d sigma0_b mismatch across temperatures at is=%d"
        mat
        idx
    | Invalid_sigma_inf { zai; sigma_inf; rx_name; g } ->
      Format.fprintf
        fmt
        "GENDF ZAI %d invalid sigma_inf=%.12g for %s at g=%d"
        zai
        (F.to_float sigma_inf)
        rx_name
        g
    | Invalid_sigma { zai; sigma; rx_name; t_idx; s0_idx; g } ->
      Format.fprintf
        fmt
        "GENDF ZAI %d invalid sigma=%.12g for %s at T_idx=%d s0_idx=%d g=%d"
        zai
        (F.to_float sigma)
        rx_name
        t_idx
        s0_idx
        g
    | Invalid_f_factor { zai; ratio; sigma; sigma_inf; rx_name; t_idx; s0_idx; g } ->
      Format.fprintf
        fmt
        "GENDF ZAI %d invalid f-factor ratio %.12g (sigma=%.12g, sigma_inf=%.12g) for %s \
         at T_idx=%d s0_idx=%d g=%d"
        zai
        (F.to_float ratio)
        (F.to_float sigma)
        (F.to_float sigma_inf)
        rx_name
        t_idx
        s0_idx
        g
  ;;

  let equal (a : t) (b : t) =
    match a, b with
    | Non_ascending_temperature x, Non_ascending_temperature y ->
      x.mat = y.mat && eq_f x.temp_cur_k y.temp_cur_k && eq_f x.temp_prev_k y.temp_prev_k
    | Invalid_sigma_inf x, Invalid_sigma_inf y ->
      x.zai = y.zai && eq_f x.sigma_inf y.sigma_inf && x.rx_name = y.rx_name && x.g = y.g
    | Invalid_sigma x, Invalid_sigma y ->
      x.zai = y.zai
      && eq_f x.sigma y.sigma
      && x.rx_name = y.rx_name
      && x.t_idx = y.t_idx
      && x.s0_idx = y.s0_idx
      && x.g = y.g
    | Invalid_f_factor x, Invalid_f_factor y ->
      x.zai = y.zai
      && eq_f x.ratio y.ratio
      && eq_f x.sigma y.sigma
      && eq_f x.sigma_inf y.sigma_inf
      && x.rx_name = y.rx_name
      && x.t_idx = y.t_idx
      && x.s0_idx = y.s0_idx
      && x.g = y.g
    | ( ( Non_ascending_temperature _
        | Invalid_sigma_inf _
        | Invalid_sigma _
        | Invalid_f_factor _ )
      , _ )
    | ( _
      , ( Non_ascending_temperature _
        | Invalid_sigma_inf _
        | Invalid_sigma _
        | Invalid_f_factor _ ) ) -> false
    | x, y -> x = y
  ;;

  let to_string err = Format.asprintf "%a" pp err
end
