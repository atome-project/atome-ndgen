(* SPDX-License-Identifier: MIT *)

(** Multigroup relative covariances (bundle schema 2.0.0) from NJOY ERRORR tapes.

    Per nuclide, the reactions kept are, in matrix order: elastic (2), inelastic (4),
    (n,2n) (16), fission (18), capture (102), then nubar (452 when present, else prompt
    nubar 456), then the prompt fission spectrum ([Errorr.chi_mt] = 1018, from MF35/MT18).
    A reaction is present when its diagonal block is on a tape; every other reaction is
    dropped (and reported). The matrix [C] of order [N = R * G] (index [r * G + g], group
    0 = highest energy) is assembled from the diagonal blocks and the cross blocks between
    kept reactions (an ERRORR block of MT1 > MT also fills its mirror), symmetrized
    ([(C + C^T) / 2]), projected on the PSD cone by clipping the negative eigenvalues, and
    factored by a lower-triangular [L] with [L L^T = C_clip]. The low-level linear algebra
    (eigendecomposition, PSD clip, Cholesky/LQ factoring) lives in [Covariance_numeric]. *)

open Atome_units
open Atome_endf
open Types
open Atome_error.Covariance
open Import
module N = Covariance_numeric

(* Re-export the low-level numeric API (including [F]) so [Covariance] remains the single
   public entry point for covariance operations. *)
include Covariance_numeric

(* - constants section - *)

(** Canonical reaction MTs assembled before nubar (452/456) and chi (1018): elastic (2),
    inelastic (4), (n,2n) (16), fission (18), capture (102). *)
let primary_reactions = [ 2; 4; 16; 18; 102 ]

(* - types section - *)

type nuclide_report =
  { cov : nuclide_covariance
  ; dropped : int list (** present reactions not kept *)
  ; n_negative : int
  ; min_eigenvalue : float
  ; factor_cholesky : bool (** [false]: QR fallback, see [factor_of_clip] *)
  ; zero_pivots : int
  ; llt_max_abs_err : float
  }

(* - internal helpers section - *)

(** Matrix order of the present reactions (see the module documentation). *)
let reaction_order (present : int list) =
  let has mt = List.mem mt present in
  List.filter has primary_reactions
  @ (if has 452 then [ 452 ] else if has 456 then [ 456 ] else [])
  @ if has Errorr.chi_mt then [ Errorr.chi_mt ] else []
;;

let int_list_to_string l = "[" ^ String.concat "; " (List.map string_of_int l) ^ "]"

(** Logs one ERRORR parser note: individually skipped other-material partners and unused
    sections are routine (their count is logged at info per tape); an MF35 partner that is
    not the MT18 fission spectrum is worth an info line of its own. *)
let log_tape_warning ~log ~path (w : Errorr.warning) =
  match w with
  | Skipped_partner { mat; mf; mt; mat1; mt1; reason = Other_material } ->
    [%log.t.debug
      log
        "ERRORR partner skipped (other material)"
        ~tape:(path : string)
        (mat : int)
        (mf : int)
        (mt : int)
        (mat1 : int)
        (mt1 : int)]
  | Skipped_partner { mat; mf; mt; mat1; mt1; reason = Not_fission_spectrum } ->
    [%log.t.info
      log
        "ERRORR MF35 partner skipped (not a fission spectrum)"
        ~tape:(path : string)
        (mat : int)
        (mf : int)
        (mt : int)
        (mat1 : int)
        (mt1 : int)]
  | Section_skipped { mat; mf; mt } ->
    [%log.t.debug
      log
        "ERRORR section skipped (not used by Atome)"
        ~tape:(path : string)
        (mat : int)
        (mf : int)
        (mt : int)]
;;

(* - functions section - *)

(* ERRORR covariance assembly *)

(* Pre-assembled per-nuclide covariance matrix ready for parallel PSD clip & factoring.
   All fields are immutable so [Par.map] can distribute [O(N^3)] eigen/factor work across
   OxCaml domains with static mode safety. *)
type prepared_nuclide =
  { p_zai : Nuclide_id.t
  ; p_zai_i : int
  ; p_kept : int iarray
  ; p_g : int
  ; p_c : float iarray
  ; p_dropped : int list
  }

let prepare_nuclide ~zai ~(energy_bounds_ev : float array) tapes
  : (prepared_nuclide option * int list, Atome_error.Covariance.t) result
  =
  let g = Array.length energy_bounds_ev - 1 in
  let zai_i = Nuclide_id.to_int zai in
  let grid_error =
    List.find_map
      (fun (path, (t : Errorr.tape)) ->
        if t.num_groups <> g
        then Some (Ngn_mismatch { path; zai = zai_i; got = t.num_groups; expected = g })
        else (
          let mutable bad = None in
          for k = g downto 0 do
            let e0 = energy_bounds_ev.(k) in
            let ek = t.energy_bounds_ev.(k) in
            if Float.abs (ek -. e0) > 1e-4 *. Float.max 1e-12 (Float.abs e0)
            then
              bad
              <- Some
                   (Energy_bound_mismatch
                      { path
                      ; zai = zai_i
                      ; idx = k
                      ; got_ev = F.of_float ek
                      ; expected_ev = F.of_float e0
                      })
          done;
          bad))
      tapes
  in
  match grid_error with
  | Some e -> Error e
  | None ->
    (* Canonical blocks (a, b) with a <= b, rows = groups of a, columns = groups of b. *)
    let tbl : (int * int, float array) Hashtbl.t = Hashtbl.create 64 in
    let dup =
      List.find_map
        (fun (path, (t : Errorr.tape)) ->
          List.find_map
            (fun (b : Errorr.cov_block) ->
              let key, m =
                if b.mt <= b.mt1
                then (b.mt, b.mt1), b.matrix
                else (b.mt1, b.mt), N.transpose b.matrix g
              in
              if Hashtbl.mem tbl key
              then
                Some
                  (Duplicate_cov_block { path; zai = zai_i; mt1 = fst key; mt2 = snd key })
              else if Array.exists
                        (fun x -> not (x > Float.neg_infinity && x < Float.infinity))
                        m
              then
                Some
                  (Non_finite_cov_block
                     { path; zai = zai_i; mt1 = fst key; mt2 = snd key })
              else (
                Hashtbl.replace tbl key m;
                None))
            t.blocks)
        tapes
    in
    (match dup with
     | Some e -> Error e
     | None ->
       let present =
         Hashtbl.fold (fun (a, b) _ acc -> if a = b then a :: acc else acc) tbl []
         |> List.sort_uniq compare
       in
       let kept = reaction_order present in
       let dropped = List.filter (fun mt -> not (List.mem mt kept)) present in
       (match kept with
        | [] -> Ok (None, dropped)
        | _ ->
          let r = List.length kept in
          let n = r * g in
          let kept_arr = Array.of_list kept in
          let index mt =
            let rec find i =
              if i >= r then None else if kept_arr.(i) = mt then Some i else find (i + 1)
            in
            find 0
          in
          let c = Array.make (n * n) 0.0 in
          Hashtbl.iter
            (fun (a, b) m ->
              match index a, index b with
              | Some ra, Some rb ->
                for g1 = 0 to g - 1 do
                  for g2 = 0 to g - 1 do
                    let x = m.((g1 * g) + g2) in
                    let i = (ra * g) + g1 in
                    let j = (rb * g) + g2 in
                    c.((i * n) + j) <- x;
                    if ra <> rb then c.((j * n) + i) <- x
                  done
                done
              | _ -> ())
            tbl;
          N.symmetrize_inplace c n;
          let mutable max_diag = 0.0 in
          for i = 0 to n - 1 do
            max_diag <- Float.max max_diag (Float.abs c.((i * n) + i))
          done;
          let mutable neg = None in
          for i = n - 1 downto 0 do
            let d = c.((i * n) + i) in
            if d < -1e-9 *. max_diag then neg <- Some (i, d)
          done;
          (match neg with
           | Some (i, d) ->
             Error
               (Negative_relative_variance
                  { zai = zai_i
                  ; variance = F.of_float d
                  ; mt = kept_arr.(i / g)
                  ; group = i mod g
                  ; max_diag = F.of_float max_diag
                  })
           | None ->
             Ok
               ( Some
                   { p_zai = zai
                   ; p_zai_i = zai_i
                   ; p_kept = Iarray.of_array kept_arr
                   ; p_g = g
                   ; p_c = Iarray.of_array c
                   ; p_dropped = dropped
                   }
               , dropped ))))
;;

let factor_prepared (p : prepared_nuclide)
  : (nuclide_report, Atome_error.Covariance.t) result
  =
  let kept_arr = Iarray.to_array p.p_kept in
  let n = Array.length kept_arr * p.p_g in
  let c = Iarray.to_array p.p_c in
  match N.psd_clip c n with
  | Error _ as e -> e
  | Ok cl ->
    let f = N.factor_of_clip cl n in
    let clip_max_diag = N.max_diagonal cl.clipped n in
    if not (f.llt_max_abs_err <= 1e-10 *. clip_max_diag)
    then
      Error
        (Factor_residual_too_large
           { zai = p.p_zai_i
           ; max_err = F.of_float f.llt_max_abs_err
           ; max_diag = F.of_float clip_max_diag
           })
    else
      Ok
        { cov =
            { zai = p.p_zai
            ; reactions = kept_arr
            ; n_groups = p.p_g
            ; rel_cov = cl.clipped
            ; factor = f.l
            ; clip_frobenius_rel = cl.frobenius_rel
            }
        ; dropped = p.p_dropped
        ; n_negative = cl.n_negative
        ; min_eigenvalue = cl.min_eigenvalue
        ; factor_cholesky = f.cholesky
        ; zero_pivots = f.zero_pivots
        ; llt_max_abs_err = f.llt_max_abs_err
        }
;;

(** The covariance of nuclide [zai] from its ERRORR tapes [(path, tape)]: [Ok None] when
    no kept reaction is present. [energy_bounds_ev] are the bundle bounds (descending). *)
let assemble_nuclide ~zai ~(energy_bounds_ev : float array) tapes =
  match prepare_nuclide ~zai ~energy_bounds_ev tapes with
  | Error _ as e -> e
  | Ok (None, dropped) -> Ok (None, dropped)
  | Ok (Some p, dropped) ->
    (match factor_prepared p with
     | Error _ as e -> e
     | Ok rep -> Ok (Some rep, dropped))
;;

(** Covariances of the bundle nuclides [nuclide_zais] from parsed ERRORR tapes
    [(path, tape)], in ascending ZAI. The ZAI of a tape is its ZA with the LISO that
    [mat_liso] (MAT -> LISO, as for the GENDF tapes) gives its MAT, 0 by default. Skipped
    blocks, dropped reactions and the clip / factor statistics go to [log] as structured
    entries (warn when the PSD clip changed the matrix or no covariance is written). *)
let covariances_of_tapes
  ?(log = Atome_log.noop)
  ~(energy_bounds_ev : float array)
  ~(nuclide_zais : int list)
  ?(mat_liso = [])
  (tapes : (string * Errorr.tape) list)
  : (nuclide_covariance array, Atome_error.Covariance.t) result
  =
  let by_zai : (int, Nuclide_id.t * (string * Errorr.tape) list) Hashtbl.t =
    Hashtbl.create 16
  in
  let rec collect_tapes = function
    | [] -> Ok ()
    | (path, (t : Errorr.tape)) :: rest ->
      let liso = Option.value (List.assoc_opt t.mat mat_liso) ~default:0 in
      (match Endf_record.za_liso_to_nuclide_id ~za:t.za ~liso with
       | Error cause -> Error (Tape_endf_error { path; cause })
       | Ok zai ->
         let z = Nuclide_id.to_int zai in
         if not (List.mem z nuclide_zais)
         then Error (Unknown_bundle_nuclide { path; zai = z; za = t.za; mat = t.mat })
         else (
           List.iter (log_tape_warning ~log ~path) t.warnings;
           if t.other_material_blocks > 0
           then
             [%log.t.info
               log
                 "ERRORR other-material partner blocks ignored"
                 ~tape:(path : string)
                 ~mat:(t.mat : int)
                 ~blocks:(t.other_material_blocks : int)];
           let prev =
             match Hashtbl.find_opt by_zai z with
             | Some (_, l) -> l
             | None -> []
           in
           Hashtbl.replace by_zai z (zai, (path, t) :: prev);
           collect_tapes rest))
  in
  match collect_tapes tapes with
  | Error _ as e -> e
  | Ok () ->
    let zais = Hashtbl.fold (fun z _ acc -> z :: acc) by_zai [] |> List.sort compare in
    let rec prepare_all acc = function
      | [] -> Ok (List.rev acc)
      | z :: rest ->
        let zai, ts_rev = Hashtbl.find by_zai z in
        (match prepare_nuclide ~zai ~energy_bounds_ev (List.rev ts_rev) with
         | Error _ as e -> e
         | Ok (p_opt, dropped) -> prepare_all ((z, p_opt, dropped) :: acc) rest)
    in
    (match prepare_all [] zais with
     | Error _ as e -> e
     | Ok prepared ->
       let to_factor = List.filter_map (fun (_, p_opt, _) -> p_opt) prepared in
       let factored = Par.map factor_prepared (Iarray.of_list to_factor) in
       let rec loop fi acc = function
         | [] -> Ok (Array.of_list (List.rev acc))
         | (z, None, dropped) :: rest ->
           let present_mts = int_list_to_string dropped in
           [%log.t.warn
             log
               "no covariance written: no supported reaction in the ERRORR tapes"
               ~zai:(z : int)
               (present_mts : string)];
           loop fi acc rest
         | (z, Some _, _) :: rest ->
           (match factored.(fi) with
            | Error exn -> raise exn
            | Ok (Error e) -> Error e
            | Ok (Ok rep) ->
              let reactions = int_list_to_string (Array.to_list rep.cov.reactions) in
              let groups = rep.cov.n_groups in
              let order = Array.length rep.cov.reactions * groups in
              let dropped_mts = int_list_to_string rep.dropped in
              let n_negative = rep.n_negative in
              let min_eigenvalue = rep.min_eigenvalue in
              let frobenius_rel = rep.cov.clip_frobenius_rel in
              let factor =
                if rep.factor_cholesky
                then "semidefinite_cholesky"
                else "qr_of_eigen_sqrt"
              in
              let zero_pivots = rep.zero_pivots in
              let llt_max_abs_err = rep.llt_max_abs_err in
              if n_negative > 0
              then
                [%log.t.warn
                  log
                    "covariance assembled with PSD clip"
                    ~zai:(z : int)
                    (reactions : string)
                    (groups : int)
                    (order : int)
                    (dropped_mts : string)
                    (n_negative : int)
                    (min_eigenvalue : float)
                    (frobenius_rel : float)
                    (factor : string)
                    (zero_pivots : int)
                    (llt_max_abs_err : float)]
              else
                [%log.t.info
                  log
                    "covariance assembled"
                    ~zai:(z : int)
                    (reactions : string)
                    (groups : int)
                    (order : int)
                    (dropped_mts : string)
                    (factor : string)
                    (zero_pivots : int)
                    (llt_max_abs_err : float)];
              loop (fi + 1) (rep.cov :: acc) rest)
       in
       loop 0 [] prepared)
;;

(** [covariances_of_tapes] of the ERRORR tapes at [paths] (parse errors name the file).
    Independent ERRORR tapes are parsed in parallel across OxCaml domains and replayed in
    deterministic input order. *)
let covariances_of_files
  ?log
  ~energy_bounds_ev
  ~nuclide_zais
  ?mat_liso
  (paths : string list)
  =
  let outcomes = Par.map Errorr.parse_file (Iarray.of_list paths) in
  let rec collect i acc = function
    | [] -> Ok (List.rev acc)
    | p :: rest ->
      (match outcomes.(i) with
       | Error exn -> raise exn
       | Ok (Error cause) -> Error (Tape_parse_error { path = p; cause })
       | Ok (Ok t) -> collect (i + 1) ((p, t) :: acc) rest)
  in
  match collect 0 [] paths with
  | Error _ as e -> e
  | Ok tapes -> covariances_of_tapes ?log ~energy_bounds_ev ~nuclide_zais ?mat_liso tapes
;;

(** Attaches [/uq/covariances] (and compatible [pin_form_factors] when [base] carries
    none) from [cov_source] onto [base], upgrading the bundle to Schema 2.0.0 without
    modifying any cross-section, branch, or SPH dataset of [base]. *)
let attach_covariances ~(base : Types.bundle) ~(cov_source : Types.bundle)
  : (Types.bundle, Atome_error.Covariance.t) result
  =
  if Array.length cov_source.covariances = 0
  then Error Attach_empty_source
  else (
    let eb_base = base.meta.energy_bounds_ev in
    let eb_cov = cov_source.meta.energy_bounds_ev in
    let g_base = Array.length eb_base - 1 in
    let g_cov = Array.length eb_cov - 1 in
    if g_base <= 0 || g_base <> g_cov
    then Error (Attach_group_count_mismatch { base_groups = g_base; cov_groups = g_cov })
    else (
      let rec check_bounds i =
        if i >= Array.length eb_base
        then Ok ()
        else (
          let a = Units.to_float eb_base.(i) in
          let b = Units.to_float eb_cov.(i) in
          let scale = Float.max 1e-30 (Float.max (Float.abs a) (Float.abs b)) in
          if Float.abs (a -. b) <= 1e-6 *. scale
          then check_bounds (i + 1)
          else
            Error
              (Attach_energy_bound_mismatch
                 { idx = i; base_ev = F.of_float a; cov_ev = F.of_float b }))
      in
      match check_bounds 0 with
      | Error _ as e -> e
      | Ok () ->
        let base_zais =
          Array.to_list base.nuclides
          |> List.map (fun (n : Types.nuclide_data) -> Nuclide_id.to_int n.zai)
        in
        let rec check_covs i =
          if i >= Array.length cov_source.covariances
          then Ok ()
          else (
            let c = cov_source.covariances.(i) in
            let z = Nuclide_id.to_int c.zai in
            if c.n_groups <> g_base
            then
              Error
                (Attach_cov_group_mismatch
                   { zai = z; got = c.n_groups; expected = g_base })
            else if not (List.mem z base_zais)
            then Error (Attach_unknown_zai z)
            else check_covs (i + 1))
        in
        (match check_covs 0 with
         | Error _ as e -> e
         | Ok () ->
           let covs = Array.copy cov_source.covariances in
           Array.sort
             (fun (a : Types.nuclide_covariance) (b : Types.nuclide_covariance) ->
               compare (Nuclide_id.to_int a.zai) (Nuclide_id.to_int b.zai))
             covs;
           let copied_pins =
             Array.length base.pin_form_factors = 0
             && Array.length cov_source.pin_form_factors > 0
           in
           let pin_form_factors =
             if copied_pins
             then
               Array.to_list cov_source.pin_form_factors
               |> List.filter (fun (reg_id, _) ->
                 Array.exists (String.equal reg_id) base.meta.region_ids)
               |> Array.of_list
             else base.pin_form_factors
           in
           let lib_id =
             let id = base.meta.library_id in
             if Checks.contains_substring ~haystack:id ~needle:"+COV"
                || Checks.contains_substring ~haystack:id ~needle:"-COV"
             then id
             else id ^ "+COV"
           in
           let openmc_version =
             let v = String.trim base.meta.openmc_version in
             if Array.length pin_form_factors > Array.length base.pin_form_factors
                && (v = "" || String.equal (String.lowercase_ascii v) "none")
             then cov_source.meta.openmc_version
             else base.meta.openmc_version
           in
           Ok
             { base with
               meta = { base.meta with library_id = lib_id; openmc_version }
             ; pin_form_factors
             ; covariances = covs
             ; thermal_scattering = cov_source.thermal_scattering
             })))
;;
