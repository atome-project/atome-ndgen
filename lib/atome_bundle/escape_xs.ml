(* SPDX-License-Identifier: MIT *)

open Types
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Escape_xs

(* - internal helpers section - *)

let[@cold] err_invalid_radii (r_in_cm : float#) (r_fo_cm : float#) : ('a, E.t) result =
  Error (E.Invalid_annular_radii { r_in_cm; r_fo_cm })
;;

let[@cold] err_empty_grid n_reg n_groups : ('a, E.t) result =
  Error (E.Empty_grid { n_reg; n_groups })
;;

let[@cold] err_invalid_bell b : ('a, E.t) result =
  Error (E.Invalid_bell_factor (F.of_float b))
;;

let[@cold] err_dancoff_length got expected : ('a, E.t) result =
  Error (E.Dancoff_length_mismatch { got; expected })
;;

(* - functions section - *)

(** Zero-allocation annular mean chord kernel (ATOME-SPEC-01 Eq. 3.6) returning
    [(status, l_bar)] directly in unboxed GPR + FP registers. *)
let[@zero_alloc strict] mean_chord_annular_u ~(r_in_cm : float#) ~(r_fo_cm : float#)
  : #(Atome_error.Annulus_status.t * float#)
  =
  if (not (F.is_finite r_in_cm))
     || (not (F.is_finite r_fo_cm))
     || F.compare r_in_cm #0.0 < 0
     || F.compare r_fo_cm r_in_cm <= 0
  then #(Atome_error.Annulus_status.Invalid_radii, #0.0)
  else (
    let num = F.sub (F.mul r_fo_cm r_fo_cm) (F.mul r_in_cm r_in_cm) in
    #(Atome_error.Annulus_status.Ok, F.div (F.mul #2.0 num) r_fo_cm))
;;

(** Annular fuel pellet mean chord length referred to outer surface [cm] (ATOME-SPEC-01
    Eq. 3.6): l_bar = 4 * V_fuel / S_outer = 2 * (r_fo^2 - r_in^2) / r_fo. *)
let mean_chord_annular_cm ~r_in_cm ~r_fo_cm =
  let r_in_u = F.of_float r_in_cm in
  let r_fo_u = F.of_float r_fo_cm in
  let #(status, lbar) = mean_chord_annular_u ~r_in_cm:r_in_u ~r_fo_cm:r_fo_u in
  match status with
  | Atome_error.Annulus_status.Ok -> Ok (F.to_float lbar)
  | Atome_error.Annulus_status.Invalid_radii -> err_invalid_radii r_in_u r_fo_u
;;

(** Computes lattice escape cross-sections Sigma_[{e,r,g}] [cm^-1] via Wigner-Bell-Dancoff
    rational equivalence (ATOME-SPEC-01 Eq. 3.6). *)
let compute_escape_xs ~bell_factor ~mean_chord_cm ~dancoff ~n_groups =
  let n_reg = Array.length mean_chord_cm in
  if n_reg <= 0 || n_groups <= 0
  then err_empty_grid n_reg n_groups
  else if not (bell_factor > 0.0 && bell_factor < Float.infinity)
  then err_invalid_bell bell_factor
  else if Array.length dancoff <> n_reg * n_groups
  then err_dancoff_length (Array.length dancoff) (n_reg * n_groups)
  else (
    let sigma_e_cm_inv = Array.make (n_reg * n_groups) 0.0 in
    let mutable err = None in
    for r = 0 to n_reg - 1 do
      if Option.is_none err
      then (
        let lbar = mean_chord_cm.(r) in
        if not (lbar > 0.0 && lbar < Float.infinity)
        then
          err <- Some (E.Invalid_mean_chord { reg = r; mean_chord_cm = F.of_float lbar })
        else
          for g = 0 to n_groups - 1 do
            if Option.is_none err
            then (
              let idx = (r * n_groups) + g in
              let c = dancoff.(idx) in
              if not (c >= 0.0 && c <= 1.0)
              then
                err
                <- Some
                     (E.Dancoff_out_of_range
                        { reg = r; group = g; dancoff = F.of_float c })
              else (
                let denom = 1.0 +. ((bell_factor -. 1.0) *. c) in
                if not (denom > 0.0)
                then err <- Some (E.Non_positive_denominator { reg = r; group = g })
                else sigma_e_cm_inv.(idx) <- bell_factor /. lbar *. ((1.0 -. c) /. denom)))
          done)
    done;
    match err with
    | Some e -> Error e
    | None -> Ok { bell_factor; mean_chord_cm; dancoff; sigma_e_cm_inv })
;;

(** Sauer (1963) Dancoff factor for a square pin lattice with optional clad/gap
    transmission attenuation. Returns a value clamped strictly into [[0.0, 0.999]]. *)
let sauer_dancoff_square
  ~fuel_radius_cm
  ~clad_outer_cm
  ~pitch_cm
  ~sigma_mod_cm_inv
  ~sigma_clad_cm_inv
  : float
  =
  let r_f = Float.max 1e-6 fuel_radius_cm in
  let r_c = Float.max r_f clad_outer_cm in
  let p = Float.max (2.0 *. r_c *. 1.001) pitch_cm in
  let area_mod = (p *. p) -. (Float.pi *. r_c *. r_c) in
  let l_mod = 2.0 *. area_mod /. (Float.pi *. r_c) in
  let tau = Float.max 0.0 (sigma_mod_cm_inv *. l_mod) in
  let g_geom = (Float.sqrt (Float.pi *. 0.25) *. p /. r_c) -. 1.0 in
  let c_sauer = Float.exp (-.(tau *. (1.0 +. (0.08 *. g_geom)))) /. (1.0 +. tau) in
  let clad_t = r_c -. r_f in
  let clad_att =
    if clad_t > 0.0 && sigma_clad_cm_inv > 0.0
    then Float.exp (-.(2.0 *. sigma_clad_cm_inv *. clad_t))
    else 1.0
  in
  let c = c_sauer *. clad_att in
  Float.min 0.999 (Float.max 0.0 c)
;;

(** Sauer (1963) Dancoff factor for a regular hexagonal pin lattice with flat-to-flat pin
    pitch [pitch_cm] and optional clad/gap transmission attenuation. *)
let sauer_dancoff_hex
  ~fuel_radius_cm
  ~clad_outer_cm
  ~pitch_cm
  ~sigma_mod_cm_inv
  ~sigma_clad_cm_inv
  : float
  =
  let r_f = Float.max 1e-6 fuel_radius_cm in
  let r_c = Float.max r_f clad_outer_cm in
  let p = Float.max (2.0 *. r_c *. 1.001) pitch_cm in
  let area_cell = 0.5 *. Float.sqrt 3.0 *. p *. p in
  let area_mod = Float.max 1e-9 (area_cell -. (Float.pi *. r_c *. r_c)) in
  let l_mod = 2.0 *. area_mod /. (Float.pi *. r_c) in
  let tau = Float.max 0.0 (sigma_mod_cm_inv *. l_mod) in
  let g_geom = (Float.sqrt (Float.sqrt 3.0 *. 0.5) *. p /. r_c) -. 1.0 in
  let c_sauer = Float.exp (-.(tau *. (1.0 +. (0.08 *. g_geom)))) /. (1.0 +. tau) in
  let clad_t = r_c -. r_f in
  let clad_att =
    if clad_t > 0.0 && sigma_clad_cm_inv > 0.0
    then Float.exp (-.(2.0 *. sigma_clad_cm_inv *. clad_t))
    else 1.0
  in
  let c = c_sauer *. clad_att in
  Float.min 0.999 (Float.max 0.0 c)
;;

(** Carlvik two-term rational equivalence coefficients [(beta1, alpha1, beta2, alpha2)]
    satisfying [beta1 + beta2 = 1.0], [alpha1 > 0.0], [alpha2 > 0.0], and exact
    Carlvik (1967) / Stamm'ler & Abbate closed-form approximation for escape probability
    [P_e(Sigma)] (with [C = 0 -> (2, 2, -1, 3)]). *)
let carlvik_two_term ~(dancoff : float) ~(mean_chord_cm : float)
  : float * float * float * float
  =
  let c = Float.min 0.999 (Float.max 0.0 dancoff) in
  let _l = Float.max 1e-9 mean_chord_cm in
  let disc = Float.sqrt ((c *. c) +. (34.0 *. c) +. 1.0) in
  let alpha1 = 0.5 *. (5.0 +. c -. disc) in
  let alpha2 = 0.5 *. (5.0 +. c +. disc) in
  let beta1 = (1.0 -. c) *. (6.0 -. alpha1) /. (alpha1 *. (alpha2 -. alpha1)) in
  let beta2 = 1.0 -. beta1 in
  beta1, alpha1, beta2, alpha2
;;

(** Evaluates the effective Carlvik two-term escape cross-section [cm^-1] at fuel total
    cross-section [sigma_f_cm_inv]:
    [Sigma_e = ((1 - C) * (x + 6)) / (l_bar * (x + 4 + 2 C))] where [x = sigma_f * l_bar]. *)
let carlvik_sigma_e ~dancoff ~mean_chord_cm ~sigma_f_cm_inv : float =
  let c = Float.min 0.999 (Float.max 0.0 dancoff) in
  let lbar = Float.max 1e-9 mean_chord_cm in
  let sf = Float.max 0.0 sigma_f_cm_inv in
  let x = sf *. lbar in
  (1.0 -. c) *. (x +. 6.0) /. (lbar *. (x +. 4.0 +. (2.0 *. c)))
;;
