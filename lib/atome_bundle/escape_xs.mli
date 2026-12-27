@@ (* SPDX-License-Identifier: MIT *) portable

(** Lattice escape cross-sections via Wigner-Bell-Dancoff rational equivalence.

    Every value is [portable] and free of shared mutable state. *)

(* - functions section - *)

(** Zero-allocation annular fuel pellet mean chord kernel ([cm]): returns [#(Ok, l_bar)]
    in registers, or [#(Invalid_radii, #0.0)] for invalid/non-finite radii. *)
val mean_chord_annular_u
  :  r_in_cm:float#
  -> r_fo_cm:float#
  -> #(Atome_error.Annulus_status.t * float#)
[@@zero_alloc strict]

(** Annular fuel pellet mean chord length referred to outer surface [cm]:
    [l_bar = 4 * V_fuel / S_outer = 2 * (r_fo^2 - r_in^2) / r_fo]. *)
val mean_chord_annular_cm
  :  r_in_cm:float
  -> r_fo_cm:float
  -> (float, Atome_error.Escape_xs.t) result

(** Computes [Sigma_e{r,g} = (b / l_bar_r) * (1 - C_{r,g}) / (1 + (b - 1) * C_{r,g})] in
    [cm^-1] across regions and groups. Rejects non-positive geometry/Bell inputs or
    Dancoff factors outside [[0, 1]]. *)
val compute_escape_xs
  :  bell_factor:float
  -> mean_chord_cm:float array
  -> dancoff:float array
  -> n_groups:int
  -> (Types.escape_xs_metadata, Atome_error.Escape_xs.t) result

(** Sauer (1963) Dancoff factor for a square pin lattice with clad attenuation. *)
val sauer_dancoff_square
  :  fuel_radius_cm:float
  -> clad_outer_cm:float
  -> pitch_cm:float
  -> sigma_mod_cm_inv:float
  -> sigma_clad_cm_inv:float
  -> float

(** Sauer (1963) Dancoff factor for a regular hexagonal pin lattice with clad attenuation. *)
val sauer_dancoff_hex
  :  fuel_radius_cm:float
  -> clad_outer_cm:float
  -> pitch_cm:float
  -> sigma_mod_cm_inv:float
  -> sigma_clad_cm_inv:float
  -> float

(** Carlvik two-term rational equivalence coefficients [(beta1, alpha1, beta2, alpha2)]
    satisfying [beta1 + beta2 = 1.0] and [alpha1, alpha2 > 0.0]. *)
val carlvik_two_term
  :  dancoff:float
  -> mean_chord_cm:float
  -> float * float * float * float

(** Effective Carlvik two-term escape cross-section [cm^-1] at fuel total [sigma_f]. *)
val carlvik_sigma_e
  :  dancoff:float
  -> mean_chord_cm:float
  -> sigma_f_cm_inv:float
  -> float
