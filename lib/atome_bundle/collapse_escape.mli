@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal Superphénix composition defaults, channel geometry, hexagonal-prism
    first-flight escape probabilities, and colorset current helpers for [Collapse]. *)

(* - constants section - *)

(** Unboxed float module alias shared with [Collapse_spectrum]. *)
module F = Stdlib_upstream_compatible.Float_u

(** Default Superphénix 1 homogenized inner-core MOX atom densities [atom/b-cm]. *)
val default_spx_ic_mox_mixture : (int * float) list @@ stateless

(** Default Superphénix 1 region specs: [(region_id, temp_k, (zai, density) list)]. *)
val default_spx_region_mixtures : (string * float * (int * float) list) list @@ stateless

(** MOX regions (["ic_mox"], ["oc_mox"]): the sodium the void branch removes. *)
val spx_mox_regions : string list @@ stateless

(** Fuel-zone regions (MOX and blankets): the mixtures the temperature branches heat. *)
val spx_fuel_zone_regions : string list @@ stateless

(** Fuel temperatures [K] of the temperature branches (the nominal 900 K data is the
    fourth point). *)
val spx_branch_temperatures_k : float list @@ stateless

(** Coupled interface geometry for Superphénix 1 nodal diffusion:
    [(reg_a, reg_b, A_ab / d_ab)] in [cm]. *)
val spx_coupling_pairs : (string * string * float) list @@ stateless

(* - types section - *)

(** Current spectrum model for single-assembly channels in the multi-region solve. *)
type channel_current =
  | Rational_chord
  (** Wigner escape probability [J = phi / (3 (Sigma_tr + 1/l))] without neighbour
      in-streaming. *)
  | Colorset_first_flight
  (** Hexagonal-prism first-flight escape probability with neighbour B1 in-streaming. *)

(** Binned in-plane chord distribution and Gauss-Legendre tables for an infinite hexagonal
    prism. *)
type prism_escape

(* - functions section - *)

(** Returns [(volume_cm3, external_buckling_cm_inv2)] for a named Superphénix region. *)
val spx_region_geom : string -> float * float @@ stateless

(** Returns the mean chord [4 A / P] [cm] for single-assembly channels, or [None] for bulk
    regions. *)
val spx_channel_chord_cm : string -> float option @@ stateless

(** Precomputes the escape geometry of a regular hexagonal prism with flat-to-flat
    [pitch_cm] [cm]. *)
val hex_prism_escape : pitch_cm:float -> prism_escape

(** Returns [(P, (1 - P) / sigma)] for an infinite prism at total cross section [sigma]
    [1/cm], where [P = <Ki_2(sigma s)>] is the 3D-isotropic first-flight escape
    probability. *)
val prism_escape_terms : prism_escape -> float -> float * float

(** Region-averaged colorset current [J(g) = (1 - P) phi(g) / (3 Sigma_tr(g)) + P J_n(g)]
    on the flux scale of [phi]. *)
val colorset_channel_current
  :  prism_escape
  -> mac_tr:float array
  -> phi:float array
  -> neighbours:(float * float array * float array) list
  -> float array
