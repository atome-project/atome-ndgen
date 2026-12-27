@@ (* SPDX-License-Identifier: MIT *) portable

(** Heterogeneous 2D annular pin-cell collision probabilities and Tone's method resonance
    self-shielding for multi-ring fuel pellets (U-238 rim and Gd2O3 onion-ring burnable
    poisons). *)

(* - types section - *)

(** One annular cylindrical region inside a 2D pin cell. *)
type pin_ring =
  { r_outer_cm : float (** Outer radius of this concentric ring [cm]. *)
  ; nuclide_densities : (int * float) list (** [(ZAI, atom/b-cm)] pairs. *)
  ; sigma_t_by_nuclide : (int * float) list (** Infinite-dilute [sigma_t] [b]. *)
  }

(** Result of Tone's method fixed-point shielding for one energy group. *)
type tone_result =
  { p_ij : float array (** Flat [n_rings * n_rings] row-major collision probabilities. *)
  ; p_esc : float array (** Escape probability from each ring out of the pin cell. *)
  ; volumes_cm2 : float array (** Cross-sectional area of each ring [cm^2]. *)
  ; sigma0_by_ring_nuclide : (int * (int * float) list) array
  (** Converged Tone background [sigma0] [b] per ring index and nuclide ZAI. *)
  ; max_reciprocity_err : float
  (** Maximum relative reciprocity residual across all distinct ring pairs. *)
  ; max_row_sum_err : float
  (** Maximum [|sum_j P_ij + P_esc_i - 1|] conservation residual across rings. *)
  ; iterations : int (** Number of fixed-point iterations executed. *)
  ; converged : bool (** Whether relative [sigma0] change dropped below [tol_rel]. *)
  }

(* - functions section - *)

(** Generates [n_rings] equal-area concentric outer radii up to [r_outer_cm]. *)
val equal_area_radii : r_outer_cm:float -> n_rings:int -> float array

(** Computes the 2D annular cylinder collision probability matrix [P_ij], escape
    probabilities [P_esc], ring areas [cm^2], maximum reciprocity error, and maximum
    row-sum conservation error using Gauss-Legendre Bickley [Ki_3] full-chord integration
    with white outer boundary albedo [dancoff]. *)
val annular_collision_probabilities
  :  radii_cm:float array
  -> sigma_t_cm_inv:float array
  -> dancoff:float
  -> float array * float array * float array * float * float

(** Solves Tone's method heterogeneous background cross-section per annular ring [i] and
    nuclide [m] with Bondarenko callback [f_total], including the escape-term contribution
    [P_esc_i * Sigma_t_i] in the numerator. *)
val solve_tone_pincell
  :  rings:pin_ring array
  -> dancoff:float
  -> f_total:(ring:int -> zai:int -> sigma0_b:float -> float)
  -> ?max_iters:int
  -> ?tol_rel:float
  -> unit
  -> tone_result
