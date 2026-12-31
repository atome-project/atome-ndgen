@@ (* SPDX-License-Identifier: MIT *) portable

(** Exact Cullen-Weisbin [SIGMA1] Doppler broadening for piecewise-linear [INT=2]
    cross-section grids (native OxCaml replacement for [NJOY2016 BROADR]).

    Uses cancellation-free Gaussian moments [H_0..H_4] via [Float.erf]/[Float.erfc]
    returned in unboxed 5-tuples ([#(...)] of [float#], [[@zero_alloc]]) with
    [let mutable] register accumulators to eliminate per-knot heap boxing across inner
    Doppler loops. Preserves exact [1/v] invariance, positivity, and channel closure on a
    shared adaptive energy grid.

    {[
      let xs_900 = Broadr.broaden_point ~awr:238.0 ~delta_t_k:600.0 xs_300 6.674 in
      match
        Broadr.broaden_grid ~awr:238.0 ~t_ref_k:300.0 ~t_target_k:900.0 ~cfg xs_300
      with
      | Ok broadened -> broadened.sigma_b
      | Error _ -> [||]
    ]} *)

open Atome_units

(* - constants section - *)

(** Boltzmann constant [k_B = 8.617333262e-5 eV/K] (CODATA 2018). *)
val k_boltzmann_ev_per_k : float

(* - types section - *)

(** Reusable precomputed [SIGMA1] speed knots and segment coefficients for zero-allocation
    repeated calls to {!broaden_point_prepared}. *)
type prepared_point_xs

(* - functions section - *)

(** Precomputes reduced-speed knots and linear segment coefficients once per grid. *)
val prepare_point
  :  awr:float
  -> delta_t_k:float
  -> Reconr.pointwise_xs
  -> prepared_point_xs

(** Evaluates exact [SIGMA1] Doppler-broadened cross section using a precomputed
    {!prepared_point_xs} (zero heap allocation per call). *)
val broaden_point_prepared : prepared_point_xs -> float -> float

(** Evaluates the exact [SIGMA1] Doppler-broadened cross section at energy [e_ev] for mass
    ratio [awr] and temperature step [delta_t_k > 0]. *)
val broaden_point : awr:float -> delta_t_k:float -> Reconr.pointwise_xs -> float -> float

(** Broadens a single piecewise-linear grid from [t_ref_k] to [t_target_k >= t_ref_k],
    adaptively re-linearizing below [cfg.emax_ev] to [cfg.err] and leaving energies above
    [cfg.emax_ev] unchanged. *)
val broaden_grid
  :  awr:float
  -> t_ref_k:float
  -> t_target_k:float
  -> cfg:Njoy_pipeline.broadr_config
  -> Reconr.pointwise_xs
  -> (Reconr.pointwise_xs, Atome_error.Broadr.t) result

(** Broadens all partial channels of a [Reconr.reconstructed_nuclide] onto a shared
    adaptive energy grid and rebuilds [total = elastic + capture + fission + other] with
    exact channel closure. *)
val broaden_nuclide
  :  awr:float
  -> t_ref_k:float
  -> t_target_k:float
  -> cfg:Njoy_pipeline.broadr_config
  -> Reconr.reconstructed_nuclide
  -> (Reconr.reconstructed_nuclide, Atome_error.Broadr.t) result

(** Same as [broaden_nuclide], partitioning seed intervals across up to [domains] OxCaml
    domains over immutable [float iarray] views when [n_knots >= 64]. Produces bit-for-bit
    identical energy and cross-section arrays to [domains = 1]. *)
val broaden_nuclide_par
  :  domains:int
  -> awr:float
  -> t_ref_k:float
  -> t_target_k:float
  -> cfg:Njoy_pipeline.broadr_config
  -> Reconr.reconstructed_nuclide
  -> (Reconr.reconstructed_nuclide, Atome_error.Broadr.t) result

(** Broadens a nuclide incrementally across ascending [cfg.temps_k] (exploiting the
    Doppler semigroup property), returning [(temp_k, broadened_nuclide)] pairs. *)
val broaden_temperatures
  :  awr:float
  -> t_ref_k:float
  -> cfg:Njoy_pipeline.broadr_config
  -> Reconr.reconstructed_nuclide
  -> ( (Units.kelvin Units.qty * Reconr.reconstructed_nuclide) array
       , Atome_error.Broadr.t )
       result

(** Same as [broaden_temperatures], forwarding [~domains] to [broaden_nuclide_par] at each
    temperature step. *)
val broaden_temperatures_par
  :  domains:int
  -> awr:float
  -> t_ref_k:float
  -> cfg:Njoy_pipeline.broadr_config
  -> Reconr.reconstructed_nuclide
  -> ( (Units.kelvin Units.qty * Reconr.reconstructed_nuclide) array
       , Atome_error.Broadr.t )
       result
