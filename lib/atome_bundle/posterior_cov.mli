@@ (* SPDX-License-Identifier: MIT *) portable

(** Generalized linear least-squares (GLLS / Bayesian assimilation) posterior covariance
    updater.

    Given a prior covariance matrix [C_prior] ([N x N]), sensitivity matrix [S] ([M x N]),
    experimental covariance matrix [C_exp] ([M x M]), and optional relative residual
    vector [y = (E - C) / C] ([M]), computes:

    - Innovation covariance: [V = S C_prior S^T + C_exp] ([M x M]);
    - Cholesky factorization [V = L_V L_V^T] with fail-closed rejection on singular or
      non-positive-definite innovation matrices;
    - Posterior covariance: [C_post = C_prior - C_prior S^T V^{-1} S C_prior], projected
      onto the PSD cone via [Covariance.psd_clip] and factored into lower-triangular [L]
      via [Covariance.factor_of_clip];
    - Posterior parameter adjustment: [delta_x = C_prior S^T V^{-1} y] when [residual] is
      supplied.

    {[
      match
        Posterior_cov.assimilate_matrix
          ~c_prior
          ~sensitivity
          ~c_exp
          ~n_params:4
          ~n_exp:2
          ()
      with
      | Ok res -> res.c_post
      | Error _ -> [||]
    ]} *)

(* - types section - *)

(** Result of a raw matrix GLLS / Bayesian covariance update. *)
type update_result =
  { c_post : float array
  (** PSD-clipped symmetric posterior covariance, row-major [N * N] *)
  ; factor : float array
  (** Lower-triangular factor [L] satisfying [L L^T = c_post], row-major [N * N] *)
  ; delta_x : float array
  (** Posterior parameter adjustment [N]; empty when [residual] was omitted *)
  ; innovation_cond_diag_ratio : float
  (** [max_diag(V) / min_pivot(L_V)^2], measuring innovation conditioning *)
  ; clip_frobenius_rel : float
  (** [||C_post_raw - c_post||_F / ||C_post_raw||_F], [0.0] when unclipped *)
  ; n_negative : int (** Number of negative eigenvalues clipped on raw posterior *)
  ; min_eigenvalue : float (** Minimum eigenvalue of symmetrized raw posterior *)
  ; factor_cholesky : bool (** [false] when rank-robust LQ fallback was selected *)
  ; llt_max_abs_err : float (** [max |(L L^T)_ij - c_post_ij|] *)
  }

(** Result of assimilating integral experiments into a [Types.nuclide_covariance]. *)
type nuclide_update =
  { cov : Types.nuclide_covariance
  ; delta_x : float array
  ; innovation_cond_diag_ratio : float
  ; n_negative : int
  ; min_eigenvalue : float
  ; factor_cholesky : bool
  ; llt_max_abs_err : float
  }

(* - functions section - *)

(** Computes the GLLS posterior covariance update and optional parameter adjustment
    [delta_x] for row-major matrices [c_prior] ([n_params * n_params]), [sensitivity]
    ([n_exp * n_params]), and [c_exp] ([n_exp * n_exp]).

    Fails closed with [Atome_error.Covariance.t] on dimension mismatches, non-finite
    inputs, singular or non-positive-definite innovation matrices [V], PSD-clip
    non-convergence, or factorization residuals exceeding [1e-10 * max_diag]. *)
val assimilate_matrix
  :  ?rel_pivot_tol:float
  -> c_prior:float array
  -> sensitivity:float array
  -> c_exp:float array
  -> ?residual:float array
  -> n_params:int
  -> n_exp:int
  -> unit
  -> (update_result, Atome_error.Covariance.t) result

(** Assimilates integral experiments directly into a [Types.nuclide_covariance], routing
    the raw posterior through [Covariance.psd_clip] and [Covariance.factor_of_clip]. *)
val assimilate_nuclide
  :  ?rel_pivot_tol:float
  -> prior:Types.nuclide_covariance
  -> sensitivity:float array
  -> c_exp:float array
  -> ?residual:float array
  -> n_exp:int
  -> unit
  -> (nuclide_update, Atome_error.Covariance.t) result

(** Replaces or inserts [posterior] into [bundle.covariances] while maintaining strictly
    ascending ZAI order and validating that [posterior.zai] exists in [bundle.nuclides]
    with a matching energy-group count and matrix shape. *)
val apply_posterior_to_bundle
  :  bundle:Types.bundle
  -> posterior:Types.nuclide_covariance
  -> (Types.bundle, Atome_error.Covariance.t) result
