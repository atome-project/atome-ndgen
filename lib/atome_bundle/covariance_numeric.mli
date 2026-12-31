@@ (* SPDX-License-Identifier: MIT *) portable

(** Low-level dense symmetric matrix operations for covariance processing:
    eigendecomposition (Householder tridiagonalization + implicit QL), PSD cone
    projection, semi-definite Cholesky, and Householder LQ factoring. *)

(* - types section - *)

(** Unboxed float module alias re-exported by [Covariance]. *)
module F = Stdlib_upstream_compatible.Float_u

(** Result of projecting a symmetrized covariance matrix onto the PSD cone. *)
type clip =
  { clipped : float array (** PSD, symmetric, non-negative diagonal *)
  ; frobenius_rel : float (** [||C - C_clip||_F / ||C||_F], 0 when unclipped *)
  ; n_negative : int (** eigenvalues below round-off tolerance *)
  ; min_eigenvalue : float (** minimum eigenvalue of symmetrized input *)
  ; sqrt_factor : float array (** [B = V diag(sqrt(max(w, 0)))], [B B^T = C_clip] *)
  }

(** Result of factoring a PSD matrix as lower-triangular [L] with [L L^T = C_clip]. *)
type factor =
  { l : float array (** lower-triangular factor, row-major *)
  ; llt_max_abs_err : float (** [max |L L^T - C_clip|] *)
  ; cholesky : bool (** [false] when rank-robust square-root fallback was selected *)
  ; zero_pivots : int (** zero columns in the Cholesky attempt *)
  }

(* - functions section - *)

(** Symmetrizes row-major [n x n] matrix [a] in place to [(a + a^T) / 2]. Checked
    [@zero_alloc]. *)
val symmetrize_inplace : float array -> int -> unit
[@@zero_alloc]

(** Returns the transpose of row-major [n x n] matrix [a]. *)
val transpose : float array -> int -> float array

(** Frobenius norm [sqrt(sum_ij a_ij^2)]. *)
val frobenius : float array -> float

(** Orthogonal eigendecomposition [A = V diag(w) V^T] of [(a0 + a0^T) / 2]. Returns
    [Error (Ql_did_not_converge n)] on non-finite input or QL iteration non-convergence. *)
val sym_eigen
  :  float array
  -> int
  -> (float array * float array, Atome_error.Covariance.t) result

(** Projects [(C + C^T) / 2] onto the PSD cone by clamping negative eigenvalues. Returns
    [Error (Ql_did_not_converge n)] on non-finite input or QL iteration non-convergence. *)
val psd_clip : float array -> int -> (clip, Atome_error.Covariance.t) result

(** Semi-definite Cholesky factor [L] of symmetric PSD [c] (zeroing pivots below
    [rel_pivot_tol * max_diag]); returns [(L, zero_column_count)]. *)
val semidefinite_cholesky
  :  ?rel_pivot_tol:float
  -> float array
  -> int
  -> float array * int

(** Computes a lower-triangular [L] with non-negative diagonal such that [L L^T = B B^T]. *)
val lower_factor_of_square_root : float array -> int -> float array

(** Maximum entrywise error [max |(L L^T)_ij - C_ij|] over the lower triangle. *)
val max_abs_llt_error : float array -> float array -> int -> float

(** Maximum diagonal entry [max(0, max_i c_{ii})] of row-major [n x n] matrix [c]. *)
val max_diagonal : float array -> int -> float

(** Factors [cl.clipped], switching to a square-root factor fallback when Cholesky
    reconstruction residual exceeds [1e-12 * max_diag]. *)
val factor_of_clip : ?rel_pivot_tol:float -> clip -> int -> factor
