@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [MF=31/33/35] covariance evaluation parser feeding [Errorr_native].

    Supports [NC]-type ([LTY=0] linear combination) and [NI]-type ([LB=0..9], plus [MF=35]
    [LB=7]) subsections. *)

(* - types section - *)

type nc_sub =
  { e1 : float
  ; e2 : float
  ; coeffs : float array
  ; mts : int array
  }

(** Explicit (non-derived) ENDF-6 [MF=31/33/35] covariance subsection. *)
type ni_sub =
  { lb : int
  ; ls : int
  ; ek : float array
  ; el : float array
  ; f_vals : float array (** flat row-major matrix or vector *)
  }

type subsection =
  { mat1 : int
  ; mt1 : int
  ; nc : nc_sub array
  ; ni : ni_sub array
  }

(** Parsed ENDF-6 [MF=31/33/35] covariance section for one [(MF, MT)]. *)
type cov_section =
  { mf : int
  ; mt : int
  ; za : int
  ; awr : float
  ; subsections : subsection array
  }

(* - functions section - *)

(** Parses all [MF=31], [MF=33], and [MF=35] sections from [tape]. *)
val parse_tape : Endf_record.tape -> (cov_section list, Atome_error.Endf_record.t) result

(** Parses all [MF=31/33/35] covariance sections from raw ENDF-6 ASCII text. *)
val parse_string : string -> (cov_section list, Atome_error.Endf_record.t) result
