(* SPDX-License-Identifier: MIT *)

(** Public entry module for [atome-ndgen.endf]. *)

(* - constants section - *)

(** Compiler package version string (e.g. ["0.2.0"]). *)
val version : string

(* - modules section - *)

module Endf_record = Endf_record
module Endf_tab = Endf_tab
module Mf1_mt458 = Mf1_mt458
module Mf1_nubar = Mf1_nubar
module Mf2_resonance = Mf2_resonance
module Mf3_xs = Mf3_xs
module Mf4_angle = Mf4_angle
module Mf5_energy = Mf5_energy
module Mf6_correlated = Mf6_correlated
module Mf8_mt457 = Mf8_mt457
module Mf8_mt454_459 = Mf8_mt454_459
module Mf3x_cov = Mf3x_cov
module Njoy_pipeline = Njoy_pipeline
module Reconr = Reconr
module Broadr = Broadr
module Purr = Purr
module Groupr = Groupr
module Gendf = Gendf
module Errorr = Errorr
module Errorr_native = Errorr_native
module Mf7_thermal = Mf7_thermal
module Group_grids = Group_grids
module Thermr = Thermr
module Heatr_gaminr = Heatr_gaminr
