(* SPDX-License-Identifier: MIT *)

(** Lock-free parallel map over immutable ['a iarray] inputs, self-scheduled through one
    shared atomic index counter. The calling domain helps drain items alongside up to
    [domains - 1] spawned worker domains so no core idles waiting on workers. *)

(* - functions section - *)

let default_domains () = Domain.recommended_domain_count ()

let map
  : ('a : value mod contended portable) 'b.
  ?domains:int -> ('a -> 'b) @ portable -> 'a iarray -> ('b, exn) result array
  =
  fun ?domains f xs ->
  let n = Iarray.length xs in
  if n = 0
  then [||]
  else (
    let wanted =
      match domains with
      | Some d -> d
      | None -> default_domains ()
    in
    let n_spawn = max 0 (min (wanted - 1) (n - 1)) in
    if n_spawn = 0
    then
      Array.init n (fun i ->
        match f (Iarray.get xs i) with
        | v -> Ok v
        | exception e -> Error e)
    else (
      let next = Atomic.make 0 in
      let run () =
        let rec loop acc =
          let i = Atomic.fetch_and_add next 1 in
          if i >= n
          then acc
          else (
            let r =
              match f (Iarray.get xs i) with
              | v -> Ok v
              | exception e -> Error e
            in
            loop ((i, r) :: acc))
        in
        loop []
      in
      let spawned =
        let rec spawn_loop k acc =
          if k <= 0
          then acc
          else (
            match (Domain.Safe.spawn [@alert "-do_not_spawn_domains"]) run with
            | d -> spawn_loop (k - 1) (d :: acc)
            | exception e ->
              Atomic.set next n;
              List.iter (fun d -> ignore (Domain.join d)) acc;
              raise e)
        in
        spawn_loop n_spawn []
      in
      let results = Array.make n (Error (Failure "Par_endf.map: unclaimed item")) in
      let place = List.iter (fun (i, r) -> results.(i) <- r) in
      place (run ());
      List.iter (fun d -> place (Domain.join d)) spawned;
      results))
;;
