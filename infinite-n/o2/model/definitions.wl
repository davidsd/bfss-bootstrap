(* The model with two supercharges at infinite N: letters, relations between expectation values, inner product.

   The letters are the matrices Z, Zb, P, Pb and the fermions \[Psi], \[Psi]b. The letters P and Pb stand for -i P and
   -i Pbar in the notation of the paper, so that all coefficients are rational. The expectation value of a word is written
   tr[a, b, ...], with tr = (1/N) Tr and tr[] = 1. At infinite N a product of traces has the expectation value tr[...] tr[...]. *)

letters = {Z, Zb, P, Pb, \[Psi], \[Psi]b};
levelOf = <|Z -> 1, Zb -> 1, P -> 2, Pb -> 2, \[Psi] -> 3/2, \[Psi]b -> 3/2|>;
chargeOf = <|Z -> 1, Zb -> -1, P -> 1, Pb -> -1, \[Psi] -> 1/2, \[Psi]b -> -1/2|>;   (* the O(2) charge *)
bar = <|Z -> Zb, Zb -> Z, P -> Pb, Pb -> P, \[Psi] -> \[Psi]b, \[Psi]b -> \[Psi]|>;

fermionQ[a_] := a === \[Psi] || a === \[Psi]b;
fermions[w_List] := Count[w, _?fermionQ];
momenta[w_List] := Count[w, P | Pb];
charge[w_List] := Total[Lookup[chargeOf, w]];

(* All words of level <= max with charge q, ordered by length and then by the order of the letters above. *)
words[max_, q_] := Module[{counts},
  counts = Select[
    Flatten[Table[{a, b, c, d, e, f}, {a, 0, max}, {b, 0, max - a}, {c, 0, (max - a - b)/2}, {d, 0, (max - a - b - 2 c)/2},
      {e, 0, (max - a - b - 2 c - 2 d)/(3/2)}, {f, 0, (max - a - b - 2 c - 2 d - 3 e/2)/(3/2)}], 5],
    # . Lookup[chargeOf, letters] == q &];
  SortBy[Catenate[Permutations[Catenate[MapThread[ConstantArray, {letters, #}]]] & /@ counts],
    {Length, Lookup[AssociationThread[letters, Range[6]], #] &}]];

(* ---- Symmetries of one expectation value ----
   Reflection: <w> = <bar w>. Adjoint: <w> = (-1)^(momenta) <reversed bar w>. canonical picks one of the four words that
   they relate, or 0 if a word equals minus itself. *)
canonical[tr[w___]] := canonical[tr[w]] = Module[{l = {w}, r, images, k},
  r = Reverse[l];
  If[l === r && OddQ[momenta[l]], Return[0, Module]];
  images = {l, Lookup[bar, l], r, Lookup[bar, r]};
  k = First[Ordering[images, 1]];
  If[k <= 2, 1, (-1)^momenta[l]] tr @@ images[[k]]];
canonicalize[e_] := e /. t_tr :> canonical[t];

(* ---- Cyclicity ----
   Moving the first letter behind the last one gives a sign for fermions, and one product of two traces for each letter
   in the word that does not commute with it. *)
conjugate = <|Z -> Pb, Zb -> P, P -> Zb, Pb -> Z, \[Psi] -> \[Psi]b, \[Psi]b -> \[Psi]|>;
cyclicity[tr[]] := 0;
cyclicity[tr[a_, rest___]] := Module[{t = {rest}, odd = Boole[fermionQ[a]], cuts},
  cuts = Select[Flatten[Position[t, conjugate[a]]], charge[t[[;; # - 1]]] == 0 &];
  tr[a, rest] - (-1)^(odd fermions[t]) tr[rest, a]
    - Total[Function[k, If[MemberQ[{P, Pb}, a], -1, 1] (-1)^(odd fermions[t[[;; k - 1]]]) tr @@ t[[;; k - 1]] tr @@ t[[k + 1 ;;]]] /@ cuts]];

(* ---- The Gauss law, inserted into a word ---- *)
gauss[tr[w___]] := tr[w, Z, Pb] - tr[w, Pb, Z] + tr[w, Zb, P] - tr[w, P, Zb] - tr[w, \[Psi], \[Psi]b] - tr[w, \[Psi]b, \[Psi]] - tr[w];

(* ---- Supersymmetry: <{Q, w}> = 0 for a fermionic word w ----
   The action of Q on a letter, as a list of {coefficient, word}. *)
supercharge = <|Z -> {}, Zb -> {{1, {\[Psi]b}}},
  P -> {{-1, {\[Psi], Z}}, {1, {Z, \[Psi]}}}, Pb -> {{-1, {Zb, \[Psi]}}, {1, {\[Psi], Zb}}},
  \[Psi] -> {{-1, {P}}}, \[Psi]b -> {{-1, {Z, Zb}}, {1, {Zb, Z}}}|>;
supersymmetry[tr[w___]] := Module[{l = {w}},
  Sum[(-1)^fermions[l[[;; i - 1]]] Total[#[[1]] tr @@ Join[l[[;; i - 1]], #[[2]], l[[i + 1 ;;]]] & /@ supercharge[l[[i]]]], {i, Length[l]}]];

(* ---- All relations at a level: a list of expressions that vanish ----
   Charge conjugation is in charge_conjugation.wl. *)
relations[level_] := Module[{neutral, short, odd},
  neutral = Union[Cases[canonical /@ tr @@@ words[level, 0], _tr, {0, Infinity}]];
  short = Union[Cases[canonical /@ tr @@@ words[level - 3, 0], _tr, {0, Infinity}]];
  odd = Union[First[Sort[{#, Reverse[#]}]] & /@ words[level - 1/2, -1/2]];
  DeleteCases[Union[Expand[canonicalize[Join[
    cyclicity /@ neutral, gauss /@ short, supersymmetry /@ tr @@@ odd, chargeConjugation /@ neutral]] /. tr[] -> 1]], 0]];

(* ---- The inner product <v^dagger w> of two words ---- *)
inner[v_List, w_List] := (-1)^momenta[v] tr @@ Join[Lookup[bar, Reverse[v]], w];
