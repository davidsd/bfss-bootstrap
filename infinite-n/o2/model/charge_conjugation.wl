(* Charge conjugation C. On matrices it acts as the transpose, up to a sign: Z, Zb, P, Pb -> minus the transpose, and
   \[Psi], \[Psi]b -> the transpose. The transpose reverses the order of the color indices but not that of the operators.
   To write the image as words again, neighboring operators are exchanged, and each commutator cuts a trace in two. *)

(* x y = (+-) y x + contact[x, y], in units where the commutator is 1. *)
contact[Z, Pb] = 1; contact[Pb, Z] = -1; contact[Zb, P] = 1; contact[P, Zb] = -1;
contact[\[Psi], \[Psi]b] = 1; contact[\[Psi]b, \[Psi]] = 1; contact[_, _] = 0;

(* The letter `end` marks where an open word begins and ends. *)
neutralQ[cycle_, ops_] := MemberQ[cycle, 0] || charge[DeleteCases[Cases[ops, {a_, n_} /; MemberQ[cycle, n] :> a], end]] === 0;

(* reorder[ops, cycles]: `ops` is a list of {letter, number} in the order of the operators, `cycles` a list of lists of these
   numbers in the order of the color indices. The result is a polynomial in the traces chain[a, b, ...] in which the two
   orders agree. A trace with a nonzero charge vanishes. *)
reorder[{}, {}] := 1;
reorder[ops_, cycles_] := Module[{first = ops[[1, 2]], cycle, k, others, m, y, z, exchanged, p, inside, outside, cut},
  cycle = SelectFirst[cycles, MemberQ[#, first] &];
  cycle = RotateLeft[cycle, Position[cycle, first][[1, 1]] - 1];
  others = DeleteCases[cycles, c_ /; MemberQ[c, first]];
  k = LengthWhile[Range[Min[Length[ops], Length[cycle]]], ops[[#, 2]] === cycle[[#]] &];
  If[k === Length[cycle], Return[chain @@ ops[[;; k, 1]] reorder[Drop[ops, k], others], Module]];
  m = Position[ops[[All, 2]], cycle[[k + 1]]][[1, 1]];         (* the operator that should come next; move it one place forward *)
  {y, z} = ops[[{m - 1, m}]];
  exchanged = If[fermionQ[y[[1]]] && fermionQ[z[[1]]], -1, 1] reorder[ReplacePart[ops, {m - 1 -> z, m -> y}], cycles];
  cut = 0;
  If[contact[y[[1]], z[[1]]] =!= 0 && MemberQ[cycle, y[[2]]],
    p = Position[cycle, y[[2]]][[1, 1]];
    inside = cycle[[k + 2 ;; p - 1]]; outside = Join[cycle[[;; k]], cycle[[p + 1 ;;]]];
    If[neutralQ[inside, ops] && neutralQ[outside, ops],
      cut = contact[y[[1]], z[[1]]] reorder[Delete[ops, {{m - 1}, {m}}], Join[others, DeleteCases[{outside, inside}, {}]]]]];
  exchanged + cut];

bosonSign[w_] := (-1)^(Length[w] - fermions[w]);

(* The image of a trace, and the relation <w> = <C w>. *)
conjugateTrace[tr[]] := 1;
conjugateTrace[tr[w__]] := With[{n = Length[{w}]},
  bosonSign[{w}] Expand[reorder[Transpose[{{w}, Range[n]}], {Reverse[Range[n]]}] /. chain[] -> 1 /. chain -> tr]];
chargeConjugation[t_tr] := t - conjugateTrace[t];

(* The image of a word with open color indices, written with open[a, b, ...]. *)
conjugateOpen[{}] := open[];
conjugateOpen[w_List] := With[{n = Length[w]},
  bosonSign[w] Expand[reorder[Prepend[Transpose[{w, Range[n]}], {end, 0}], {Prepend[Reverse[Range[n]], 0]}] /.
    chain[end, a___] :> open[a] /. chain[] -> 1 /. chain -> tr]];
