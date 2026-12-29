#!/usr/bin/env wolframscript
(* The semidefinite program of one level, in exact arithmetic:

       wolframscript -file build_model.wls LEVEL OUT.qsdp

   for the levels 5 to 11. Steps: generate all relations between expectation values and solve them; write the matrices of
   inner products in the free expectation values; split them by charge conjugation. The result still depends on
   x = <tr Z Zb>. README.md describes the file. The linear equations are solved by solve_linear.py, with python3. *)

here = DirectoryName[ExpandFileName[First[$ScriptCommandLine]]];
arguments = Rest[$ScriptCommandLine];
start = AbsoluteTime[];
say[x__] := Print["[", Round[AbsoluteTime[] - start], " s] ", x];
stop[x__] := (Print["error: ", x]; Exit[1]);
require[condition_, text_] := If[! TrueQ[condition], stop[text]];

require[Length[arguments] === 2, "usage: build_model.wls LEVEL OUT.qsdp"];
level = ToExpression[arguments[[1]]]; output = ExpandFileName[arguments[[2]]];
require[MemberQ[Range[5, 11], level], "the level must be 5 to 11"];
Get[FileNameJoin[{here, "definitions.wl"}]];
Get[FileNameJoin[{here, "charge_conjugation.wl"}]];

zeroQ[m_] := AllTrue[Flatten[{Expand[m]}], # === 0 &];
number[q_] := ToString[q, InputForm];

(* ---- 1. The relations ----
   Up to level 6 they are linear. At a higher level L there are products of two traces, of total level at most L - 3. The
   level-6 relations are put in first; then each product becomes a new variable product[i], and the equations are linear. *)
solveLinear[equations_] := Module[{variables, arrays, matrix, folder, in, out, run, rows, solved},
  variables = Union[Cases[equations, _tr | _product, Infinity]];
  arrays = CoefficientArrays[equations, variables];
  require[Length[arrays] === 2, "the equations are not linear"];
  matrix = Join[Most[ArrayRules[arrays[[2]]]] /. ({i_, j_} -> q_) :> {i, j, q}, Most[ArrayRules[arrays[[1]]]] /. ({i_} -> q_) :> {i, 0, q}];
  folder = CreateDirectory[]; {in, out} = FileNameJoin[{folder, #}] & /@ {"equations", "solution"};
  Export[in, {#1, #2, Numerator[#3], Denominator[#3]} & @@@ matrix, "Table", "FieldSeparators" -> " "];
  run = RunProcess[{"python3", FileNameJoin[{here, "solve_linear.py"}], in, out}];
  require[run["ExitCode"] === 0, "solve_linear.py: " <> run["StandardOutput"] <> run["StandardError"]];
  say[StringTrim[run["StandardOutput"]]];
  rows = ReadList[out, {Number, Number, Number, Number}];
  DeleteDirectory[folder, DeleteContents -> True];
  PrependTo[variables, 1];
  solved = (variables[[#[[1, 1]] + 1]] -> Total[(#3/#4 variables[[#2 + 1]]) & @@@ #]) & /@ GatherBy[rows, First];
  require[zeroQ[equations /. Dispatch[solved]], "the solution does not satisfy the equations"];
  solved];

say["level ", level];
rules = solveLinear[relations[6]];
products = {};
If[level > 6,
  equations = DeleteCases[Union[Expand[relations[level] /. Dispatch[rules]]], 0];
  products = Union[Cases[equations, _tr^2, Infinity], Cases[equations, _. a_tr b_tr :> a b, Infinity]];
  equations = equations /. Dispatch[Thread[products -> Array[product, Length[products]]]];
  rules = Join[rules, solveLinear[equations]]];
rules = Dispatch[rules];
say["products of traces: ", Length[products]];

(* Products with <tr Z Zb> = x are x times the other factor. The others stay as variables. *)
x0 = tr[Z, Zb];
putInX = Dispatch[Append[
  MapIndexed[If[FreeQ[#1, x0], Nothing, product @@ #2 -> (#1 /. x0 -> x)] &, products], x0 -> x]];
value[e_] := Expand[e /. rules] /. putInX;

(* ---- 2. and 3. The matrices of inner products, split by charge conjugation ----
   One matrix for each charge q >= 0, on all words of level up to level/2. C maps the words to themselves by a matrix
   T = T0 + x T1 with T^2 = 1. The rows of `basis` are eigenvectors, for every x. *)
blocks = {};
Do[
  list = words[level/2, q];
  If[list === {}, Continue[]];
  n = Length[list]; one = IdentityMatrix[n];
  gram = Table[value[canonicalize[inner[v, w]] /. tr[] -> 1], {v, list}, {w, list}];
  require[gram === Transpose[gram], "the matrix is not symmetric"];

  images = Expand[(conjugateOpen /@ list) /. t_tr :> value[canonical[t]]];
  image = Table[Coefficient[i, open @@ w], {i, images}, {w, list}];
  require[zeroQ[images - image . (open @@@ list)] && FreeQ[image, tr | product], "C does not map the words to themselves"];
  {t0, t1} = {image /. x -> 0, Coefficient[image, x]};
  shift = t1 . t0/2;
  require[zeroQ[image . image - one] && zeroQ[shift . shift] && zeroQ[(one + x shift) . t0 . (one - x shift) - image], "C is not an involution"];
  parts = {NullSpace[Transpose[t0] - one], NullSpace[Transpose[t0] + one]};
  require[Total[Length /@ parts] === n, "the two parities do not span the space"];
  basis = If[# === {}, {}, Expand[# . (one - x shift)]] & /@ parts;
  If[FreeQ[parts, {}],
    require[zeroQ[SparseArray[basis[[1]]] . gram . Transpose[SparseArray[basis[[2]]]]], "the two parities mix"]];
  Do[If[basis[[k]] =!= {},
    AppendTo[blocks, {"q=" <> number[q] <> {",even", ",odd"}[[k]],
      Normal[Expand[SparseArray[basis[[k]]] . gram . Transpose[SparseArray[basis[[k]]]]]]}]], {k, 2}];
  say["charge ", number[q], ": ", n, " words, ", Length /@ basis, " even and odd rows"],
  {q, 0, level/2, 1/2}];

(* The matrix of the products <tr a><tr b>, for 1 and the traces a, b != Z Zb whose products can occur. *)
traces = Union[Cases[value /@ DeleteCases[canonical /@ tr @@@ words[level/2 - 3/2, 0], tr[]], _tr, {0, Infinity}]];
If[traces =!= {},
  traces = Prepend[traces, 1];
  outer = Expand[Outer[Times, traces, traces]] /. Dispatch[Thread[products -> Array[product, Length[products]]]];
  AppendTo[blocks, {"products", outer /. rules /. putInX}]];

(* ---- 4. Write the file ----
   The variables: <tr P Pb> first, then the products and the other traces. *)
name[tr[w__]] := StringRiffle[ToString /@ ({w} /. {\[Psi] -> "f", \[Psi]b -> "fb"}), "."];
name[product[i_]] := "Q" <> ToString[i];
variables = Union[Cases[blocks, _tr | _product, Infinity]];
variables = Prepend[DeleteCases[variables, tr[P, Pb]], tr[P, Pb]];
count = Length[variables];
lines = {"format|exact-fr-problem|1", "sense|feasibility", "param|x", "nfree|" <> ToString[count]};
lines = Join[lines, MapIndexed["free|" <> ToString[First[#2] - 1] <> "|" <> name[#1] &, variables]];
Do[If[MemberQ[variables, product[i]],
  AppendTo[lines, StringRiffle[Prepend[name /@ (List @@ (products[[i]] /. t_^2 :> t ** t)), "product|" <> name[product[i]]], "|"]]], {i, Length[products]}];
Do[
  {title, m} = blocks[[b]]; n = Length[m];
  lines = Join[lines, {"block|" <> ToString[b - 1] <> "|" <> title <> "|" <> ToString[n]},
    Table["label|" <> ToString[b - 1] <> "|" <> ToString[i - 1] <> "|" <> If[title === "products", If[i === 1, "1", name[traces[[i]]]], ToString[i]], {i, n}]],
  {b, Length[blocks]}];
Do[
  m = blocks[[b, 2]]; n = Length[m];
  places = Select[Tuples[Range[n], 2], #[[1]] <= #[[2]] &];
  arrays = CoefficientArrays[Extract[m, places], variables];
  require[Length[arrays] <= 2, "the matrix is not linear in the variables"];
  entries = Join[Most[ArrayRules[arrays[[1]]]] /. ({p_} -> q_) :> {p, -1, q},
    If[Length[arrays] === 2, Most[ArrayRules[arrays[[2]]]] /. ({p_, k_} -> q_) :> {p, k - 1, q}, {}]];
  entries = Sort[Catenate[Function[{p, k, q}, MapIndexed[{Sequence @@ (places[[p]] - 1), k, First[#2] - 1, #1} &, CoefficientList[q, x]]] @@@ entries]];
  require[FreeQ[entries, x | _Real], "a coefficient is not rational"];
  lines = Join[lines, With[{head = "|" <> ToString[b - 1] <> "|" <> ToString[#1] <> "|" <> ToString[#2] <> "|" <> ToString[#3]},
      If[#4 === 0, "F" <> head, "P" <> head <> "|" <> ToString[#4]] <> "|" <> number[#5]] & @@@ Select[entries, Last[#] =!= 0 &]],
  {b, Length[blocks]}];
stream = OpenWrite[output]; WriteString[stream, StringRiffle[lines, "\n"], "\n"]; Close[stream];
say["wrote ", output, ": ", count, " variables, blocks ", Length[Last[#]] & /@ blocks];
Exit[0];
