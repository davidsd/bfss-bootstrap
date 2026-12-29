(* The figure of the peninsulas: wolframscript -file plot.wl
   It reads the tables beside it and writes peninsulas.pdf and peninsulas.png. It needs the package MaTeX and LaTeX.
   Levels 4 and 5 are exact. At levels 11 and 13 the lines join the excluded ends of the brackets, so that the regions drawn
   contain all points that were found allowed. Dots are computed points; the lines between them only guide the eye. *)
Needs["MaTeX`"];
SetOptions[MaTeX, "Preamble" -> {"\\usepackage{color,txfonts}"}];
folder = DirectoryName[ExpandFileName[$InputFileName]];
tex[s_, size_] := MaTeX[s, FontSize -> size];
number[s_String] := ToExpression[s]; number[q_] := q;
table[level_, columns_] := Map[number, Rest[Import[FileNameJoin[{folder, "level-" <> ToString[level] <> ".csv"}], "CSV"]][[All, columns]], {2}];

(* The tips: the smallest x that was found allowed, and an allowed y there. *)
tips = <|11 -> {8553192/10^7, 5601629/10^7}, 13 -> {9276263/10^7, 584148441/10^9}|>;
colors = <|4 -> GrayLevel[.5], 5 -> RGBColor[0, .72, 0], 6 -> Blue, 7 -> Red, 9 -> RGBColor[.62, 0, .65], 11 -> RGBColor[.95, .43, 0], 13 -> Black|>;

xs4 = Subdivide[1/5, 5/2, 1000]; xs5 = Subdivide[1/2, 5/2, 1000];
lower4 = {#, 1/(4 #)} & /@ xs4;
curves = <|
  4 -> {{}, {lower4}},
  5 -> {{}, {{#, 1/(4 #)} & /@ xs5, {#, Sqrt[#/2]} & /@ xs5}},
  Table[level -> With[{t = table[level, {1, 2, 3}]}, {t, {t[[All, {1, 2}]], t[[All, {1, 3}]]}}], {level, {6, 7, 9}}],
  Table[level -> With[{t = table[level, {1, 2, 5}]}, {t, Prepend[#, tips[level]] & /@ {t[[All, {1, 2}]], t[[All, {1, 3}]]}}], {level, {11, 13}}]|>;
draw[level_] := {colors[level], AbsoluteThickness[1.35], Line /@ curves[level][[2]],
  AbsolutePointSize[If[level > 9, 1.6, 1.15]], If[curves[level][[1]] === {}, {}, Point /@ {curves[level][[1, All, {1, 2}]], curves[level][[1, All, {1, 3}]]}]};
ticks[values_, places_] := {#, tex[ToString[NumberForm[N[#], {4, places}]], 16]} & /@ values;
panel = Graphics[
  {{GrayLevel[.91], Polygon[Join[lower4, {{5/2, 5/4}, {1/5, 5/4}}]]}, draw /@ {4, 5, 6, 7, 9, 13, 11}},
  Frame -> True, PlotRange -> {{0, 5/2}, {0, 5/4}}, PlotRangePadding -> None, FrameStyle -> Directive[Black, AbsoluteThickness[.8]],
  FrameTicks -> {{ticks[Range[0, 6/5, 1/5], 1], None}, {ticks[Range[0, 5/2, 1/2], 1], None}},
  FrameLabel -> {tex["\\langle\\operatorname{tr}Z\\bar Z\\rangle", 23], tex["\\langle\\operatorname{tr}P\\bar P\\rangle", 23]},
  AspectRatio -> .67, ImageSize -> 750, ImagePadding -> {{78, 15}, {86, 15}}, Background -> White];
legend = Grid[Table[{Graphics[{colors[l], AbsoluteThickness[1.6], Line[{{0, 0}, {1, 0}}]}, ImageSize -> {33, 12}, AspectRatio -> 1/3,
    ImagePadding -> 0, PlotRangePadding -> None, PlotRange -> {{0, 1}, {-1, 1}}], tex["\\mathrm{Level}\\ " <> ToString[l], 17]}, {l, Keys[colors]}],
  Spacings -> {.65, 1.3}, Alignment -> Left];
figure = Grid[{{panel, legend, ""}}, Spacings -> {1, 0}, Alignment -> Center, Background -> White];
Export[FileNameJoin[{folder, "peninsulas.pdf"}], figure];
Export[FileNameJoin[{folder, "peninsulas.png"}], figure, ImageResolution -> 160];
Quiet[CloseKernels[]];
