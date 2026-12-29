(* SU(3) BFSS: the allowed region in (<tr X^2>, <K>) by level, the paper figure su(3)/su3_region_K_L10.pdf (Overleaf
   project 69657eddd2868911003ce0a8) extended with the L11, L12, L13 islands (2026-11-25).

   Axes: x = <tr X^2> (the engine's x2), y = <K> (kinetic_per_component). Same frame, ranges, fonts (STIXGeneral),
   sizes (950.4 x 475.2 pt, frame 104.544-741.312 x 66.528-460.944) and colours as the original.
   Data:
     su3_levels4-10_from_pdf.csv  levels 4-10 and the gray region, recovered from the original PDF's vector paths by
                                  scripts/extract_su3_fig.py (the plotted polylines, to ~3e-9; source notebook not at hand)
     island_L<n>.csv              (kind,i,x2,K) from scripts/island_polygon.py on the GPU SDPB support scans (svscan.py):
                                  "outer" = the polygon cut out by the supporting half-planes (drawn), "inner" = touching points
   Optional zoom panel: when zoom = {{x0, x1}, {y0, y1}} is set before the file is loaded, that window (levels >= 10) is
   drawn enlarged inside the frame, in the empty band between level 9's lower branch and level 10's island, with its
   outline marked on the main plot. Not in the original figure: a variant for islands too small for the full frame
   (L12 is 0.078 long and ~0.005 wide).
   Run (Slurm; scripts/fig_pi.sh OUTNAME [zoom]): wolframscript -code 'outName = "..."; Get["su3_region_K.wl"]'
   -> OUTNAME.pdf (+ .png) in this folder. A headless kernel writes the PDF page at 72/100 of the size asked for
   (685 x 343 pt): fig_pi.sh brings it to the original's 950.4 x 475.2 pt with Ghostscript. *)

dir = Quiet@Check[If[$InputFileName =!= "", DirectoryName[ExpandFileName[$InputFileName]], NotebookDirectory[]], Directory[]];
outName = If[ValueQ[outName], outName, "su3_region_K_L13"];

font = "STIXGeneral";
readCSV[f_] := Module[{d = Import[FileNameJoin[{dir, f}], "CSV"]},
  If[!ListQ[d] || Length[d] < 2, Return[$Failed]]; d];

(* levels 4-10 and the shaded region, from the original figure *)
old = readCSV["su3_levels4-10_from_pdf.csv"];
If[old === $Failed || old[[1]] =!= {"series", "path", "i", "x2", "K"}, Print["bad su3_levels4-10_from_pdf.csv"]; Exit[1]];
old = Rest[old];
series[s_] := SortBy[Select[old, ToString[#[[1]]] === ToString[s] &], #[[3]] &][[All, 4 ;; 5]];
region = series["region"];
oldLevels = Association[Table[L -> series[L], {L, 4, 10}]];

(* islands from the GPU SDPB scans; a level whose file is missing is left out (and reported) *)
islandFile[L_] := FileNameJoin[{dir, "island_L" <> ToString[L] <> ".csv"}];
islands = Association[Table[If[FileExistsQ[islandFile[L]],
     Module[{d = Import[islandFile[L], "CSV"]},
      If[d[[1]] =!= {"kind", "i", "x2", "K"}, Print["bad header in ", islandFile[L]]; Exit[1]];
      L -> SortBy[Select[Rest[d], #[[1]] === "outer" &], #[[2]] &][[All, 3 ;; 4]]],
     Print["missing ", islandFile[L]]; Nothing], {L, 11, 13}]];

colors = <|4 -> GrayLevel[0.5], 5 -> RGBColor[0, 1, 0], 6 -> RGBColor[0, 0, 1], 7 -> RGBColor[1, 0, 0],
   8 -> RGBColor[0.5, 0, 0.5], 9 -> GrayLevel[0], 10 -> RGBColor[0.8, 0.5, 0],
   11 -> RGBColor[0, 0.55, 0.75], 12 -> RGBColor[0.9, 0.1, 0.5], 13 -> RGBColor[0, 0.45, 0]|>;
levels = Join[Keys[oldLevels], Keys[islands]];
curve[L_] := {colors[L], AbsoluteThickness[1.3], CapForm["Round"], JoinForm["Round"],
   Line[If[L <= 10, oldLevels[L], Append[islands[L], First[islands[L]]]]]};

(* the original frame geometry *)
{W, H} = {950.4, 475.2};
pad = {{104.544, W - 741.312}, {66.528, H - 460.944}};
tickStyle = {FontFamily -> font, FontSize -> 17, FontColor -> Black};
lab[s_] := Style[s, FontFamily -> font, FontSize -> 26, FontColor -> Black];
xLabel = lab[Row[{"\[LeftAngleBracket]", "tr\[ThinSpace]", Superscript[Style["X", Italic], 2], "\[RightAngleBracket]"}]];
yLabel = lab[Row[{"\[LeftAngleBracket]", Style["K", Italic], "\[RightAngleBracket]"}]];

(* the zoom panel: same scale ratio as the main frame (489.8 pt per unit of x, 358.6 per unit of y), enlarged *)
zoomOn = ValueQ[zoom] && MatchQ[zoom, {{_?NumericQ, _?NumericQ}, {_?NumericQ, _?NumericQ}}];
zoomParts = If[zoomOn,
   Module[{zw = zoom[[1, 2]] - zoom[[1, 1]], zh = zoom[[2, 2]] - zoom[[2, 1]], x0 = 0.725, y0 = 0.205, wUnits = 0.535, panel, ar},
    ar = (zh 358.56)/(zw 489.82);
    panel = Graphics[{Table[curve[L], {L, Select[levels, # >= 10 &]}]},
      PlotRange -> zoom, PlotRangeClipping -> True, PlotRangePadding -> None, AspectRatio -> ar,
      Frame -> True, FrameStyle -> Directive[Black, AbsoluteThickness[1.0]],
      FrameTicks -> {{Automatic, None}, {Automatic, None}},
      FrameTicksStyle -> Directive[FontFamily -> font, FontSize -> 13, FontColor -> Black],
      LabelStyle -> {FontFamily -> font, FontSize -> 13, FontColor -> Black},
      ImagePadding -> {{40, 6}, {22, 6}}, Background -> White];
    {{GrayLevel[0.25], AbsoluteThickness[0.8], Line[{{zoom[[1, 1]], zoom[[2, 1]]}, {zoom[[1, 2]], zoom[[2, 1]]}, {zoom[[1, 2]], zoom[[2, 2]]},
        {zoom[[1, 1]], zoom[[2, 2]]}, {zoom[[1, 1]], zoom[[2, 1]]}}]},
     Inset[panel, {x0, y0}, ImageScaled[{0, 0}], {wUnits, Automatic}]}], {}];

main = Graphics[{
    {GrayLevel[0.9], EdgeForm[], Polygon[region]},
    Table[curve[L], {L, levels}], zoomParts,
    Text[Style["SU(3)", FontFamily -> font, FontSize -> 20], Scaled[{0.03, 0.05}], {-1, -1}]},
   PlotRange -> {{0, 1.3}, {0, 1.1}}, PlotRangeClipping -> True, PlotRangePadding -> None,
   AspectRatio -> (H - Total[pad[[2]]])/(W - Total[pad[[1]]]), ImageSize -> W, ImagePadding -> pad,
   Frame -> True, FrameStyle -> Directive[Black, AbsoluteThickness[1.4]], FrameTicksStyle -> tickStyle,
   FrameTicks -> {{Automatic, None}, {Automatic, None}}, FrameLabel -> {xLabel, yLabel},
   LabelStyle -> {FontFamily -> font, FontSize -> 17, FontColor -> Black}, Background -> White];

(* legend in page coordinates, as the original (lines 774.72-800.32, text at 813.12; L4 at 371.997, step 39.469 there,
   compressed to fit 10 entries) *)
nL = Length[levels]; step = Min[39.46875, 360./(nL - 1)]; top = H/2 + step (nL - 1)/2;
legend = Table[With[{L = levels[[j]], y = top - (j - 1) step},
    {{colors[L], AbsoluteThickness[2.2], CapForm["Round"], Line[{{774.72, y}, {800.32, y}}]},
     Text[Style["Level " <> ToString[L], FontFamily -> font, FontSize -> 16, FontColor -> Black], {813.12, y}, {-1, 0}]}],
   {j, nL}];

(* the panel is placed by the corner of its whole image (padding included): with {0, 0} as the inset's own point the
   frame's corner went to the page corner and the tick and axis labels fell off the page (first render, 2026-11-29) *)
fig = Graphics[{Inset[main, {0, 0}, ImageScaled[{0, 0}], {W, H}], legend},
   PlotRange -> {{0, W}, {0, H}}, ImageSize -> {W, H}, AspectRatio -> H/W, ImagePadding -> 0,
   PlotRangePadding -> None, Background -> White];

pdf = Export[FileNameJoin[{dir, outName <> ".pdf"}], fig, Sequence @@ If[ValueQ[pdfOpts], pdfOpts, {}]];
png = Export[FileNameJoin[{dir, outName <> ".png"}], fig, ImageResolution -> 150];
Print["levels drawn: ", levels, "; islands: ", Map[Length, islands]];
Print["island ranges: ", KeyValueMap[#1 -> {MinMax[#2[[All, 1]]], MinMax[#2[[All, 2]]]} &, islands]];
Print["exported: ", pdf, " ", png];
If[FailureQ[pdf] || FailureQ[png], Print["export failed"]; Quiet@CloseKernels[]; Exit[1]];
Quiet@CloseKernels[];
Exit[0];
