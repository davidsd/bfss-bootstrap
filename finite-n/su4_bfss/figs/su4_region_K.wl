(* SU(4) BFSS: the allowed region in (<tr X^2>, <K>) by level, levels 4-11 (2026-12-07). Same template as
   the SU(3) runs' su3_region_K.wl (the paper figure su(3)/su3_region_K_L10.pdf: frame, ranges, fonts STIXGeneral, sizes
   950.4 x 475.2 pt, frame 104.544-741.312 x 66.528-460.944, colours, legend), with SU(4)'s levels.

   Axes: x = <tr X^2> (the engine's x2), y = <K> (kinetic_per_component).
   Data: su4_levels.csv (series,path,i,x2,K) from scripts/fig/penin_outline.py: per level the outline of the allowed
   region = the intersection of the support half-planes a x2 + b K <= h over the bounded directions of a support scan,
   clipped to the window [0, 1.4] x [0, 1.2] and drawn without the window's edges (every level is open to the right:
   x2 has no upper bound through level 11); series "region" = level 4's clipped polygon (the grey region).
     levels 4-9: the engine's support scan (n26, MQM_SCAN with refinement, workstation C job 2822);
     levels 10, 11: sdpa-dd k9 on the reduced SDPs of the n26 runs (workstation A, jobs 1566 and later).
   Optional zoom panel: zoom = {{x0, x1}, {y0, y1}} set before loading draws that window (levels >= zoomFrom, default 8)
   enlarged inside the frame, with its outline on the main plot.
   Run: wolframscript -code 'outName = "..."; Get["su4_region_K.wl"]' -> OUTNAME.pdf (+ .png) in this folder; a headless
   kernel writes the PDF page at 72/100 of the size asked for: figscript brings it to 950.4 x 475.2 pt with Ghostscript. *)

dir = Quiet@Check[If[$InputFileName =!= "", DirectoryName[ExpandFileName[$InputFileName]], NotebookDirectory[]], Directory[]];
outName = If[ValueQ[outName], outName, "su4_region_K_L11"];
zoomFrom = If[ValueQ[zoomFrom], zoomFrom, 8];

font = "STIXGeneral";
d = Import[FileNameJoin[{dir, "su4_levels.csv"}], "CSV"];
If[!ListQ[d] || Length[d] < 2 || d[[1]] =!= {"series", "path", "i", "x2", "K"}, Print["bad su4_levels.csv"]; Quiet@CloseKernels[]; Exit[1]];
d = Rest[d];
paths[s_] := Module[{r = Select[d, ToString[#[[1]]] === ToString[s] &]},
   Table[SortBy[Select[r, #[[2]] == p &], #[[3]] &][[All, 4 ;; 5]], {p, Union[r[[All, 2]]]}]];
region = First[paths["region"]];
levels = Select[Range[4, 13], paths[#] =!= {} &];
curves = Association[Table[L -> paths[L], {L, levels}]];

colors = <|4 -> GrayLevel[0.5], 5 -> RGBColor[0, 1, 0], 6 -> RGBColor[0, 0, 1], 7 -> RGBColor[1, 0, 0],
   8 -> RGBColor[0.5, 0, 0.5], 9 -> GrayLevel[0], 10 -> RGBColor[0.8, 0.5, 0],
   11 -> RGBColor[0, 0.55, 0.75], 12 -> RGBColor[0.9, 0.1, 0.5], 13 -> RGBColor[0, 0.45, 0]|>;
curve[L_] := {colors[L], AbsoluteThickness[1.3], CapForm["Round"], JoinForm["Round"], Line /@ curves[L]};

(* the original frame geometry *)
{W, H} = {950.4, 475.2};
pad = {{104.544, W - 741.312}, {66.528, H - 460.944}};
tickStyle = {FontFamily -> font, FontSize -> 17, FontColor -> Black};
lab[s_] := Style[s, FontFamily -> font, FontSize -> 26, FontColor -> Black];
xLabel = lab[Row[{"\[LeftAngleBracket]", "tr\[ThinSpace]", Superscript[Style["X", Italic], 2], "\[RightAngleBracket]"}]];
yLabel = lab[Row[{"\[LeftAngleBracket]", Style["K", Italic], "\[RightAngleBracket]"}]];

zoomOn = ValueQ[zoom] && MatchQ[zoom, {{_?NumericQ, _?NumericQ}, {_?NumericQ, _?NumericQ}}];
zoomParts = If[zoomOn,
   Module[{zw = zoom[[1, 2]] - zoom[[1, 1]], zh = zoom[[2, 2]] - zoom[[2, 1]], x0 = If[ValueQ[zoomAt], zoomAt[[1]], 0.725],
     y0 = If[ValueQ[zoomAt], zoomAt[[2]], 0.205], wUnits = If[ValueQ[zoomWidth], zoomWidth, 0.535], panel, ar},
    ar = (zh 358.56)/(zw 489.82);
    panel = Graphics[{Table[curve[L], {L, Select[levels, # >= zoomFrom &]}]},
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
    Text[Style["SU(4)", FontFamily -> font, FontSize -> 20], Scaled[{0.03, 0.05}], {-1, -1}]},
   PlotRange -> {{0, 1.3}, {0, 1.1}}, PlotRangeClipping -> True, PlotRangePadding -> None,
   AspectRatio -> (H - Total[pad[[2]]])/(W - Total[pad[[1]]]), ImageSize -> W, ImagePadding -> pad,
   Frame -> True, FrameStyle -> Directive[Black, AbsoluteThickness[1.4]], FrameTicksStyle -> tickStyle,
   FrameTicks -> {{Automatic, None}, {Automatic, None}}, FrameLabel -> {xLabel, yLabel},
   LabelStyle -> {FontFamily -> font, FontSize -> 17, FontColor -> Black}, Background -> White];

(* legend in page coordinates, as the original *)
nL = Length[levels]; step = Min[39.46875, 360./(nL - 1)]; top = H/2 + step (nL - 1)/2;
legend = Table[With[{L = levels[[j]], y = top - (j - 1) step},
    {{colors[L], AbsoluteThickness[2.2], CapForm["Round"], Line[{{774.72, y}, {800.32, y}}]},
     Text[Style["Level " <> ToString[L], FontFamily -> font, FontSize -> 16, FontColor -> Black], {813.12, y}, {-1, 0}]}],
   {j, nL}];

fig = Graphics[{Inset[main, {0, 0}, ImageScaled[{0, 0}], {W, H}], legend},
   PlotRange -> {{0, W}, {0, H}}, ImageSize -> {W, H}, AspectRatio -> H/W, ImagePadding -> 0,
   PlotRangePadding -> None, Background -> White];

pdf = Export[FileNameJoin[{dir, outName <> ".pdf"}], fig];
png = Export[FileNameJoin[{dir, outName <> ".png"}], fig, ImageResolution -> 150];
Print["levels drawn: ", levels, "; runs per level: ", Map[Length, curves], "; region vertices: ", Length[region]];
Print["x2 ranges in the data: ", KeyValueMap[#1 -> MinMax[Flatten[#2, 1][[All, 1]]] &, curves]];
Print["exported: ", pdf, " ", png];
If[FailureQ[pdf] || FailureQ[png], Print["export failed"]; Quiet@CloseKernels[]; Exit[1]];
Quiet@CloseKernels[];
Exit[0];
