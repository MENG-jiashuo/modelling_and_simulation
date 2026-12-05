(* ::Package:: *)
(* src/experiments/T08b_M1b_hysteresis.wl — T08b：M1b（固定天敌 y0，Holling II）的鞍结分岔与迟滞
   模型：x' = x(1-x) - c x - x y0/(1+q x)，正平衡满足 g(x) = (1-c-x)(1+q x) = y0。
   预测（docs/progress.md）：y_TC = 1-c；q(1-c) > 1 时 y_SN = (1+q(1-c))^2/(4q)，峰值 x_p = (q(1-c)-1)/(2q)。
   方法：准静态上行/下行扫描（每步积分 T_settle 并从上一步终值出发）+ 解析分支 + 特征值核验。
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T08b_M1b_hysteresis.wl *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

pv0 = physValues[]; gN = nondimGroups[pv0]; Ps = gN["Ps"]; kCap = pv0["K"];
qH = scanParams["M1b_qHyst"]; qN = scanParams["M1b_qNoHyst"];
cMain = scanParams["M1b_cMain"]; cBase = scanParams["M1b_cBaseline"];
{yLo, yHi} = scanParams["M1b_y0Range"]; dy = scanParams["M1b_y0Step"];
Tset = scanParams["M1b_Tsettle"]; kick = scanParams["M1b_kick"];
yUp = Range[yLo, yHi, dy]; yDown = Reverse[yUp];
Print["== T08b  q_hyst = ", qH, " (physical a h K = ", gN["q"], "), q_noHyst = ", qN,
  ", y0 step = ", dy, ", T_settle = ", Tset, ", kick = ", kick];

(* =====================================================================
   1. 符号核对：鞍结点公式与正分支特征值
   ===================================================================== *)
ClearAll[xS, yS, cS, qS];
gS = (1 - cS - xS) (1 + qS xS);
foldSol = Solve[{gS == yS, D[gS, xS] == 0}, {xS, yS}];
foldOK = Simplify[{xS, yS} /. First[foldSol]] - {(qS (1 - cS) - 1)/(2 qS), (1 + qS (1 - cS))^2/(4 qS)};
Print["[", If[Simplify[foldOK] === {0, 0}, "PASS", "FAIL"], "] fold: x_p = (q(1-c)-1)/(2q), y_SN = (1+q(1-c))^2/(4q)"];
(* 正平衡处 f'(xs) = xs g'(xs)/(1+q xs)：g' < 0 的上半支稳定，g' > 0 的下半支不稳定 *)
eigBranch = Simplify[(D[rhsM1bNondim[xS, cS, qS, yS], xS] /. yS -> gS) - xS D[gS, xS]/(1 + qS xS)];
Print["[", If[eigBranch === 0, "PASS", "FAIL"], "] eigenvalue on positive branch = x* g'(x*)/(1+q x*)"];
Print["[", If[(D[rhsM1bNondim[xS, cS, qS, yS], xS] /. xS -> 0) === 1 - cS - yS, "PASS", "FAIL"],
  "] eigenvalue at x = 0 is 1 - c - y0  -> x = 0 stable iff y0 > 1 - c"];

theory[q_, c_] := <|"yTC" -> 1. - c,
  "ySN" -> If[q (1 - c) > 1, (1 + q (1 - c))^2/(4 q), Missing["NoFold"]],
  "xp" -> (q (1 - c) - 1)/(2 q), "xAfterUpJump" -> Max[(q (1 - c) - 1)/q, 0.]|>;

(* =====================================================================
   2. 准静态扫描
   ===================================================================== *)
fOf[q_, c_] := Function[y0, Function[x, rhsM1bNondim[x, c, q, y0]]];
eig1b[x_, q_, c_, y0_] := D[rhsM1bNondim[z, c, q, y0], z] /. z -> x;

runCase[q_, c_] := Module[{up, down, th, upJ, downJ, merged, lamUp, lamDown, nTransient, t0},
  th = theory[q, c];
  t0 = AbsoluteTime[];
  up = quasiStaticScan[fOf[q, c], yUp, 1. - c, Tset, kick, refOpts[]];
  down = quasiStaticScan[fOf[q, c], yDown, 0., Tset, kick, refOpts[]];
  upJ = firstCrossing[up, # < 10^-3 &];        (* 上分支 -> x≈0 *)
  downJ = firstCrossing[down, # > 10^-3 &];    (* x≈0 -> 上分支 *)
  (* 每个扫描终点的特征值：吸引子应满足 lambda <= 0；正值说明该点尚未收敛（暂态） *)
  lamUp = eig1b[#[[2]], q, c, #[[1]]] & /@ up;
  lamDown = eig1b[#[[2]], q, c, #[[1]]] & /@ down;
  nTransient = Count[Join[lamUp, lamDown], l_ /; l > 10^-6];
  merged = Transpose[{yUp, up[[All, 2]], Reverse[down[[All, 2]]]}];
  <|"q" -> q, "c" -> c, "theory" -> th, "up" -> up, "down" -> down, "merged" -> merged,
    "upJump" -> upJ, "downJump" -> downJ, "nTransient" -> nTransient,
    "maxLambda" -> Max[Join[lamUp, lamDown]],
    "transientPoints" -> Select[Join[Transpose[{yUp, up[[All, 2]], lamUp}], Transpose[{yDown, down[[All, 2]], lamDown}]], #[[3]] > 10^-6 &],
    "minX" -> Min[Join[up[[All, 2]], down[[All, 2]]]],
    "seconds" -> AbsoluteTime[] - t0|>];

cases = <|
  "q3_c0" -> runCase[qH, cMain],
  "q3_c03" -> runCase[qH, cBase],
  "q05_c0" -> runCase[qN, cMain]|>;

(* =====================================================================
   3. 与预测比较
   ===================================================================== *)
summaryRows = {};
Do[
  Module[{cs = cases[k], th, upJ, downJ, ySNm, yTCm, eSN, eTC, width, maxDiff, maxDiffAway},
    th = cs["theory"]; upJ = cs["upJump"]; downJ = cs["downJump"];
    Print["--- case ", k, ": q = ", cs["q"], ", c = ", cs["c"], "  (", Round[cs["seconds"], 0.1], " s)"];
    Print["  theory: y_TC = ", th["yTC"], ", y_SN = ", th["ySN"], ", x_p = ", th["xp"]];
    maxDiff = Max[Abs[#[[2]] - #[[3]]] & /@ cs["merged"]];
    maxDiffAway = Max[Abs[#[[2]] - #[[3]]] & /@ Select[cs["merged"], Abs[#[[1]] - th["yTC"]] > 0.02 &]];
    If[!MissingQ[th["ySN"]] && ListQ[upJ] && ListQ[downJ],
      ySNm = upJ[[2]]; yTCm = downJ[[2]];
      eSN = ySNm - th["ySN"]; eTC = yTCm - th["yTC"]; width = ySNm - yTCm;
      Print["  up-scan jump to x~0 between y0 = ", upJ, " -> measured y_SN = ", ySNm, ", error = ", sci[eSN],
        "  (x just before jump = ", Select[cs["up"], #[[1]] == upJ[[1]] &][[1, 2]], ", theory x_p = ", th["xp"], ")"];
      Print["  down-scan jump up between y0 = ", downJ, " -> measured y_TC = ", yTCm, ", error = ", sci[eTC],
        "  (x after jump = ", Select[cs["down"], #[[1]] == yTCm &][[1, 2]], ")"];
      Print["  hysteresis width: measured ", width, " vs theory ", th["ySN"] - th["yTC"]],
      ySNm = yTCm = eSN = eTC = width = "NA";
      Print["  q(1-c) <= 1: no fold expected. x = 1e-3 crossing: up-scan ", upJ, ", down-scan ", downJ,
        " (continuous transition at y_TC = ", th["yTC"], ")"]];
    Print["  max |x_up - x_down| = ", sci[maxDiff], " ; away from y_TC (|y0 - y_TC| > 0.02): ", sci[maxDiffAway]];
    Print["  eigenvalue check: max lambda over scan endpoints = ", sci[cs["maxLambda"]],
      "; endpoints with lambda > 1e-6 (not yet converged): ", cs["nTransient"],
      If[cs["nTransient"] > 0, " at y0 = " <> ToString[cs["transientPoints"][[All, 1]]], ""]];
    Print["  min x over all scan endpoints = ", sci[cs["minX"]]];
    AppendTo[summaryRows, {k, cs["q"], cs["c"], th["yTC"], yTCm, eTC, th["ySN"] /. _Missing -> "NA", ySNm, eSN,
      If[MissingQ[th["ySN"]], 0, th["ySN"] - th["yTC"]], width, maxDiff, maxDiffAway, cs["maxLambda"], cs["nTransient"]}];
    exportCSV["T08b_scan_" <> k, {"y0", "x_end_upScan", "x_end_downScan"}, cs["merged"]]],
  {k, Keys[cases]}];
exportCSV["T08b_summary",
  {"case", "q", "c", "yTC_theory", "yTC_measured_downScan", "yTC_error", "ySN_theory", "ySN_measured_upScan", "ySN_error",
   "width_theory", "width_measured", "max_abs_up_minus_down", "max_abs_up_minus_down_away_from_yTC", "max_eigenvalue_at_endpoints", "n_unconverged_endpoints"},
  summaryRows];

(* =====================================================================
   4. 图
   ===================================================================== *)
(* 解析分支：x = 0（y0 > 1-c 稳定）与正分支 y0 = g(x)（g' < 0 稳定） *)
branchGraphics[q_, c_, yRange_] := Module[{g, xp, xmax = 1 - c, stableX, unstableX},
  g[x_] := (1 - c - x) (1 + q x);
  xp = (q (1 - c) - 1)/(2 q);
  {
    Directive[Black, AbsoluteThickness[2.5]],
    Line[Table[{g[x], x}, {x, Max[xp, 0], xmax, xmax/400}]],
    Line[{{1 - c, 0}, {yRange[[2]], 0}}],
    Directive[Black, AbsoluteThickness[1.5], Dashed],
    If[xp > 0, Line[Table[{g[x], x}, {x, 0, xp, xp/200}]], {}],
    Line[{{yRange[[1]], 0}, {1 - c, 0}}]
  }];

scanPlot[case_, yRange_, label_, legPos_: {0.21, 0.33}] := Module[{cs = cases[case], th, sub, tp, rt, xMax},
  th = cs["theory"];
  sub[l_] := l[[1 ;; -1 ;; 15]];
  xMax = 1.05 (1 - cs["c"]);
  tp = Table[{y, ToString[NumberForm[y Ps, {3, 1}]]}, {y, Ceiling[yRange[[1]], 0.2], yRange[[2]], 0.2}];
  rt = Table[{xv, ToString[Round[xv kCap]]}, {xv, 0, xMax, 0.2}];
  Show[
    Graphics[branchGraphics[cs["q"], cs["c"], yRange]],
    ListPlot[{sub[cs["up"]], sub[cs["down"]]},
      PlotStyle -> {Directive[RGBColor[0.15, 0.35, 0.75], PointSize[0.012]], Directive[RGBColor[0.85, 0.35, 0.1], PointSize[0.012]]},
      PlotMarkers -> {"\[FilledUpTriangle]", "\[FilledDownTriangle]"}],
    Graphics[{Gray, Dotted, Line[{{th["yTC"], -0.05}, {th["yTC"], xMax}}],
      If[MissingQ[th["ySN"]], {}, Line[{{th["ySN"], -0.05}, {th["ySN"], xMax}}]]}],
    Frame -> True, Axes -> False, ImageSize -> 520, AspectRatio -> 0.65, PlotRangeClipping -> True,
    BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
    PlotRange -> {yRange, {-0.05, xMax}},
    FrameTicks -> {{Automatic, rt}, {Automatic, tp}},
    FrameLabel -> {{"x = N / K", "N (boar)"}, {"y0 = a P0 / r", "P0 (leopards, baseline r/a = 33.3)"}},
    PlotLabel -> label,
    Epilog -> Inset[Style[Column[{
        LineLegend[{Directive[Black, AbsoluteThickness[2.5]], Directive[Black, Dashed]}, {"stable equilibrium (theory)", "unstable equilibrium (theory)"}],
        PointLegend[{RGBColor[0.15, 0.35, 0.75], RGBColor[0.85, 0.35, 0.1]}, {"up-scan (y0 increasing)", "down-scan (y0 decreasing)"},
          LegendMarkers -> {{"\[FilledUpTriangle]", 9}, {"\[FilledDownTriangle]", 9}}]}], 10], Scaled[legPos]]]];

figMain = Show[scanPlot["q3_c0", {0.5, 1.6}, "M1b hysteresis: q = 3, c = 0 (fixed predator density y0)"],
  Graphics[{Black, Text[Style["y_TC = 1", 10], {1.0, 0.95}, {1.1, 0}], Text[Style["y_SN = 4/3", 10], {4/3, 0.95}, {-1.1, 0}],
    Arrowheads[0.03], RGBColor[0.15, 0.35, 0.75], Arrow[{{1.345, 1/3}, {1.345, 0.03}}],
    RGBColor[0.85, 0.35, 0.1], Arrow[{{0.985, 0.03}, {0.985, 0.64}}]}]];
exportFig["T08b_hysteresis_loop", figMain];

figCtrl = GraphicsRow[{
    scanPlot["q3_c03", {0.5, 1.0}, "q = 3, c = 0.3 (baseline control): narrower loop", {0.76, 0.72}],
    scanPlot["q05_c0", {0.5, 1.6}, "q = 0.5, c = 0: no hysteresis", {0.7, 0.72}]}, ImageSize -> 1100, Spacings -> 20];
exportFig["T08b_hysteresis_controls", figCtrl];

(* 双稳：y0 = 1.15、q = 3、c = 0 时不同初值的物理时间曲线 *)
yB = 1.15; cB = 0.; qB = qH;
rootsB = Sort[x /. NSolve[(1 - cB - x) (1 + qB x) == yB && x > 0, x, Reals]];
Print["Bistability example y0 = ", yB, " (P0 = ", Round[yB Ps, 0.1], " leopards): positive equilibria x = ", rootsB,
  " -> N = ", Round[kCap rootsB], " boar; separatrix (unstable) N = ", Round[kCap rootsB[[1]]]];
x0B = {0.02, 0.05, 0.08, 0.095, 0.12, 0.3, 0.7, 1.0};
solsB = Table[solve1D[rhsM1bNondim[#, cB, qB, yB] &, x0, 60., refOpts[]], {x0, x0B}];
tMaxYr = 60./pv0["r"];
palB = Table[If[x0 < rootsB[[1]], RGBColor[0.85, 0.35, 0.1], RGBColor[0.15, 0.35, 0.75]], {x0, x0B}];
figBi = Show[
  Plot[Evaluate[kCap #[pv0["r"] t] & /@ solsB], {t, 0, tMaxYr}, PlotStyle -> palB, PlotRange -> {0, 10500}],
  Plot[{kCap rootsB[[1]], kCap rootsB[[2]]}, {t, 0, tMaxYr}, PlotStyle -> {Directive[Black, Dashed], Directive[Black, Dotted]}],
  Evaluate[Sequence @@ $plotStyle],
  FrameLabel -> {"t (yr)", "N (boar)"},
  PlotLabel -> "M1b bistability at y0 = 1.15 (P0 = 38.3 leopards), q = 3, u = 0",
  Epilog -> Inset[Column[{
      LineLegend[{RGBColor[0.15, 0.35, 0.75], RGBColor[0.85, 0.35, 0.1], Directive[Black, Dashed], Directive[Black, Dotted]},
        {"N0 above threshold -> high state", "N0 below threshold -> collapse to 0",
         "unstable equilibrium N = " <> ToString[Round[kCap rootsB[[1]]]], "stable equilibrium N = " <> ToString[Round[kCap rootsB[[2]]]]}]}],
    Scaled[{0.7, 0.82}]]];
exportFig["T08b_bistability_timeseries", figBi];

Print["== T08b done. Figures: T08b_hysteresis_loop, T08b_hysteresis_controls, T08b_bistability_timeseries"];
