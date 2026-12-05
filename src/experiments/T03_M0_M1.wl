(* ::Package:: *)
(* src/experiments/T03_M0_M1.wl — T03：M0/M1 实现与验证（E0 + c=1 阈值）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T03_M0_M1.wl
   输出：figures/T03_*.png|pdf，results/T03_*.csv，并在终端打印验收数字。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[];
pp = <|"r" -> p["r"], "K" -> p["K"]|>;
g = nondimGroups[p];
fmt[v_] := ToString[NumberForm[v, {4, 2}]];
Print["== T03  r = ", p["r"], " /yr, K = ", p["K"], ", N0 = ", p["N0"], ", u0 = ", p["u0"], " /yr, c0 = ", g["c"]];

(* =====================================================================
   Part A. M0：NDSolve 对照解析解（E0）
   ===================================================================== *)
tEndM0 = 40.;                                  (* 年，约 20 个 1/r *)
n0List = {1000., p["N0"], 15000.};              (* 低于 K、基线初值、高于 K *)
tGrid = Subdivide[0., tEndM0, 2000];

m0Err[n0_, opts___] := Module[{sol, err},
  sol = solve1D[rhsM0Dim[#, pp] &, n0, tEndM0, opts];
  err = Abs[sol[#] - solM0Exact[#, n0, pp]] & /@ tGrid;
  {sol, err}];

m0Default = Table[m0Err[n0], {n0, n0List}];
m0Tight = Table[m0Err[n0, refOpts[]], {n0, n0List}];

maxRelDefault = Max[#[[2]]] & /@ m0Default / p["K"];
maxRelTight = Max[#[[2]]] & /@ m0Tight / p["K"];
Print["M0 max|N_num - N_exact|/K  (NDSolve default):        ", sci[maxRelDefault]];
Print["M0 max|N_num - N_exact|/K  (PrecisionGoal 12, AccuracyGoal 14, InterpolationOrder All): ", sci[maxRelTight]];
(* 诊断：只在求解器自身步点上比较（排除插值误差） *)
stepErr = Table[Module[{sol = solve1D[rhsM0Dim[#, pp] &, n0, tEndM0], st},
    st = Flatten[sol["Grid"]]; Max[Abs[sol[#] - solM0Exact[#, n0, pp]] & /@ st]/p["K"]], {n0, n0List}];
Print["M0 default NDSolve, error only at solver steps /K: ", sci[stepErr], "  -> default dense-output interpolation dominates the grid error"];

exportCSV["T03_M0_error",
  {"N0_boar", "maxAbsErr_default_boar", "maxRelErr_default", "maxRelErr_default_atSolverSteps", "maxAbsErr_tight_boar", "maxRelErr_tight"},
  Transpose[{n0List, Max /@ m0Default[[All, 2]], maxRelDefault, stepErr, Max /@ m0Tight[[All, 2]], maxRelTight}]];

colors = {RGBColor[0.15, 0.35, 0.75], RGBColor[0.85, 0.35, 0.1], RGBColor[0.2, 0.6, 0.3]};
figM0a = Show[
  Plot[Evaluate[Table[solM0Exact[t, n0, pp], {n0, n0List}]], {t, 0, tEndM0},
    PlotStyle -> colors, PlotLegends -> Placed[LineLegend[colors,
      ("analytic, N0 = " <> ToString[Round[#]]) & /@ n0List], After]],
  ListPlot[Table[{#, m0Tight[[k, 1]][#]} & /@ Subdivide[0., tEndM0, 40], {k, Length[n0List]}],
    PlotStyle -> (Directive[#, PointSize[0.012]] & /@ colors), PlotMarkers -> "OpenMarkers",
    PlotLegends -> Placed[{"NDSolve (markers)"}, After]],
  Plot[p["K"], {t, 0, tEndM0}, PlotStyle -> Directive[Gray, Dashed]],
  Evaluate[Sequence @@ $plotStyle], PlotRange -> {0, 16000},
  FrameLabel -> {"t (yr)", "N (boar)"},
  PlotLabel -> "M0: NDSolve (markers) vs analytic (lines)"];

figM0b = ListLogPlot[
  Join[
    Table[Transpose[{tGrid, Clip[m0Default[[k, 2]], {10.^-16, Infinity}]/p["K"]}], {k, Length[n0List]}],
    Table[Transpose[{tGrid, Clip[m0Tight[[k, 2]], {10.^-16, Infinity}]/p["K"]}], {k, Length[n0List]}]],
  Joined -> True,
  PlotStyle -> Join[colors, Directive[#, Dashed] & /@ colors],
  PlotLegends -> Placed[LineLegend[Join[colors, Directive[#, Dashed] & /@ colors],
    Join[("NDSolve default, N0 = " <> ToString[Round[#]]) & /@ n0List,
         ("PG12, AG14, InterpOrder All, N0 = " <> ToString[Round[#]]) & /@ n0List], LegendLayout -> {"Column", 2}], Below],
  Evaluate[Sequence @@ $plotStyle], PlotRange -> {10.^-16, 10.^-4},
  FrameLabel -> {"t (yr)", "|N_num - N_exact| / K"},
  PlotLabel -> "M0: error |N_num - N_exact| / K (log scale)"];
(* 注：Clip 只用于对数坐标显示 0 误差点，不改动任何解。 *)

exportFig["T03_M0_analytic_vs_numeric", Column[{figM0a, figM0b}, Spacings -> 2]];

(* =====================================================================
   Part B. M1：平衡点、特征值、c = 1 阈值（无量纲 x' = x(1-x) - c x）
   ===================================================================== *)
Clear[xs, cs];
eqM1 = xs /. Solve[rhsM1Nondim[xs, cs] == 0, xs];
Print["M1 equilibria (symbolic c): x* = ", eqM1];
jacM1 = D[rhsM1Nondim[xs, cs], xs];
Print["M1 eigenvalue at x=0: ", jacM1 /. xs -> 0, " ; at x=1-c: ", Simplify[jacM1 /. xs -> 1 - cs]];

(* 长时间积分扫描 c *)
{cMin, cMax} = scanParams["cRange"]; dc = scanParams["cStep"];
cList = Range[cMin, cMax, dc];
tauEnd = numerics["M1_tauEnd"];
x0 = g["x0"];
xTheory[c_] := Max[1 - c, 0.];

scanM1 = Table[
  Module[{sol, xEnd, rate, lamTheory},
    sol = solve1D[rhsM1Nondim[#, c] &, x0, tauEnd, refOpts[]];
    xEnd = sol[tauEnd];
    lamTheory = -Abs[1 - c];                 (* 稳定平衡处的特征值 *)
    rate = If[Abs[1 - c] < 0.005, Missing["c=1"], relaxationRate[sol, xTheory[c], tauEnd]];
    {c, xEnd, xTheory[c], Abs[xEnd - xTheory[c]], lamTheory, rate}],
  {c, cList}];

errAway = Max[Select[scanM1, Abs[#[[1]] - 1] >= 0.05 &][[All, 4]]];
errAtOne = First[Select[scanM1, Abs[#[[1]] - 1] < 10^-9 &]][[4]];
rateRows = Select[scanM1, NumericQ[#[[6]]] &];
rateRelErr = Max[Abs[#[[6]] + #[[5]]]/Abs[#[[5]]] & /@ rateRows];
Print["M1 scan: max |x_end - x*| for |c-1| >= 0.05: ", sci[errAway]];
Print["M1 scan: |x_end - 0| at c = 1 (tau_end = ", tauEnd, "): ", errAtOne,
  "  (theory x0/(1+x0 tau) = ", x0/(1 + x0 tauEnd), ")"];
Print["M1 measured relaxation rate vs |1-c|: max relative error = ", sci[rateRelErr],
  " over ", Length[rateRows], " values of c"];

exportCSV["T03_M1_scan_c",
  {"c", "x_end_numeric", "x_star_theory", "abs_error", "eigenvalue_theory", "relaxation_rate_measured"},
  scanM1 /. _Missing -> "NA"];

(* 图 1：平衡分支 vs c（跨临界分岔） *)
figM1bif = Show[
  Plot[{1 - c, 0}, {c, 0, 1}, PlotStyle -> {Directive[Black, Thick], Directive[Black, Dashed]}],
  Plot[{1 - c, 0}, {c, 1, 1.5}, PlotStyle -> {Directive[Black, Dashed], Directive[Black, Thick]}],
  ListPlot[scanM1[[All, {1, 2}]], PlotStyle -> Directive[Red, PointSize[0.01]]],
  Graphics[{Gray, Dashed, Line[{{1, -0.5}, {1, 1.1}}], Black,
    Text[Style["transcritical\nc = 1 (u = r)", 11], {1.02, 0.65}, {-1, 0}]}],
  Evaluate[Sequence @@ $plotStyle], PlotRange -> {{0, 1.5}, {-0.55, 1.05}},
  FrameLabel -> {"c = u / r", "x* = N* / K"},
  PlotLabel -> "M1: transcritical bifurcation at c = 1",
  Epilog -> Inset[Column[{LineLegend[{Directive[Black, Thick], Directive[Black, Dashed]},
    {"stable branch (theory)", "unstable branch (theory)"}],
    PointLegend[{Red}, {"NDSolve x(tau = 2000), x0 = 0.7"}, LegendMarkers -> {"\[FilledCircle]", 10}]}], Scaled[{0.3, 0.2}]]];
exportFig["T03_M1_bifurcation_c", figM1bif];

(* 图 2：特征值 vs 实测弛豫率（临界减速） *)
figM1rate = Show[
  Plot[Abs[1 - c], {c, 0, 1.5}, PlotStyle -> Directive[Black, Thick]],
  ListPlot[rateRows[[All, {1, 6}]], PlotStyle -> Directive[Red, PointSize[0.011]]],
  Evaluate[Sequence @@ $plotStyle], PlotRange -> {0, 1.05},
  FrameLabel -> {"c = u / r", "relaxation rate (per unit tau)"},
  PlotLabel -> "M1: eigenvalue vs relaxation rate fitted from NDSolve",
  Epilog -> Inset[Column[{LineLegend[{Directive[Black, Thick]}, {"|eigenvalue| = |1 - c| (theory)"}],
    PointLegend[{Red}, {"decay rate fitted from NDSolve tail"}, LegendMarkers -> {"\[FilledCircle]", 10}],
    Style["critical slowing down at c = 1", 11]}], Scaled[{0.55, 0.85}]]];
exportFig["T03_M1_relaxation_rate", figM1rate];

(* 图 3：有量纲时间曲线（不同控制率 u） *)
uList = {0., 0.15, 0.3, 0.45, 0.5, 0.6};
tEndM1 = 60.;
m1Sols = Table[solve1D[rhsM1Dim[#, u, pp] &, p["N0"], tEndM1, refOpts[]], {u, uList}];
pal = ColorData[97] /@ Range[Length[uList]];
figM1ts = Show[
  Plot[Evaluate[Through[m1Sols[t]]], {t, 0, tEndM1}, PlotStyle -> pal,
    PlotLegends -> Placed[LineLegend[pal, ("u = " <> fmt[#] <> " /yr  (c = " <> fmt[#/p["r"]] <> ")") & /@ uList], After]],
  Plot[Evaluate[Max[p["K"] (1 - #/p["r"]), 0] & /@ uList], {t, 0, tEndM1}, PlotStyle -> (Directive[#, Dotted] & /@ pal)],
  Plot[p["Ntarget"], {t, 0, tEndM1}, PlotStyle -> Directive[Gray, Dashed, Thick]],
  Graphics[Text[Style["N_target = 3500 (scenario)", 10, Gray], {52, 3150}]],
  Evaluate[Sequence @@ $plotStyle], PlotRange -> {0, 10500},
  FrameLabel -> {"t (yr)", "N (boar)"},
  PlotLabel -> "M1: N(t) under constant control u; dotted = K(1 - u/r)"];
exportFig["T03_M1_time_series", figM1ts];

m1Final = Table[{uList[[k]], m1Sols[[k]][tEndM1], Max[p["K"] (1 - uList[[k]]/p["r"]), 0.]}, {k, Length[uList]}];
Print["M1 physical, N(60 yr) vs K(1-u/r): ", m1Final];
exportCSV["T03_M1_physical_u", {"u_per_yr", "N_at_60yr_boar", "N_star_theory_boar"}, m1Final];

Print["== T03 done. Figures: T03_M0_analytic_vs_numeric, T03_M1_bifurcation_c, T03_M1_relaxation_rate, T03_M1_time_series"];
