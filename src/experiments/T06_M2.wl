(* ::Package:: *)
(* src/experiments/T06_M2.wl — M2（线性捕食）：平衡点、稳定性、正域、P = 0 退化、入侵/共存条件、相图（T06）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T06_M2.wl
   预测写在 docs/progress.md（2026-12-06 · T06）。
   无量纲形式（design.md §3）：x' = x(1 - c - x - y)，y' = y(αx - δ)。
*)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

g = nondimGroups[]; p = physValues[];
{cB, alB, deB, x0B, y0B} = g /@ {"c", "alpha", "delta", "x0", "y0"};
rB = p["r"];
rhsB = rhsM2Nondim[#, cB, alB, deB] &;
checksM2 = {};
recordM2[name_, ok_, detail_] := (AppendTo[checksM2, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);

(* ================= 1. 符号分析 ================= *)
Clear[xs, ys, cs, as, ds];
f2 = rhsM2Nondim[{xs, ys}, cs, as, ds];
eqSym = Solve[f2 == {0, 0}, {xs, ys}];
Print["Equilibria (symbolic): ", {xs, ys} /. eqSym];
J2 = jacobian2D[f2, {xs, ys}];
coex = {xs -> ds/as, ys -> 1 - cs - ds/as};
recordM2["coexistence point is an equilibrium", Simplify[f2 /. coex] === {0, 0}, ToString[{xs, ys} /. coex, InputForm]];
trCo = Simplify[Tr[J2 /. coex]]; detCo = Simplify[Det[J2 /. coex]];
recordM2["trace at coexistence = -x*", Simplify[trCo + ds/as] === 0, ToString[trCo, InputForm]];
recordM2["det at coexistence = alpha x* y*", Simplify[detCo - as (ds/as) (1 - cs - ds/as)] === 0, ToString[Factor[detCo], InputForm]];
(* 可行共存点：y* > 0 ⇔ α(1 - c) > δ；此时 tr < 0、det > 0 ⇒ 局部渐近稳定（与参数无关） *)
recordM2["coexistence stable whenever feasible",
  Resolve[ForAll[{cs, as, ds}, as > 0 && ds > 0 && cs >= 0 && as (1 - cs) > ds, trCo < 0 && detCo > 0], Reals],
  "for all alpha, delta > 0, c >= 0 with alpha(1-c) > delta"];
(* Dulac：B = 1/(xy) ⇒ div(B f) = -1/y < 0（正象限），所以正象限内没有闭轨（没有极限环） *)
divB = Simplify[D[f2[[1]]/(xs ys), xs] + D[f2[[2]]/(xs ys), ys]];
recordM2["Dulac B = 1/(xy): div(B f) = -1/y", Simplify[divB + 1/ys] === 0, ToString[divB, InputForm]];
(* 无天敌平衡 (1 - c, 0) 处，y 方向特征值 = 入侵增长率 α(1 - c) - δ *)
invSym = Simplify[(J2 /. {xs -> 1 - cs, ys -> 0})[[2, 2]]];
recordM2["invasion rate at (1-c, 0) = alpha(1-c) - delta", Simplify[invSym - (as (1 - cs) - ds)] === 0, ToString[invSym, InputForm]];
(* 与 design.md 的有量纲公式对照：N* = m/(ea)，P* = [r(1 - N*/K) - u]/a，入侵率 eaN_b - m，N_b = K(1 - u/r) *)
nStarDim = p["m"]/(p["e"] p["a"]); pStarDim = (p["r"] (1 - nStarDim/p["K"]) - p["u0"])/p["a"];
invDim = p["e"] p["a"] p["K"] (1 - p["u0"]/p["r"]) - p["m"];
recordM2["dimensional coexistence formula matches nondim (baseline)",
  Max[Abs[toNondim[{nStarDim, pStarDim}, p] - {deB/alB, 1 - cB - deB/alB}]] < 1.*^-12,
  "N* = " <> ToString[nStarDim] <> " boar, P* = " <> ToString[pStarDim] <> " leopards"];
recordM2["dimensional invasion rate = r x nondim rate",
  Abs[invDim - rB (alB (1 - cB) - deB)] < 1.*^-12, "e a N_b - m = " <> ToString[invDim] <> " /yr"];

(* ================= 2. 基线数值 ================= *)
eqB = {{0., 0.}, {1 - cB, 0.}, {deB/alB, 1 - cB - deB/alB}};
jB[pt_] := J2 /. {xs -> pt[[1]], ys -> pt[[2]], cs -> cB, as -> alB, ds -> deB};
eigB = Eigenvalues[jB[#]] & /@ eqB;
classifyEq[ev_] := Which[
  Max[Re[ev]] < 0 && Max[Abs[Im[ev]]] > 0, "stable focus",
  Max[Re[ev]] < 0, "stable node",
  Min[Re[ev]] < 0 < Max[Re[ev]], "saddle",
  True, "unstable"];
Print["Baseline equilibria (c, alpha, delta) = ", {cB, alB, deB}];
Do[Print["  ", eqB[[k]], "  eigenvalues ", eigB[[k]], "  -> ", classifyEq[eigB[[k]]]], {k, 3}];
lamCo = First[SortBy[eigB[[3]], -Im[#] &]];
Print["Coexistence: period 2pi/omega = ", 2 Pi/Im[lamCo], " tau = ", 2 Pi/Im[lamCo]/rB, " yr; decay time 1/|sigma| = ",
  1/Abs[Re[lamCo]], " tau = ", 1/Abs[Re[lamCo]]/rB, " yr"];
exportCSV["T06_M2_equilibria", {"x", "y", "N_boar", "P_leopard", "eig1", "eig2", "type"},
  Table[Join[eqB[[k]], toDim[eqB[[k]], p], ToString[#, InputForm] & /@ eigB[[k]], {classifyEq[eigB[[k]]]}], {k, 3}]];

(* ================= 3. 基线轨迹：正性、有界性、振荡频率与衰减率 ================= *)
TlongM2 = 300.;
runB = solve2DWithMaxima[rhsB, {x0B, y0B}, TlongM2, refOpts[]];
solB = runB["sol"];
gridB = Range[0., TlongM2, 0.01];
valsB = Through[solB[#]] & /@ gridB;
recordM2["positivity along baseline trajectory", Min[valsB] > 0,
  "min x = " <> sci[Min[valsB[[All, 1]]]] <> ", min y = " <> sci[Min[valsB[[All, 2]]]]];
(* 有界：x' ≤ x(1 - c - x) ⇒ x ≤ max(x0, 1 - c) *)
recordM2["boundedness x <= max(x0, 1 - c)", Max[valsB[[All, 1]]] <= Max[x0B, 1 - cB] + 1.*^-12,
  "max x = " <> ToString[Max[valsB[[All, 1]]]]];
oscB = oscillationFromMaxima[runB["xMax"], deB/alB, {1.*^-9, 1.*^-3}];
recordM2["oscillation frequency from trajectory = Im(lambda)", Abs[oscB["omega"]/Im[lamCo] - 1] < 1.*^-4,
  "omega measured " <> ToString[oscB["omega"]] <> " vs " <> ToString[Im[lamCo]] <> " (" <> ToString[oscB["n"]] <> " maxima)"];
recordM2["decay rate from trajectory = Re(lambda)", Abs[oscB["sigma"]/Re[lamCo] - 1] < 1.*^-3,
  "sigma measured " <> ToString[oscB["sigma"]] <> " vs " <> ToString[Re[lamCo]]];
recordM2["long-run state = coexistence point", Max[Abs[Through[solB[TlongM2]] - eqB[[3]]]] < 1.*^-8,
  "|state(300) - eq| = " <> sci[Max[Abs[Through[solB[TlongM2]] - eqB[[3]]]]]];

(* ================= 4. P = 0 退化为 M1 ================= *)
solNoPred = solve2D[rhsB, {x0B, 0.}, 60., refOpts[]];
solM1 = solve1D[rhsM1Nondim[#, cB] &, x0B, 60., refOpts[]];
degDiff = Max[Abs[solNoPred[[1]][#] - solM1[#]] & /@ Range[0., 60., 0.01]];
recordM2["P(0) = 0: y stays 0", Max[Abs[solNoPred[[2]] /@ Range[0., 60., 0.01]]] == 0, "max |y| = 0 exactly"];
recordM2["P(0) = 0: x(tau) equals M1 solution", degDiff < 1.*^-10, "max |x_M2 - x_M1| = " <> sci[degDiff]];

(* ================= 5. 入侵增长率与共存条件 =================
   从无天敌平衡 (x_b, ε) 出发，x_b = max(1 - c, 0)，ε = 1e-8；测 τ ∈ [0, 2] 的 log y 斜率，
   对照理论 α x_b - δ（线性化特征值）。ε 小到让 y 对 x 的反馈可以忽略。
   注意容差：y ~ 1e-8 时，refOpts 的 AccuracyGoal 14（绝对误差 ~1e-14）只给出 y 的相对精度 ~1e-6；
   第一次运行（AccuracyGoal 14）最大偏差 1.79e-6，超过预设的 1e-6。这里按 y 的量级把 AccuracyGoal 提到 24。 *)
invRow[c_] := Module[{xb = Max[1 - c, 0.], sol, rate},
  sol = solve2D[rhsM2Nondim[#, c, alB, deB] &, {xb, 1.*^-8}, 2., PrecisionGoal -> 12, AccuracyGoal -> 24,
    MaxSteps -> Infinity, InterpolationOrder -> All];
  rate = Log[sol[[2]][2.]/sol[[2]][0.]]/2.;
  {c, xb, alB xb - deB, rate}];
invTab = invRow /@ Range[0., 1.4, 0.05];
invErr = Max[Abs[invTab[[All, 4]] - invTab[[All, 3]]]];
recordM2["invasion rate measured vs alpha x_b - delta (29 values of c)", invErr < 1.*^-6,
  "max abs diff " <> sci[invErr] <> " at c = " <> ToString[invTab[[First[Ordering[Abs[invTab[[All, 4]] - invTab[[All, 3]]], -1]], 1]]]];
cThresh = 1 - deB/alB;
Print["Predator persistence threshold c = 1 - delta/alpha = ", cThresh, " (u = ", cThresh rB, " /yr)"];
(* 阈值两侧长期状态 *)
longRunM2[c_] := Module[{sol = solve2D[rhsM2Nondim[#, c, alB, deB] &, {x0B, y0B}, 4000., refOpts[]]}, Through[sol[4000.]]];
Do[With[{st = longRunM2[c], th = If[alB (1 - c) > deB, {deB/alB, 1 - c - deB/alB}, {1 - c, 0.}]},
    recordM2["long-run state at c = " <> ToString[c], Max[Abs[st - th]] < 1.*^-6,
      "state " <> ToString[st, InputForm] <> " vs theory " <> ToString[th, InputForm]]], {c, {0.85, 0.9}}];
exportCSV["T06_M2_invasion", {"c", "x_b", "theory_rate", "measured_rate"}, invTab];

(* ================= 6. 图 ================= *)
colN = RGBColor[0.55, 0.35, 0.15]; colP = RGBColor[0.15, 0.35, 0.6];
trajStyle = Directive[RGBColor[0.85, 0.37, 0.01], AbsoluteThickness[1.4]];
otherICs = {{0.95, 0.02}, {0.15, 1.1}, {0.04, 0.3}, {0.6, 0.9}};
trajsM2 = Join[{{solB, 150., Directive[Black, AbsoluteThickness[2]]}},
  {solve2D[rhsB, #, 150., refOpts[]], 150., trajStyle} & /@ otherICs];
figPhaseM2 = phasePortrait2D[rhsB, {{0, 1.}, {0, 1.2}}, (1 - cB - #) &, deB/alB, trajsM2,
  {{eqB[[1]], "saddle"}, {eqB[[2]], "saddle"}, {eqB[[3]], "stable"}},
  Row[{"T06: M2 phase plane (c = ", cB, ", \[Alpha] = ", NumberForm[alB, {2, 1}], ", \[Delta] = ", deB, ")"}],
  {Text[Style["baseline start (N0 = 7000, P0 = 2) \[RightArrow]", 10], {x0B, y0B}, {1.05, 0.4}]}];

(* 物理单位时间序列：基线 P0 = 2 与 P0 = 0（即 M1）；30 年评价窗口加阴影 *)
tMaxYr = 120.;
win = {LightGray, Opacity[0.35], Rectangle[{0, -1*^6}, {pv["T"], 1*^6}]};
figTsM2 = Column[{
   Plot[{p["K"] solB[[1]][rB t], p["K"] solNoPred[[1]][rB t]}, {t, 0, tMaxYr},
     PlotStyle -> {Directive[colN, AbsoluteThickness[1.8]], Directive[colN, Dashed, AbsoluteThickness[1.4]]},
     PlotLegends -> Placed[LineLegend[{"N(t), with predator P0 = 2 (M2)", "N(t), no predator P0 = 0 (= M1)"}, LabelStyle -> 10], {0.62, 0.75}],
     Prolog -> win, PlotRange -> {0, 7600}, FrameLabel -> {None, "wild boar N (head)"}, ImagePadding -> {{60, 12}, {25, 30}},
     PlotLabel -> "T06: M2 baseline in physical units (grey: 30-yr evaluation window)",
     Evaluate[Sequence @@ $plotStyle], ImageSize -> 600],
   Plot[p["r"]/p["a"] solB[[2]][rB t], {t, 0, tMaxYr},
     PlotStyle -> Directive[colP, AbsoluteThickness[1.8]], Prolog -> win, PlotRange -> {0, All}, ImagePadding -> {{60, 12}, {45, 5}},
     FrameLabel -> {"time t (yr)", "predator P (leopards)"},
     Evaluate[Sequence @@ $plotStyle], ImageSize -> 600]}, Spacings -> 0.5];

figInvM2 = Show[
  Plot[alB Max[1 - c, 0] - deB, {c, 0, 1.4}, PlotStyle -> Directive[Black, AbsoluteThickness[1.4]]],
  ListPlot[invTab[[All, {1, 4}]], PlotStyle -> Directive[RGBColor[0.85, 0.37, 0.01], PointSize[0.014]]],
  Epilog -> {Dashed, GrayLevel[0.5], Line[{{0, 0}, {1.4, 0}}], Line[{{cThresh, -0.6}, {cThresh, 2.6}}],
    Text[Style[Row[{"c = 1 \[Minus] \[Delta]/\[Alpha] = ", NumberForm[cThresh, 3]}], 10], {cThresh, 1.2}, {-1.1, 0}],   (* T12 定稿：原位置 y = 2.3 与图例重叠 *)
    Inset[SwatchLegend[{Black, RGBColor[0.85, 0.37, 0.01]}, {"theory \[Alpha] x_b \[Minus] \[Delta]", "measured (log-slope of y)"},
     LabelStyle -> 10], Scaled[{0.97, 0.97}], {Right, Top}]},
  PlotRange -> {{0, 1.4}, {-0.6, 2.6}}, FrameLabel -> {"control intensity c = u/r", "predator invasion rate (per \[Tau])"},
  PlotLabel -> "T06: predator invasion rate at the predator-free state",
  Evaluate[Sequence @@ $plotStyle]];

exportFig["T06_M2_phase_portrait", figPhaseM2];
exportFig["T06_M2_timeseries_physical", figTsM2];
exportFig["T06_M2_invasion_rate", figInvM2];
exportCSV["T06_M2_checks", {"check", "result", "detail"}, checksM2];
Print["T06: ", Count[checksM2[[All, 2]], "PASS"], "/", Length[checksM2], " checks pass."];
