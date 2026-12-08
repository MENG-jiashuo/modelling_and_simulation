(* ::Package:: *)
(* src/experiments/T10_E4_strategies.wl — E4：恒定控制策略比较，控制效果与投入（累计移除）的权衡（T10）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T10_E4_strategies.wl
   预测写在 docs/progress.md（2026-12-07 · T10）。
   规则（experiments.md E4）：用 M3 比较不同 u；先报告效果—累计移除的权衡；
   "相同投入下谁更好"只在匹配累计移除 H 的条件下比较（对 u 求根），不用"控制率相同"代替。
   停控反弹：第 30 年起 u = 0，记录 N 重新超过 N_target 的年数（experiments.md §2）。
   只整理数值结果，不写管理结论（CLAUDE.md §9）。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[];
{rB, kB, aB, hB, eB, mB, n0B, p0B, u0B, tEnd, nTarget} = p /@ {"r", "K", "a", "h", "e", "m", "N0", "P0", "u0", "T", "Ntarget"};
tailStart = 20.; tReb = 60.;
checksT10 = {}; predT10 = {};
recordT10[name_, ok_, detail_] := (AppendTo[checksT10, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);
recordPred[name_, pred_, res_, ok_] := (AppendTo[predT10, {name, pred, res, If[TrueQ[ok], "matches", "does not match"]}];
  Print[If[TrueQ[ok], "PRED ok   ", "PRED miss "], name, "  predicted: ", pred, "  result: ", res]);

modelP0["M1"] = 0.; modelP0["M3"] = p0B;
label["M1"] = "no predator (= M1)"; label["M3"] = "M3, P0 = 2";

(* 一个策略：30 年控制 + 停控后的反弹 *)
runStrategy[model_, u_, opts___] := Module[{sol, met, n30, p30, solR, cr, reb},
  sol = simulateMgmt[model, u &, p, {n0B, modelP0[model]}, tEnd, opts];
  met = mgmtMetrics[sol, p, tEnd, tailStart];
  {n30, p30} = {sol[[1]][tEnd], sol[[2]][tEnd]};
  solR = simulateMgmt[model, 0 &, p, {n30, p30}, tReb, opts];
  cr = levelCrossings[solR[[1]], nTarget, {0., tReb}];
  reb = Which[n30 >= nTarget, 0., True, SelectFirst[cr, solR[[1]]'[#] > 0 &, Missing["NotReached"]]];
  <|"model" -> model, "u" -> u, "sol" -> sol, "solR" -> solR, "met" -> Append[met, "rebound" -> reb],
    "NminAfterStop" -> Min[solR[[1]] /@ Subdivide[0., tReb, 6000]]|>];
runRef[model_, u_] := runStrategy[model, u, Evaluate[refOpts[]]];

(* 解析：无天敌 logistic *)
kEff[u_] := kB (1 - u/rB);
aCoef[u_] := kEff[u]/n0B - 1;
m1Texc[u_] := If[kEff[u] >= nTarget, tEnd, -Log[(kEff[u]/nTarget - 1)/aCoef[u]]/(rB - u)];
m1H[u_] := u (kEff[u]/(rB - u)) Log[(Exp[(rB - u) tEnd] + aCoef[u])/(1 + aCoef[u])];
m1N30[u_] := kEff[u]/(1 + aCoef[u] Exp[-(rB - u) tEnd]);
m1Reb[u_] := If[m1N30[u] >= nTarget, 0., Log[(kB/m1N30[u] - 1)/(kB/nTarget - 1)]/rB];
(* M3 长期状态（T08） *)
nStar3 = mB/(aB (eB - mB hB));
uH = rB (1 - (1 + 2 aB hB nStar3)/(aB hB kB)); uT3 = rB (1 - nStar3/kB);
longRun3[u_] := Which[u >= rB, "boar extinct", u >= uT3, "predator lost", u < uH, "limit cycle", True, "stable coexistence"];
nStarLong[model_, u_] := Which[u >= rB, 0., model === "M1" || u >= uT3, kEff[u], True, nStar3];

(* ================= A. 命名策略 ================= *)
(* 控制率用 N[整数/100] 生成，保证与 0.15、0.4 这样的字面值是同一个机器数（Association 的键要精确相等） *)
uKey[u_] := N[Round[100 u]/100];
uNamed = N[Range[0, 45, 5]/100];
named = Association[Flatten[Table[{mod, u} -> runRef[mod, u], {mod, {"M1", "M3"}}, {u, uNamed}]]];
metN[mod_, u_, key_] := named[{mod, uKey[u]}]["met"][key];

errM1 = Max[Table[{Abs[metN["M1", u, "Texc"] - m1Texc[u]], If[u == 0, Abs[metN["M1", u, "H"]], Abs[metN["M1", u, "H"]/m1H[u] - 1]],
     Abs[metN["M1", u, "NT"]/m1N30[u] - 1], Abs[metN["M1", u, "rebound"] - m1Reb[u]]}, {u, uNamed}]];
recordT10["no-predator strategies equal the analytic T_exc, H, N(30) and rebound time", errM1 < 1.*^-6,
  "largest error " <> sci[errM1] <> " (years for times, relative for H and N(30)) over " <> ToString[Length[uNamed]] <> " strategies"];
posMin = Min[Flatten[Table[{metN["M3", u, "Nmin"], metN["M3", u, "Pmin"], named[{"M3", uKey[u]}]["NminAfterStop"]}, {u, uNamed}]]];
recordT10["positivity in all M3 runs, including the 60 years after stopping control", posMin > 0, "smallest N or P: " <> nf[posMin, 4]];
t09 = Import[FileNameJoin[{$resDir, "T09_u_scan_metrics.csv"}], "CSV"];
t09M3 = Select[Rest[t09], #[[2]] === "M3" &];
diffT09 = Max[Table[Abs[metN["M3", row[[1]], "Texc"] - row[[5]]] +
    If[row[[7]] == 0, Abs[metN["M3", row[[1]], "H"]], Abs[metN["M3", row[[1]], "H"]/row[[7]] - 1]], {row, t09M3}]];
recordT10["M3 strategies reproduce the T09 values at the shared control rates", diffT09 < 1.*^-8, "max difference " <> sci[diffT09]];

(* 收紧数值设置后排序不变 *)
tightOpts = Sequence[WorkingPrecision -> 24, PrecisionGoal -> 16, AccuracyGoal -> 16, MaxSteps -> Infinity, InterpolationOrder -> All];
tight = Table[Module[{pp = SetPrecision[p, 24], sol, met},
    sol = simulateMgmt["M3", SetPrecision[u, 24] &, pp, SetPrecision[{n0B, p0B}, 24], SetPrecision[tEnd, 24], tightOpts];
    met = mgmtMetrics[sol, p, tEnd, tailStart]; N[met /@ {"Texc", "H", "NT", "tailMean"}]], {u, uNamed}];
refVals = Table[metN["M3", u, #] & /@ {"Texc", "H", "NT", "tailMean"}, {u, uNamed}];
tightRel = Max[MapThread[If[#2 == 0, Abs[#1], Abs[#1/#2 - 1]] &, {tight, refVals}, 2]];
sameRank = Ordering[tight[[All, 1]]] === Ordering[refVals[[All, 1]]] && Ordering[tight[[All, 2]]] === Ordering[refVals[[All, 2]]];
recordT10["M3 strategy ranking by T_exc and by H unchanged with WorkingPrecision 24", sameRank && tightRel < 1.*^-6,
  "same ordering: " <> ToString[sameRank] <> "; max relative change of T_exc, H, N(30), tail mean: " <> sci[tightRel]];

(* 预测对照 *)
recordPred["M3 T_exc at u = 0.40 and 0.45 close to, and not longer than, the no-predator values (5.11, 3.65 yr)",
  "T_exc(M3) <= T_exc(no predator)",
  "M3: " <> nf[metN["M3", 0.4, "Texc"], 3] <> ", " <> nf[metN["M3", 0.45, "Texc"], 3] <> " yr; no predator: " <>
   nf[metN["M1", 0.4, "Texc"], 3] <> ", " <> nf[metN["M1", 0.45, "Texc"], 3] <> " yr",
  metN["M3", 0.4, "Texc"] <= metN["M1", 0.4, "Texc"] && metN["M3", 0.45, "Texc"] <= metN["M1", 0.45, "Texc"]];
recordPred["H(M3) < H(no predator) for 0 < u <= 0.3", "yes",
  StringRiffle[Table[nf[u, 2] <> ": " <> ToString[Round[metN["M3", u, "H"]]] <> " vs " <> ToString[Round[metN["M1", u, "H"]]], {u, 0.05, 0.3, 0.05}], "; "],
  AllTrue[Range[0.05, 0.3, 0.05], metN["M3", #, "H"] < metN["M1", #, "H"] &]];
rebPairs = Table[{u, metN["M3", u, "rebound"], metN["M1", u, "rebound"]}, {u, uNamed}];
(* 观察窗口（停控后 60 年）内未反弹的情形：另做 400 年诊断积分，并看第 30 年状态离 u = 0 的（不稳定）共存点多近 *)
xyStar0 = {nStar3, nStar3 (rB (1 - nStar3/kB))/holling2[nStar3, p]};   (* u = 0 的共存点（有量纲） *)
reRate0 = Module[{g0 = nondimGroups[Join[p, <|"u0" -> 0.|>]], x = nStar3/kB, j},
   j = jacobian2D[rhsM3Nondim[{xx, yy}, 0., g0["q"], g0["alpha"], g0["delta"]], {xx, yy}] /. {xx -> x, yy -> toNondim[xyStar0, p][[2]]};
   rB Max[Re[Eigenvalues[j]]]];
slowReb = Table[Module[{run = named[{"M3", u}], n30, p30, sol, cr},
     {n30, p30} = {run["sol"][[1]][tEnd], run["sol"][[2]][tEnd]};
     sol = simulateMgmt["M3", 0 &, p, {n30, p30}, 400., Evaluate[refOpts[]]];
     cr = levelCrossings[sol[[1]], nTarget, {0., 400.}];
     {u, n30, p30, Norm[toNondim[{n30, p30}, p] - toNondim[xyStar0, p]], SelectFirst[cr, sol[[1]]'[#] > 0 &, Missing["NotReached"]]}],
   {u, Select[uNamed, ! NumericQ[metN["M3", #, "rebound"]] &]}];
Print["u = 0 coexistence point (unstable): ", xyStar0, ", growth rate Re(lambda) = ", reRate0, " /yr"];
Print["no rebound within 60 yr {u, N(30), P(30), nondim distance to the u = 0 equilibrium, rebound time in a 400-yr run}: ", slowReb];
recordPred["rebound after stopping: M3 no faster than no predator, and within one cycle period (35 yr)",
  "rebound(M3) >= rebound(no predator), rebound(M3) < 35 yr",
  "M3 / no predator (yr): " <> StringRiffle[(nf[#[[1]], 2] <> ": " <> nf[#[[2]], 3] <> " / " <> nf[#[[3]], 3]) & /@ rebPairs, "; "],
  AllTrue[rebPairs, NumericQ[#[[2]]] && #[[2]] >= #[[3]] && #[[2]] < 35 &]];

(* ================= B. 细网格：权衡曲线 ================= *)
uFine = N[Range[0, 48]/100];
fine = Association[Flatten[Table[{mod, u} -> runRef[mod, u], {mod, {"M1", "M3"}}, {u, uFine}]]];
curve[mod_, key_] := Table[{u, fine[{mod, u}]["met"][key]}, {u, uFine}];
hMax[mod_] := MaximalBy[curve[mod, "H"], Last][[1]];
recordPred["H(u) of M3 rises then falls (interior maximum), like the no-predator case", "interior maximum",
  "max H: M3 " <> ToString[Round[hMax["M3"][[2]]]] <> " head at u = " <> nf[hMax["M3"][[1]], 2] <> "; no predator " <>
   ToString[Round[hMax["M1"][[2]]]] <> " head at u = " <> nf[hMax["M1"][[1]], 2],
  0 < hMax["M3"][[1]] < Last[uFine]];

(* ================= C. 匹配累计移除 H 的比较 ================= *)
(* H(u) 不单调：对每个 H*，在细网格上找所有穿越点，再对 u 求根 *)
hOf[mod_, u_?NumericQ] := runRef[mod, u]["met"]["H"];
budgetSolutions[mod_, hStar_] := Module[{c = curve[mod, "H"], idx},
  idx = Flatten[Position[Sign[Most[c[[All, 2]]] - hStar] Sign[Rest[c[[All, 2]]] - hStar], -1]];
  (uu /. FindRoot[hOf[mod, uu] == hStar, {uu, c[[#, 1]], c[[# + 1, 1]]}, Method -> "Brent", AccuracyGoal -> 6]) & /@ idx];
hStars = {10000., 20000., 30000.};
budgetRows = Flatten[Table[Module[{us = budgetSolutions[mod, hs]},
     Table[Module[{run = runRef[mod, u], m}, m = run["met"];
       {hs, label[mod], u, m["H"], m["Texc"], m["NT"], m["tailMean"], m["PT"], m["rebound"]}], {u, us}]],
    {hs, hStars}, {mod, {"M1", "M3"}}], 2];
budgetErr = Max[Abs[#[[4]]/#[[1]] - 1] & /@ budgetRows];
recordT10["matched-budget solutions reproduce the target cumulative removal H*", budgetErr < 1.*^-6,
  ToString[Length[budgetRows]] <> " solutions; max relative error " <> sci[budgetErr]];
Print["matched budget rows {H*, arm, u, H, T_exc, N(30), tail mean, P(30), rebound}:"]; Print /@ budgetRows;

Print["T10: ", Count[checksT10, {_, "PASS", _}], "/", Length[checksT10], " checks pass; predictions: ",
  Count[predT10, {_, _, _, "matches"}], "/", Length[predT10], " match."];

(* ================= 图 ================= *)
colM1 = GrayLevel[0.35]; colM3 = RGBColor[0.85, 0.35, 0.1];
colOf["M1"] = colM1; colOf["M3"] = colM3;
baseOpts = Sequence[Frame -> True, Axes -> False, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.9]]];
sub[a_, b_] := Subscript[a, b];
uStr[u_] := ToString[NumberForm[u, {3, 2}]];

(* (1) 权衡：效果 vs 累计移除，细网格曲线 + 命名策略的点 *)
tradePanel[key_, ylab_, yr_, title_, m1Off_, m3Off_] := Show[
  ListLinePlot[Table[Table[{fine[{mod, u}]["met"]["H"], fine[{mod, u}]["met"][key]}, {u, uFine}], {mod, {"M1", "M3"}}],
    PlotStyle -> {Directive[colM1, Thickness[0.004]], Directive[colM3, Thickness[0.004]]}, PlotRange -> All],
  ListPlot[Table[Table[{metN[mod, u, "H"], metN[mod, u, key]}, {u, uNamed}], {mod, {"M1", "M3"}}],
    PlotStyle -> {Directive[colM1, PointSize[0.014]], Directive[colM3, PointSize[0.014]]}, PlotRange -> All],
  PlotRange -> {{0, 42000}, yr}, PlotRangePadding -> {Scaled[0.02], Scaled[0.03]}, Evaluate[baseOpts],
  FrameLabel -> {"cumulative removal in 30 yr, H (head)", ylab}, PlotLabel -> Style[title, 12], ImageSize -> 430, AspectRatio -> 0.85,
  Epilog -> Join[
    Table[Text[Style[uStr[u], 8, colM3], Offset[m3Off[u][[1]], {metN["M3", u, "H"], metN["M3", u, key]}], m3Off[u][[2]]], {u, {0., 0.15, 0.3, 0.35, 0.4, 0.45}}],
    Table[Text[Style[uStr[u], 8, colM1], Offset[m1Off[u][[1]], {metN["M1", u, "H"], metN["M1", u, key]}], m1Off[u][[2]]], {u, {0.15, 0.3, 0.35, 0.4, 0.45}}],
    {{Black, Thickness[0.003], Circle[{metN["M3", u0B, "H"], metN["M3", u0B, key]}, Offset[{7, 7}]],
      Circle[{metN["M1", u0B, "H"], metN["M1", u0B, key]}, Offset[{7, 7}]]}}]];
(* 标签位置（像素偏移, 对齐）：逐点指定，避免压在曲线上 *)
below = {{0, -10}, {0, 1}}; above = {{0, 10}, {0, -1}}; upRight = {{9, 8}, {-1, -1}}; upLeft = {{-7, 7}, {1, -1}};
right = {{9, 0}, {-1, 0}}; left = {{-9, 0}, {1, 0}};
offA1[u_] := below;
offA3[u_] := Which[u == 0, above, u == 0.15, upRight, u >= 0.4, upLeft, True, right];
offB1[u_] := If[u == 0.15, upRight, right];
offB3[u_] := Which[u == 0, above, u == 0.15, upRight, True, left];
figTrade = Legended[Labeled[GraphicsRow[{
      tradePanel["Texc", Row[{"time above target ", sub["T", "exc"], " (yr)"}], {0, 31},
        Row[{"(a) time above ", sub["N", "target"], " = 3500"}], offA1, offA3],
      tradePanel["tailMean", "mean N over years 20\[Dash]30 (head)", {0, 10500}, "(b) boar level late in the window",
        offB1, offB3]}, Spacings -> 15, ImageSize -> 900],
    Style["Effect against effort for constant control (curves: u = 0\[Dash]0.48 /yr; dots: u = 0, 0.05, \[Ellipsis], 0.45; labels: u)", 13, FontFamily -> "Helvetica"], Top],
  Placed[Row[{LineLegend[{Directive[colM1, Thickness[0.004]], Directive[colM3, Thickness[0.004]]}, {label["M1"], label["M3"]}, LegendLayout -> "Row"],
     Spacer[20], PointLegend[{Black}, {Row[{"circled: current ", sub["u", "0"], " = 0.15 /yr"}]}, LegendMarkers -> {Graphics[{Black, Thickness[0.08], Circle[]}]}]}], Below]];

(* (2) 指标随 u 变化 *)
uMarks[yr_] := {{colM3, Dotted, Line[{{uH, yr[[1]]}, {uH, yr[[2]]}}], Line[{{uT3, yr[[1]]}, {uT3, yr[[2]]}}]},
  {Black, Dashed, Line[{{u0B, yr[[1]]}, {u0B, yr[[2]]}}]}};
uPanel[key_, ylab_, yr_, extra_: {}, last_: False, top_: False] := Show[
  ListLinePlot[{curve["M1", key], curve["M3", key]}, PlotStyle -> {Directive[colM1, Thickness[0.004]], Directive[colM3, Thickness[0.004]]}, PlotRange -> All],
  PlotRange -> {{0, 0.48}, yr}, PlotRangePadding -> {None, Scaled[0.03]}, Evaluate[baseOpts], ImageSize -> 640, AspectRatio -> 0.26,
  FrameLabel -> {If[last, "constant control rate u (1/yr)", None], ylab},
  FrameTicks -> {{Automatic, Automatic}, {If[last, Automatic, Table[{u, ""}, {u, 0, 0.45, 0.05}]], Automatic}},
  ImagePadding -> {{75, 15}, {If[last, 45, 6], If[top, 30, 6]}}, Prolog -> uMarks[yr], Epilog -> extra];
bandM3 = {Opacity[0.18], colM3, Polygon[Join[curve["M3", "tailMin"], Reverse[curve["M3", "tailMax"]]]]};
bandM1 = {Opacity[0.25], colM1, Polygon[Join[curve["M1", "tailMin"], Reverse[curve["M1", "tailMax"]]]]};
(* 停控反弹时间对 u 不连续（第一个振荡峰是否超过 3500 决定是否要多等一个周期），所以画成点，不连线；
   60 年观察窗口内未达到的画在窗口线上（空心） *)
rebPts[mod_] := Select[curve[mod, "rebound"], NumericQ[#[[2]]] &];
rebMiss = Select[curve["M3", "rebound"], ! NumericQ[#[[2]]] &][[All, 1]];
rebPanel = Show[
  ListPlot[{rebPts["M1"], rebPts["M3"]}, PlotStyle -> {Directive[colM1, PointSize[0.009]], Directive[colM3, PointSize[0.009]]}, PlotRange -> All],
  PlotRange -> {{0, 0.48}, {0, 64}}, PlotRangePadding -> {None, Scaled[0.03]}, Evaluate[baseOpts], ImageSize -> 640, AspectRatio -> 0.3,
  FrameLabel -> {"constant control rate u (1/yr)", "years to exceed 3500\nafter control stops"},
  ImagePadding -> {{75, 15}, {45, 6}}, Prolog -> uMarks[{0, 64}],
  Epilog -> {{GrayLevel[0.4], Dashed, Line[{{0, tReb}, {0.48, tReb}}]},
    Text[Style["end of 60-yr observation window", 9, GrayLevel[0.3]], {0.47, tReb}, {1, -1.3}],
    {EdgeForm[colM3], White, Disk[{#, tReb}, Offset[{4, 4}]]} & /@ rebMiss,
    If[rebMiss === {}, {}, Text[Style["not reached", 9, colM3], {Max[rebMiss] + 0.008, tReb}, {-1, 1.3}]]}];
figU = Legended[Column[{
    Show[uPanel["Texc", Row[{sub["T", "exc"], " (yr)"}], {0, 31}, {
        Text[Style[Row[{sub["u", "H"], " Hopf"}], 9, colM3], {uH + 0.004, 4}, {-1, 0}],
        Text[Style["predator\nlost (long run)", 9, colM3], {uT3 + 0.004, 22}, {-1, 0}],
        Text[Style[Row[{"current ", sub["u", "0"]}], 9], {u0B + 0.004, 4}, {-1, 0}]}, False, True],
      PlotLabel -> Style["Indicators against the constant control rate u", 13]],
    uPanel["H", "H in 30 yr (head)", {0, 42000}],
    uPanel["tailMean", "N, years 20\[Dash]30 (head)", {0, 10500}, {bandM1, bandM3,
      Text[Style["line: mean; band: min\[Dash]max", 9, GrayLevel[0.3]], {0.47, 9800}, {1, 0}]}],
    uPanel["PT", "P(30) (leopards)", {0, 62}],
    rebPanel}, Spacings -> 0],
  Placed[LineLegend[{Directive[colM1, Thickness[0.004]], Directive[colM3, Thickness[0.004]]}, {label["M1"], label["M3"]}, LegendLayout -> "Row"], Below]];

(* (3) 代表性策略的时间曲线：0–30 年控制，30–60 年停控 *)
showU = {0., 0.15, 0.3, 0.45};
sCols = {RGBColor[0.55, 0.55, 0.55], Black, RGBColor[0.2, 0.55, 0.3], RGBColor[0.55, 0.25, 0.65]};
tsCurve[mod_, u_, idx_] := Module[{run = named[{mod, u}]},
  If[# <= tEnd, run["sol"][[idx]][#], run["solR"][[idx]][# - tEnd]] &];
tsPanel[idx_, ylab_, yr_, last_, top_, title_: None] := Plot[Evaluate[Table[tsCurve["M3", u, idx][t], {u, showU}]], {t, 0, tEnd + 30},
  PlotRange -> {{0, tEnd + 30}, yr}, PlotStyle -> (Directive[#, Thickness[0.004]] & /@ sCols), Evaluate[baseOpts],
  ImageSize -> 640, AspectRatio -> 0.33, PlotRangePadding -> {None, Scaled[0.03]}, PlotPoints -> 200,
  FrameLabel -> {If[last, "time t (yr)", None], ylab},
  FrameTicks -> {{Automatic, Automatic}, {If[last, Automatic, Table[{t, ""}, {t, 0, 60, 10}]], Automatic}},
  ImagePadding -> {{75, 15}, {If[last, 45, 6], If[top, 30, 6]}},
  Prolog -> {Opacity[0.08], Black, Rectangle[{tEnd, yr[[1]]}, {tEnd + 30, yr[[2]]}]},
  Epilog -> {If[idx == 1, {{GrayLevel[0.3], Dashed, Line[{{0, nTarget}, {tEnd + 30, nTarget}}]},
       Text[Style[Row[{sub["N", "target"], " = 3500"}], 9, GrayLevel[0.3]], {14.5, nTarget}, {-1, -1.2}]}, {}],
     If[idx == 2, Text[Style["control stopped (u = 0) \[RightArrow]", 10, GrayLevel[0.3]], {tEnd + 1, 85}, {-1, 0}], {}]},
  PlotLabel -> If[title === None, None, Style[title, 13]]];
figTs = Legended[Column[{
    tsPanel[1, "wild boar N (head)", {0, 10000}, False, True,
      "M3 (P0 = 2) under four constant control rates for 30 years, then control stopped"],
    tsPanel[2, "predator P (leopards)", {0, 90}, True, False]}, Spacings -> 0],
  Placed[LineLegend[Directive[#, Thickness[0.004]] & /@ sCols, ("u = " <> uStr[#] <> " /yr") & /@ showU, LegendLayout -> "Row"], Below]];

exportFig["T10_E4_tradeoff", figTrade];
exportFig["T10_E4_indicators_vs_u", figU];
exportFig["T10_E4_timeseries_stop", figTs];

(* ================= 数值结果 ================= *)
metKeys = {"Npeak", "tPeak", "Texc", "tFirstBelow", "H", "NT", "PT", "tailMin", "tailMax", "tailMean", "Nmin", "Pmin", "Pmax", "rebound"};
fmt[v_] := If[NumericQ[v], v, "not reached"];
exportCSV["T10_checks", {"check", "result", "detail"}, checksT10];
exportCSV["T10_predictions", {"quantity", "prediction (written before coding)", "result", "verdict"}, predT10];
stratRow[mod_, u_, run_] := Join[{label[mod], u}, fmt /@ (run["met"] /@ metKeys),
  {If[mod === "M1", If[u >= rB, "boar extinct", "no predator"], longRun3[u]], nStarLong[mod, u], u nStarLong[mod, u]}];
stratHeader = Join[{"arm", "u_per_yr"}, metKeys, {"long_run_state", "long_run_Nstar", "long_run_removal_per_yr"}];
exportCSV["T10_strategies", stratHeader, Flatten[Table[stratRow[mod, u, named[{mod, u}]], {mod, {"M1", "M3"}}, {u, uNamed}], 1]];
exportCSV["T10_u_grid", stratHeader, Flatten[Table[stratRow[mod, u, fine[{mod, u}]], {mod, {"M1", "M3"}}, {u, uFine}], 1]];
(* T14 溯源：停控后 60 年内未反弹的 M3 情形，400 年诊断积分的结果（报告 7.3 节的 68.6 年），原来只打印未存档 *)
exportCSV["T10_rebound_extended", {"u_per_yr", "N30", "P30", "nondim_distance_to_u0_equilibrium", "rebound_yr_in_400yr_run"}, slowReb];
exportCSV["T10_matched_budget", {"H_target", "arm", "u_per_yr", "H", "Texc", "N30", "tail_mean_20_30", "P30", "rebound_yr"},
  Map[fmt, budgetRows, {2}]];
