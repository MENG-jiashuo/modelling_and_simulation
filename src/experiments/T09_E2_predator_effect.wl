(* ::Package:: *)
(* src/experiments/T09_E2_predator_effect.wl — E2：同一控制条件下，加入天敌前后的比较（T09）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T09_E2_predator_effect.wl
   预测写在 docs/progress.md（2026-12-07 · T09）。
   规则（experiments.md E2）：两组只差 P0（0 或 > 0），控制率 u 完全相同，不把控制的效果算到天敌头上。
   指标（experiments.md §2）：N_peak、超阈时长 T_exc、累计移除 H、N(T)、尾段 [20, 30] 年的最小/最大/均值、天敌维持。
   全部用 NDSolve（refOpts）；年步长 Euler 在 M3 上会产生假振荡（T05）。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[];
{rB, kB, aB, hB, eB, mB, n0B, p0B, u0B, tEnd, nTarget} = p /@ {"r", "K", "a", "h", "e", "m", "N0", "P0", "u0", "T", "Ntarget"};
tailStart = 20.;
checksT09 = {};
(* 代码核验（checksT09）与理论预测对照（predT09）分开记录：预测是写在编码之前的估计，可能不成立，如实保留。 *)
predT09 = {};
recordPred[name_, pred_, res_, ok_] := (AppendTo[predT09, {name, pred, res, If[TrueQ[ok], "matches", "does not match"]}];
  Print[If[TrueQ[ok], "PRED ok   ", "PRED miss "], name, "  predicted: ", pred, "  result: ", res]);
recordT09[name_, ok_, detail_] := (AppendTo[checksT09, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);

runArm[model_, u_, p0_, opts___] := simulateMgmt[model, u &, p, {n0B, p0}, tEnd, opts, Evaluate[refOpts[]]];
metricsOf[sol_] := mgmtMetrics[sol, p, tEnd, tailStart];

(* 解析量：无天敌 logistic、入侵率、共存平衡 *)
kEff[u_] := kB (1 - u/rB);
m1Exact[t_, u_] := kEff[u]/(1 + (kEff[u]/n0B - 1) Exp[-(rB - u) t]);
m1H[u_] := u (kEff[u]/(rB - u)) Log[(Exp[(rB - u) tEnd] + kEff[u]/n0B - 1)/(kEff[u]/n0B)];
invasion["M2", u_] := eB aB kEff[u] - mB;
invasion["M3", u_] := eB aB kEff[u]/(1 + aB hB kEff[u]) - mB;
nStar["M2"] = mB/(eB aB);
nStar["M3"] = mB/(aB (eB - mB hB));
pStar[model_, u_] := With[{ns = nStar[model]},
  If[model === "M2", (rB (1 - ns/kB) - u)/aB, ns (rB (1 - ns/kB) - u)/holling2[ns, p]]];
uH = rB (1 - (1 + 2 aB hB nStar["M3"])/(aB hB kB));      (* M3 的 Hopf 控制率（T08） *)
uT["M2"] = rB (1 - nStar["M2"]/kB); uT["M3"] = rB (1 - nStar["M3"]/kB);
longRunClass[model_, u_] := Which[
  u >= rB, "boar extinct", u >= uT[model], "predator lost",
  model === "M3" && u < uH, "limit cycle", True, "stable coexistence"];

(* ================= A. 基线 u0 = 0.15 /yr ================= *)
armsA = {{"no predator (P0 = 0)", "M1", 0.}, {"M2 (linear), P0 = 2", "M2", p0B}, {"M3 (Holling II), P0 = 2", "M3", p0B}};
solsA = runArm[#[[2]], u0B, #[[3]]] & /@ armsA;
metA = metricsOf /@ solsA;
gridA = Subdivide[0., tEnd, 3000];

recordT09["no-predator arm stays at the calibrated equilibrium N = 7000",
  Max[Abs[solsA[[1, 1]] /@ gridA - n0B]] < 1.*^-6, "max |N(t) - 7000| = " <> sci[Max[Abs[solsA[[1, 1]] /@ gridA - n0B]]] <> " head"];
p0zero = Table[runArm[mod, u0B, 0.], {mod, {"M2", "M3"}}];
diffP0 = Max[Table[Max[Abs[s[[1]] /@ gridA - solsA[[1, 1]] /@ gridA]], {s, p0zero}]];
maxP0 = Max[Table[Max[Abs[s[[2]] /@ gridA]], {s, p0zero}]];
recordT09["P0 = 0 in the M2 and M3 equations gives the M1 result (same control)", diffP0 < 1.*^-9 && maxP0 == 0,
  "max |N_M2/M3 - N_M1| = " <> sci[diffP0] <> " head, max |P| = " <> sci[maxP0]];
hCheck = Max[Table[Module[{nf = solsA[[i, 1]], tt}, Abs[metA[[i]]["H"] - u0B NIntegrate[nf[tt], {tt, 0, tEnd}]]/metA[[i]]["H"]],
   {i, 3}]];
recordT09["cumulative removal H from the augmented ODE equals u * integral of N", hCheck < 1.*^-8,
  "max relative difference " <> sci[hCheck]];
recordT09["no-predator arm: H = u0 N0 T = 31 500 head", Abs[metA[[1]]["H"] - u0B n0B tEnd] < 1.*^-4,
  "H = " <> nf[metA[[1]]["H"], 8]];
posA = Min[Flatten[{metA[[2 ;; 3, "Nmin"]], metA[[2 ;; 3, "Pmin"]]}]];
recordT09["positivity of N and P in the predator arms", posA > 0, "smallest value " <> nf[posA, 4]];
(* 与 T06、T07 的结果对照（同一基线） *)
m2MinT = Module[{nf = solsA[[2, 1]], tt}, tt /. FindMinimum[nf[tt], {tt, 13., 5., 25.}][[2]]];
recordT09["reproduces T06 (M2): minimum 279 head at 13.2 yr, N(30) = 2650",
  Abs[solsA[[2, 1]][m2MinT] - 279] < 1 && Abs[m2MinT - 13.2] < 0.05 && Abs[metA[[2]]["NT"] - 2650] < 1,
  "minimum " <> nf[solsA[[2, 1]][m2MinT], 5] <> " at " <> nf[m2MinT, 4] <> " yr; N(30) = " <> nf[metA[[2]]["NT"], 5]];
recordT09["reproduces T07 (M3): N(30) = 1875, P(30) = 41.1",
  Abs[metA[[3]]["NT"] - 1875] < 1 && Abs[metA[[3]]["PT"] - 41.1] < 0.05,
  "N(30) = " <> nf[metA[[3]]["NT"], 5] <> ", P(30) = " <> nf[metA[[3]]["PT"], 4]];
recordPred["ordering of cumulative removal", "H(no predator) = 31 500 > H(M3) > H(M2)",
  "H = " <> StringRiffle[ToString /@ Round /@ metA[[All, "H"]], " / "] <> " head (no predator / M2 / M3)",
  metA[[1]]["H"] > metA[[3]]["H"] > metA[[2]]["H"]];
recordPred["time above target, M2", "about 4-6 yr", nf[metA[[2]]["Texc"], 3] <> " yr", 4 <= metA[[2]]["Texc"] <= 6];
recordPred["time above target, M3", "about 15-20 yr", nf[metA[[3]]["Texc"], 3] <> " yr", 15 <= metA[[3]]["Texc"] <= 20];
(* 收紧数值设置：WorkingPrecision 24，指标的相对变化 *)
tightRel = Max[Table[Module[{sTight, mTight},
     sTight = simulateMgmt[armsA[[i, 2]], SetPrecision[u0B, 24] &, SetPrecision[p, 24], SetPrecision[{n0B, armsA[[i, 3]]}, 24],
       SetPrecision[tEnd, 24], WorkingPrecision -> 24, PrecisionGoal -> 16, AccuracyGoal -> 16, MaxSteps -> Infinity,
       InterpolationOrder -> All];
     mTight = metricsOf[sTight];
     Max[Abs[(N[mTight /@ {"Npeak", "Texc", "H", "NT", "PT", "tailMean"}] - (metA[[i]] /@ {"Npeak", "Texc", "H", "NT", "PT", "tailMean"}))/
       (metA[[i]] /@ {"Npeak", "Texc", "H", "NT", "PT", "tailMean"})]]], {i, 2, 3}]];
recordT09["metrics unchanged by tighter numerics (WorkingPrecision 24)", tightRel < 1.*^-6,
  "max relative change of N_peak, T_exc, H, N(T), P(T), tail mean: " <> sci[tightRel]];
Print["baseline first time below N_target: ", metA[[All, "tFirstBelow"]], "; crossings: ", metA[[All, "crossings"]]];

(* ================= B. P0 的影响 ================= *)
p0List = {1., 2., 5., 10.};
tabB = Flatten[Table[Module[{sol = runArm[mod, u0B, p0v], m},
     m = metricsOf[sol];
     {<|"model" -> mod, "P0" -> p0v|>, m, sol}], {mod, {"M2", "M3"}}, {p0v, p0List}], 1];
(* 到达时间是计时诊断，不是 30 年窗口的指标：P0 小时可能在 30 年内到不了阈值，所以这里单独积分 60 年 *)
tLong = 60.;
firstBelowLong[mod_, p0v_] := Module[{sol = simulateMgmt[mod, u0B &, p, {n0B, p0v}, tLong, Evaluate[refOpts[]]], cr},
  cr = levelCrossings[sol[[1]], nTarget, {0., tLong}];
  SelectFirst[cr, sol[[1]]'[#] < 0 &, Missing["NotReached"]]];
tFirstLong = Association[Flatten[Table[{mod, p0v} -> firstBelowLong[mod, p0v], {mod, {"M2", "M3"}}, {p0v, p0List}]]];
shiftRows = Flatten[Table[Module[{s = invasion[mod, u0B], tRef = tFirstLong[{mod, 2.}], t = tFirstLong[{mod, p0v}]},
     {mod, p0v, t, t - tRef, -Log[p0v/2.]/s}], {mod, {"M2", "M3"}}, {p0v, {1., 5., 10.}}], 1];
shiftErr = Max[Abs[(#[[4]] - #[[5]])/#[[5]]] & /@ shiftRows];
Print["P0 shift rows {model, P0, t_first_below, shift vs P0 = 2, predicted -ln(P0/2)/s}:"]; Print /@ shiftRows;
recordPred["P0 shifts the first time below N_target by about -ln(P0/2)/s",
  "within 30% (s = " <> nf[invasion["M2", u0B], 3] <> " /yr for M2, " <> nf[invasion["M3", u0B], 3] <> " /yr for M3)",
  "largest relative deviation " <> nf[shiftErr, 3] <> "; measured shifts are all slightly larger than predicted", shiftErr < 0.3];
p0OutOfWindow = Select[tabB, #[[2]]["tFirstBelow"] === Missing["NotReached"] &][[All, 1]];
Print["runs that stay above N_target for the whole 30-yr window: ", p0OutOfWindow];

(* ================= C. 不同控制率：天敌的增量（两组 u 相同） ================= *)
uList = {0., 0.05, 0.10, 0.15, 0.20, 0.30};
tabC = Table[Module[{sols, mets},
    sols = runArm[#, u, If[# === "M1", 0., p0B]] & /@ {"M1", "M2", "M3"};
    mets = metricsOf /@ sols;
    <|"u" -> u, "sols" -> sols, "mets" -> mets|>], {u, uList}];
m1Err = Max[Table[Module[{sol = row["sols"][[1]], u = row["u"]},
     Max[Abs[(sol[[1]] /@ gridA - (m1Exact[#, u] & /@ gridA))/(m1Exact[#, u] & /@ gridA)]]], {row, tabC}]];
recordT09["no-predator arm equals the analytic logistic solution for every u", m1Err < 1.*^-6,
  "max relative error " <> sci[m1Err] <> " over " <> ToString[Length[uList]] <> " values of u"];
m1HErr = Max[Table[If[row["u"] == 0, Abs[row["mets"][[1]]["H"]], Abs[row["mets"][[1]]["H"] - m1H[row["u"]]]/m1H[row["u"]]], {row, tabC}]];
recordT09["no-predator H equals the analytic value u (K_eff/g) ln((e^(gT) + A)/(1 + A))", m1HErr < 1.*^-6,
  "max relative error " <> sci[m1HErr] <> "; H = " <> ToString[Round[#mets[[1]]["H"]] & /@ tabC]];
posC = Min[Flatten[Table[{row["mets"][[j]]["Nmin"], row["mets"][[j]]["Pmin"]}, {row, tabC}, {j, 2, 3}]]];
recordT09["positivity in all predator runs", posC > 0, "smallest N or P: " <> nf[posC, 4]];
(* 长期理论增量 ΔN* = K(1 - u/r) - N*（共存区内），用于和 30 年窗口的结果并列 *)
dNstar[model_, u_] := If[u >= uT[model], 0., kEff[u] - nStar[model]];
Print["long-run increment Delta N* (M2, M3) by u: ", Table[{u, Round[dNstar["M2", u]], Round[dNstar["M3", u]]}, {u, uList}]];
Print["M3 long-run class by u: ", Table[{u, longRunClass["M3", u]}, {u, uList}]];

Print["T09: ", Count[checksT09, {_, "PASS", _}], "/", Length[checksT09], " checks pass; predictions: ",
  Count[predT09, {_, _, _, "matches"}], "/", Length[predT09], " match."];

(* ================= 图 ================= *)
colM1 = GrayLevel[0.35]; colM2 = RGBColor[0.15, 0.45, 0.75]; colM3 = RGBColor[0.85, 0.35, 0.1];
cols = {colM1, colM2, colM3};
baseOpts = Sequence[Frame -> True, Axes -> False, ImageSize -> 640, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.9]], PlotRangePadding -> {None, Scaled[0.03]}];
targetLine[yMax_] := {{GrayLevel[0.3], Dashed, Line[{{0, nTarget}, {tEnd, nTarget}}]},
  Text[Style[Row[{Subscript["N", "target"], " = 3500"}], 10, GrayLevel[0.3]], {tEnd - 0.3, nTarget}, {1, -1.2}]};
firstMarks = Table[If[NumericQ[metA[[i]]["tFirstBelow"]],
    {cols[[i]], PointSize[0.018], Point[{metA[[i]]["tFirstBelow"], nTarget}]}, {}], {i, 3}];
panelTsN = Plot[Evaluate[Table[solsA[[i, 1]][t], {i, 3}]], {t, 0, tEnd}, PlotRange -> {0, 8000},
  PlotStyle -> (Directive[#, Thickness[0.005]] & /@ cols), Evaluate[baseOpts],
  FrameLabel -> {None, "wild boar N (head)"}, Epilog -> {targetLine[8000], firstMarks},
  FrameTicks -> {{Automatic, Automatic}, {Table[{t, ""}, {t, 0, 30, 5}], Automatic}},
  ImagePadding -> {{70, 15}, {8, 30}}, AspectRatio -> 0.45,
  PlotLabel -> Style["T09 \[CenterDot] E2: same control u = 0.15 /yr, with and without predators (N0 = 7000)", 13]];
panelTsP = Plot[Evaluate[Table[solsA[[i, 2]][t], {i, 3}]], {t, 0, tEnd}, PlotRange -> {0, 55},
  PlotStyle -> (Directive[#, Thickness[0.005]] & /@ cols), Evaluate[baseOpts],
  FrameLabel -> {"time t (yr)", "predator P (leopards)"}, ImagePadding -> {{70, 15}, {45, 8}}, AspectRatio -> 0.3];
figTs = Legended[Column[{panelTsN, panelTsP}, Spacings -> 0],
  Placed[LineLegend[Directive[#, Thickness[0.005]] & /@ cols,
    {"no predator, P0 = 0 (= M1)", "M2: linear predation, P0 = 2", "M3: Holling II, P0 = 2"}, LegendLayout -> "Row"], Below]];

(* u 扫描：T_exc、H、N(30) 与长期 N* *)
uPts[key_, j_] := Table[{row["u"], row["mets"][[j]][key]}, {row, tabC}];
mk = {Graphics[{GrayLevel[0.35], Disk[]}], Graphics[{RGBColor[0.15, 0.45, 0.75], Rectangle[]}], Graphics[{RGBColor[0.85, 0.35, 0.1], Polygon[{{0, 0}, {1, 0}, {0.5, 0.9}}]}]};
uPanel[key_, ylab_, yr_, extra_: {}, last_: False] := ListLinePlot[Table[uPts[key, j], {j, 3}],
  PlotStyle -> (Directive[#, Thickness[0.004]] & /@ cols), PlotMarkers -> ({#, 0.035} & /@ mk), PlotRange -> {{-0.005, 0.305}, yr},
  Evaluate[baseOpts], FrameLabel -> {If[last, "control rate u (1/yr), identical in all three arms", None], ylab},
  FrameTicks -> {{Automatic, Automatic}, {If[last, Automatic, Table[{u, ""}, {u, 0, 0.3, 0.05}]], Automatic}},
  ImagePadding -> {{70, 15}, {If[last, 45, 8], 8}}, AspectRatio -> 0.3, Epilog -> extra];
uHline[yr_] := {colM3, Dotted, Line[{{uH, yr[[1]]}, {uH, yr[[2]]}}],
  Text[Style[Row[{Subscript["u", "H"], " (M3 Hopf)"}], 9, colM3], {uH + 0.003, yr[[1]] + 0.9 (yr[[2]] - yr[[1]])}, {-1, 0}]};
nStarCurves = {{colM1, Dashed, Line[Table[{u, kEff[u]}, {u, 0, 0.3, 0.01}]]},
  {colM2, Dashed, Line[{{0, nStar["M2"]}, {0.3, nStar["M2"]}}]}, {colM3, Dashed, Line[{{uH, nStar["M3"]}, {0.3, nStar["M3"]}}]},
  Text[Style["dashed: long-run equilibrium N*", 9, GrayLevel[0.3]], {0.297, 9500}, {1, 0}]};
figU = Legended[Column[{
    Show[uPanel["Texc", Row[{"time above target ", Subscript["T", "exc"], " (yr)"}], {0, 31}, uHline[{0, 31}]],
      PlotLabel -> Style["T09 \[CenterDot] E2: increment from predators at the same control rate (30-yr window)", 13], ImagePadding -> {{70, 15}, {8, 30}}],
    uPanel["H", "removed in 30 yr H (head)", {0, 42000}, uHline[{0, 42000}]],
    uPanel["NT", "N(30) (head)", {0, 10500}, Join[uHline[{0, 10500}], nStarCurves], True]}, Spacings -> 0],
  Placed[PointLegend[cols, {"no predator (= M1)", "M2, P0 = 2", "M3, P0 = 2"}, LegendMarkers -> ({#, 12} & /@ mk), LegendLayout -> "Row"], Below]];

(* P0 的影响：M3 与 M2 的 N(t) *)
p0Cols = {RGBColor[0.55, 0.55, 0.55], Black, RGBColor[0.2, 0.55, 0.3], RGBColor[0.55, 0.25, 0.65]};
p0Panel[mod_, lab_, last_] := Module[{rows = Select[tabB, #[[1]]["model"] === mod &]},
  Plot[Evaluate[Table[r[[3, 1]][t], {r, rows}]], {t, 0, tEnd}, PlotRange -> {0, 8000},
    PlotStyle -> (Directive[#, Thickness[0.004]] & /@ p0Cols), Evaluate[baseOpts],
    FrameLabel -> {If[last, "time t (yr)", None], "wild boar N (head)"},
    FrameTicks -> {{Automatic, Automatic}, {If[last, Automatic, Table[{t, ""}, {t, 0, 30, 5}]], Automatic}},
    Epilog -> {targetLine[8000], Table[If[NumericQ[rows[[k, 2]]["tFirstBelow"]],
        {p0Cols[[k]], PointSize[0.016], Point[{rows[[k, 2]]["tFirstBelow"], nTarget}]}, {}], {k, Length[rows]}],
      Text[Style[lab, 11], Scaled[{0.98, 0.92}], {1, 0}]},
    ImagePadding -> {{70, 15}, {If[last, 45, 8], If[last, 8, 30]}}, AspectRatio -> 0.35]];
figP0 = Legended[Column[{
    Show[p0Panel["M2", "M2 (linear predation), invasion rate 0.85 /yr", False],
      PlotLabel -> Style["T09 \[CenterDot] E2: effect of the number of arriving predators P0 (u = 0.15 /yr)", 13]],
    p0Panel["M3", "M3 (Holling II), invasion rate 0.139 /yr", True]}, Spacings -> 0],
  Placed[LineLegend[Directive[#, Thickness[0.004]] & /@ p0Cols, ("P0 = " <> ToString[Round[#]]) & /@ p0List, LegendLayout -> "Row"], Below]];

exportFig["T09_E2_timeseries_baseline", figTs];
exportFig["T09_E2_increment_vs_u", figU];
exportFig["T09_E2_P0_sensitivity", figP0];

(* ================= 数值结果 ================= *)
metKeys = {"Npeak", "tPeak", "Texc", "tFirstBelow", "H", "NT", "PT", "tailMin", "tailMax", "tailMean", "Nmin", "Pmin", "Pmax"};
fmt[v_] := If[NumericQ[v], v, "not reached"];
exportCSV["T09_checks", {"check", "result", "detail"}, checksT09];
exportCSV["T09_predictions", {"quantity", "prediction (written before coding)", "result", "verdict"}, predT09];
exportCSV["T09_baseline_metrics", Join[{"arm", "model", "P0", "u_per_yr"}, metKeys, {"invasion_rate_per_yr", "long_run"}],
  Table[Join[{armsA[[i, 1]], armsA[[i, 2]], armsA[[i, 3]], u0B}, fmt /@ (metA[[i]] /@ metKeys),
    {If[i == 1, "n/a", invasion[armsA[[i, 2]], u0B]], If[i == 1, "N = K(1 - u/r) = 7000", longRunClass[armsA[[i, 2]], u0B]]}], {i, 3}]];
exportCSV["T09_P0_sensitivity", Join[{"model", "P0"}, metKeys, {"first_below_60yr_run", "shift_vs_P0_2", "predicted_shift"}],
  Table[Module[{sr = SelectFirst[shiftRows, #[[1]] === r[[1]]["model"] && #[[2]] == r[[1]]["P0"] &, {0, 0, 0, 0., 0.}]},
    Join[{r[[1]]["model"], r[[1]]["P0"]}, fmt /@ (r[[2]] /@ metKeys), {fmt[tFirstLong[{r[[1]]["model"], r[[1]]["P0"]}]], sr[[4]], sr[[5]]}]], {r, tabB}]];
exportCSV["T09_u_scan_metrics", Join[{"u_per_yr", "arm"}, metKeys, {"long_run_class", "long_run_Nstar", "long_run_increment_dNstar"}],
  Flatten[Table[Module[{mod = {"M1", "M2", "M3"}[[j]]},
      Join[{row["u"], mod}, fmt /@ (row["mets"][[j]] /@ metKeys),
        If[j == 1, {"no predator", kEff[row["u"]], 0.},
          {longRunClass[mod, row["u"]], If[row["u"] >= uT[mod], kEff[row["u"]], nStar[mod]], dNstar[mod, row["u"]]}]]],
     {row, tabC}, {j, 3}], 1]];
