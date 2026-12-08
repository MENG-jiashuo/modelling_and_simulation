(* ::Package:: *)
(* src/experiments/T12_interactive.wl — T12：M3 的 Manipulate 与报告用快照（experiments.md §4"交互"）；系统边界图见 T12_system_diagram.wl
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T12_interactive.wl
   - 交互只用于沟通，不代替固定实验；报告中的数字都来自 T03–T11 的固定实验。
   - 滑块范围限制在参数表范围内（T08 扫描与 T11 的特征值核验已覆盖）。
   预测见 docs/progress.md（2026-12-07 · T12 理论预测）。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[];
{n0B, p0B, u0B, tWin} = p /@ {"N0", "P0", "u0", "T"};
nTarget = p["Ntarget"];
predT12 = {};
recordPred[name_, pred_, res_, ok_] := (AppendTo[predT12, {name, pred, res, If[TrueQ[ok], "matches", "does not match"]}];
  Print[If[TrueQ[ok], "PRED ok   ", "PRED miss "], name, "  predicted: ", pred, "  result: ", res]);

(* ================= 1. 解析部分：长期状态与平衡点（r、a、e、m、N0 取基线） ================= *)
sliderRanges = <|"u" -> {0., 0.45, 0.01}, "K" -> {7000., 20000., 500.}, "h" -> {0.01, 0.05, 0.0025}, "P0" -> {0, 10, 1}, "tMax" -> {30, 100, 10}|>;
parsKH[k_, h_] := Join[p, <|"K" -> k, "h" -> h|>];
nStarOf[pp_] := If[pp["e"] > pp["m"] pp["h"], pp["m"]/(pp["a"] (pp["e"] - pp["m"] pp["h"])), Infinity];
kEffOf[pp_, u_] := pp["K"] (1 - u/pp["r"]);
kHopfOf[pp_, u_] := (1 + 2 pp["a"] pp["h"] nStarOf[pp])/(pp["a"] pp["h"] (1 - u/pp["r"]));
classM3[pp_, u_] := Which[u >= pp["r"], "boar extinct", kEffOf[pp, u] <= nStarOf[pp], "predator cannot persist",
  pp["K"] > kHopfOf[pp, u], "limit cycle", True, "stable coexistence"];
pStarOf[pp_, u_] := With[{ns = nStarOf[pp]}, ns (pp["r"] (1 - ns/pp["K"]) - u)/holling2[ns, pp]];
eqOf[pp_, u_] := Switch[classM3[pp, u], "boar extinct", {0., 0.}, "predator cannot persist", {kEffOf[pp, u], 0.}, _, {nStarOf[pp], pStarOf[pp, u]}];
Clear[nnS, ppS, uuS, rS, kS, aS, hS, eS, mS];
jSym = D[rhsM3Dim[{nnS, ppS}, uuS, <|"r" -> rS, "K" -> kS, "a" -> aS, "h" -> hS, "e" -> eS, "m" -> mS|>], {{nnS, ppS}}];
jNum[pp_, u_, {n_, q_}] := jSym /. {nnS -> n, ppS -> q, uuS -> u, rS -> pp["r"], kS -> pp["K"], aS -> pp["a"], hS -> pp["h"], eS -> pp["e"], mS -> pp["m"]};
eigAt[pp_, u_] := Eigenvalues[jNum[pp, u, eqOf[pp, u]]];
(* 按特征值独立分类（同 T11）：无天敌平衡处天敌的增长率；可入侵时看共存点特征值实部 *)
eigClassM3[pp_, u_] := Module[{ke = kEffOf[pp, u], inv, ev},
  If[u >= pp["r"], Return[{"boar extinct", Missing[]}]];
  inv = pp["e"] holling2[ke, pp] - pp["m"];
  If[inv <= 0, Return[{"predator cannot persist", inv}]];
  ev = Max[Re[Eigenvalues[jNum[pp, u, {nStarOf[pp], pStarOf[pp, u]}]]]];
  {If[ev < 0, "stable coexistence", "limit cycle"], ev}];

(* ================= 2. 求解与面板（Manipulate 与快照共用同一组函数） ================= *)
solveT12[pp_, u_, p0_, tMax_] := simulateMgmt["M3", u &, pp, {n0B, p0}, Max[tMax, tWin], Evaluate[refOpts[]]];
m1N[pp_, u_, t_] := With[{ke = kEffOf[pp, u], g = pp["r"] - u}, ke/(1 + (ke/n0B - 1) Exp[-g t])];
colN = RGBColor[0.85, 0.35, 0.1]; colP = RGBColor[0.2, 0.45, 0.7]; colRef = GrayLevel[0.5]; colNull = RGBColor[0.3, 0.6, 0.35]; colTarget = RGBColor[0.55, 0.15, 0.45];   (* 深紫：明暗两种界面都可见 *)
fontT12 = {FontFamily -> "Helvetica", FontSize -> 11};
numStr[x_, ___] := If[NumericQ[x], ToString[NumberForm[Round[x], DigitBlock -> 3, NumberSeparator -> " "]], ToString[x]];   (* 取整显示 *)
sigStr[x_, s_: 3] := If[NumericQ[x], ToString[NumberForm[N[x], s, DigitBlock -> 3, NumberSeparator -> " "]], ToString[x]];
classLabel[c_] := c /. {"predator cannot persist" -> "predator cannot persist (long-run P = 0)"};

tsNPlot[sol_, pp_, u_, tMax_, opts___] := Module[{tg = Subdivide[0., N[tMax], 1500], nv, nref, ymax},
  nv = sol[[1]][tg]; nref = m1N[pp, u, tg]; ymax = 1.08 Max[nv, nref, nTarget];
  ListLinePlot[{Transpose[{tg, nref}], Transpose[{tg, nv}]}, PlotRange -> {{0, tMax}, {0, ymax}},
   PlotStyle -> {Directive[colRef, Dashed, AbsoluteThickness[1.5]], Directive[colN, AbsoluteThickness[2]]},
   Frame -> True, FrameLabel -> {"time t (yr)", "boar N (head)"}, BaseStyle -> fontT12,
   GridLines -> {None, {{nTarget, Directive[colTarget, Dotted, AbsoluteThickness[1.5]]}}},
   AspectRatio -> 0.45, ImageSize -> 360, opts]];
tsPPlot[sol_, pp_, u_, tMax_, opts___] := Module[{tg = Subdivide[0., N[tMax], 1500], pv},
  pv = sol[[2]][tg];
  ListLinePlot[Transpose[{tg, pv}], PlotRange -> {{0, tMax}, {0, 1.1 Max[pv, 1.]}},
   PlotStyle -> Directive[colP, AbsoluteThickness[2]], Frame -> True, FrameLabel -> {"time t (yr)", "leopard P"},
   BaseStyle -> fontT12, AspectRatio -> 0.45, ImageSize -> 360, opts]];
phasePlot[sol_, pp_, u_, tMax_, opts___] := Module[{tg = Subdivide[0., N[tMax], 3000], pts, ns = nStarOf[pp], ke = kEffOf[pp, u],
    eq = eqOf[pp, u], cls = classM3[pp, u], nmax, pmax, nullB, stable},
  pts = Transpose[{sol[[1]][tg], sol[[2]][tg]}];
  nmax = 1.05 Max[pts[[All, 1]], pp["K"]]; pmax = 1.15 Max[pts[[All, 2]], eq[[2]], 1.];
  nullB = Table[{n, (pp["r"] (1 - n/pp["K"]) - u)/(holling2[n, pp]/n)}, {n, Subdivide[1., ke, 400]}];
  stable = MemberQ[{"stable coexistence", "predator cannot persist"}, cls];
  Graphics[{
    {colNull, AbsoluteThickness[1.5], Line[nullB]},
    If[ns < nmax, {colNull, AbsoluteThickness[1.5], Dashed, Line[{{ns, 0}, {ns, pmax}}]}, {}],
    {colN, AbsoluteThickness[1.3], Line[pts]},
    {Black, AbsolutePointSize[7], Point[pts[[1]]]},
    {Black, AbsoluteThickness[1.5], If[stable, {AbsolutePointSize[10], Point[eq]}, {AbsolutePointSize[11], Point[eq], White, AbsolutePointSize[7], Point[eq]}]}},
   PlotRange -> {{0, nmax}, {0, pmax}}, Frame -> True, FrameLabel -> {"boar N (head)", "leopard P"}, BaseStyle -> fontT12,
   AspectRatio -> 0.75, ImageSize -> 380, GridLines -> None, opts]];
infoT12[sol_, pp_, u_] := Module[{metT12 = mgmtMetrics[sol, pp, tWin, 20.], cls = classM3[pp, u], ev = eigAt[pp, u], ns = nStarOf[pp]},
  Grid[{
    {Style["long-run state (T08 conditions):", Bold], Style[classLabel[cls], Bold]},
    {"long-run equilibrium (N, P):", "(" <> numStr[eqOf[pp, u][[1]], 0] <> ", " <> sigStr[eqOf[pp, u][[2]], 3] <> ")"},
    {"eigenvalues there (1/yr):", StringRiffle[sigStr[#, 3] & /@ Chop[ev, 1.*^-12], ",  "]},
    {"coexistence N* = m/(a(e \[Minus] mh)):", If[ns === Infinity, "none (e \[LessEqual] m h)", numStr[ns, 0] <> " head"]},
    {"K(1 \[Minus] u/r) / Hopf K_H(u):", numStr[kEffOf[pp, u], 0] <> " / " <> If[ns === Infinity, "\[Dash]", numStr[kHopfOf[pp, u], 0]] <> " head"},
    {"first 30 yr: years above 3500, T_exc:", sigStr[metT12["Texc"], 4] <> " yr"},
    {"first 30 yr: removal H = \[Integral]uN dt:", numStr[metT12["H"], 0] <> " head"},
    {"N(30), P(30):", numStr[metT12["NT"], 0] <> " head, " <> sigStr[metT12["PT"], 3]}},
   Alignment -> {{Right, Left}}, Spacings -> {1, 0.4}, BaseStyle -> fontT12]];
legendT12 = Row[{LineLegend[{Directive[colN, AbsoluteThickness[2]], Directive[colRef, Dashed], Directive[colTarget, Dotted, AbsoluteThickness[1.5]], Directive[colP, AbsoluteThickness[2]], Directive[colNull, AbsoluteThickness[1.5]], Directive[colNull, Dashed]},
     {"M3 boar N", "same u, no predator", "target N = 3500", "leopard P", "boar nullcline", "leopard nullcline N = N*"}, LegendLayout -> "Row", LabelStyle -> fontT12]}];
panelT12[u_, k_, h_, p0_, tMax_] := Module[{pp = parsKH[N[k], N[h]], sol},
  sol = solveT12[pp, N[u], N[p0], tMax];
  Column[{Row[{Column[{tsNPlot[sol, pp, u, tMax], tsPPlot[sol, pp, u, tMax]}], Spacer[10], phasePlot[sol, pp, u, tMax]}],
    legendT12,
    Row[{infoT12[sol, pp, u], Spacer[20], Style["phase plane: dot = start (N0 = 7000); filled = stable equilibrium; open = unstable (cycle around it)\ninteraction is for exploration only; all reported numbers come from the fixed experiments (T08\[Dash]T11)", 9, GrayLevel[0.35], FontFamily -> "Helvetica"]}]},
   Spacings -> 0.6]];

manipT12 = Manipulate[panelT12[u, k, h, p0, tMax],
  {{u, 0.15, "control rate u (1/yr)"}, 0., 0.45, 0.01, Appearance -> "Labeled"},
  {{k, 10000, "carrying capacity K (head)"}, 7000, 20000, 500, Appearance -> "Labeled"},
  {{h, 0.02, "handling time h (yr)"}, 0.01, 0.05, 0.0025, Appearance -> "Labeled"},
  {{p0, 2, "arriving leopards P0"}, 0, 10, 1, Appearance -> "Labeled"},
  {{tMax, 30, "window shown (yr)"}, 30, 100, 10, Appearance -> "Labeled"},
  TrackedSymbols :> {u, k, h, p0, tMax}, SaveDefinitions -> True, ContinuousAction -> False,
  FrameLabel -> {None, None, Style["T12 \[CenterDot] M3 explorer: boar\[Dash]leopard dynamics under constant control (r = 0.5 /yr, a = 0.015, e = 0.01, m = 0.2 /yr, N0 = 7000)", 12, FontFamily -> "Helvetica"], None}];

(* ================= 3. 核验与预测对照 ================= *)
(* 3.1 滑块网格：解析分类 = 特征值分类 *)
gridU = Range @@ sliderRanges["u"]; gridK = Range @@ sliderRanges["K"]; gridH = Range @@ sliderRanges["h"];
gridRes = Flatten[Table[Module[{pp = parsKH[k, h], ec}, ec = eigClassM3[pp, u];
     {classM3[pp, u], ec[[1]], ec[[2]]}], {u, gridU}, {k, gridK}, {h, gridH}], 2];
gridMism = Count[gridRes, {c1_, c2_, v_} /; c1 =!= c2 && (! NumericQ[v] || Abs[v] > 1.*^-9)];
recordPred["slider grid: displayed long-run state (T08 conditions) = Jacobian eigenvalue class",
  "0 disagreements over 46 x 27 x 17 = 21 114 points", ToString[gridMism] <> " disagreements over " <> ToString[Length[gridRes]] <> " points; classes: " <>
   ToString[Normal[Counts[gridRes[[All, 1]]]]], gridMism == 0 && Length[gridRes] == 21114];

(* 3.2 基线快照复现 T09 *)
ppB = parsKH[p["K"], p["h"]];
solB = solveT12[ppB, u0B, p0B, 30];
metB = mgmtMetrics[solB, ppB, tWin, 20.];
okB = Abs[metB["Texc"] - 24.933733211653] < 1.*^-6 && Abs[metB["H"] - 24070.076523033924] < 1.*^-3 &&
  Abs[metB["NT"] - 1874.9864149949046] < 1.*^-3 && Abs[metB["PT"] - 41.123989871680934] < 1.*^-5 && classM3[ppB, u0B] === "stable coexistence";
recordPred["baseline setting reproduces T09 (u = 0.15, K = 10 000, h = 0.02, P0 = 2)", "T_exc = 24.934 yr, H = 24 070, N(30) = 1875.0, P(30) = 41.12, stable coexistence",
  "T_exc = " <> nf[metB["Texc"], 8] <> " yr, H = " <> nf[metB["H"], 8] <> ", N(30) = " <> nf[metB["NT"], 7] <> ", P(30) = " <> nf[metB["PT"], 6] <> ", " <> classM3[ppB, u0B] <>
   "; largest difference from results/T09_baseline_metrics.csv " <> sci[Max[Abs[{metB["Texc"] - 24.933733211653, metB["H"] - 24070.076523033924, metB["NT"] - 1874.9864149949046, metB["PT"] - 41.123989871680934}]]], okB];

(* 3.3 三个快照的长期状态；u = 0.40 时 N -> K(1 - u/r) = 2000（100 年后检查） *)
snapU = {0.05, 0.15, 0.40};
snapClass = classM3[ppB, #] & /@ snapU;
(* 天敌衰减率 e F(K_eff) - m 只有 -0.0125 /yr（时间尺度 80 年）。第一版只积分 400 年：N(400) = 1998.72，P(400) = 5.96e-3，未收敛，判为不符；
   这是检验时长不够，不是分类错误。现在按衰减率取时长 25/|rate|。 *)
rate40 = p["e"] holling2[kEffOf[ppB, 0.40], ppB] - p["m"];
tLong40 = Ceiling[25/Abs[rate40], 100];
sol40 = solveT12[ppB, 0.40, p0B, tLong40];
recordPred["snapshot states at u = 0.05 / 0.15 / 0.40 (K = 10 000, h = 0.02)", "limit cycle / stable coexistence / predator cannot persist (N -> 2000)",
  StringRiffle[snapClass, " / "] <> "; at u = 0.40 the predator decays at " <> nf[rate40, 4] <> " /yr, so the check integrates " <> ToString[tLong40] <> " yr: N = " <> nf[sol40[[1]][tLong40], 8] <>
   ", P = " <> sci[sol40[[2]][tLong40]] <> " (first version: 400 yr, N = 1998.72, P = 5.96e-3, not yet converged)" <>
   "; K_H(0.05) = " <> nf[kHopfOf[ppB, 0.05], 6],
  snapClass === {"limit cycle", "stable coexistence", "predator cannot persist"} && Abs[sol40[[1]][tLong40] - 2000] < 1 && sol40[[2]][tLong40] < 1.*^-3];

(* 3.4 h 的作用 *)
hTest = {0.01, 0.03, 0.04, 0.0425, 0.05};
hRes = {#, nStarOf[parsKH[p["K"], #]], classM3[parsKH[p["K"], #], u0B]} & /@ hTest;
(* 闭式：K(1 - u/r) = m/(a(e - m h)) => h = (e - m/(a K_eff))/m（第一版用 FindRoot，因 nStarOf 内的 If 得到奇异 Jacobian，已改） *)
hLoss = (p["e"] - p["m"]/(p["a"] kEffOf[ppB, u0B]))/p["m"];
recordPred["handling time (K = 10 000, u = 0.15): N* = 1667 / 3333 / 6667 at h = 0.01 / 0.03 / 0.04; predator lost from h = 0.0405; none at h = 0.05",
  "as stated (T08: h_loss = 0.040476)",
  StringRiffle[("h = " <> ToString[#[[1]]] <> ": N* = " <> numStr[#[[2]], 0] <> ", " <> #[[3]]) & /@ hRes, "; "] <> "; h_loss = " <> nf[hLoss, 6],
  Abs[hRes[[1, 2]] - 5000/3] < 1.*^-6 && Abs[hRes[[2, 2]] - 10000/3] < 1.*^-6 && Abs[hRes[[3, 2]] - 20000/3] < 1.*^-6 &&
   hRes[[3, 3]] === "stable coexistence" && hRes[[4, 3]] === "predator cannot persist" && hRes[[5, 2]] === Infinity && Abs[hLoss - 0.040476] < 1.*^-6];

(* 3.5 P0 = 0 即 M1 *)
p0Err = Max[Table[Module[{s = solveT12[parsKH[k, 0.02], u, 0., 100]},
     Max[Abs[s[[1]][Subdivide[0., 100., 2000]] - m1N[parsKH[k, 0.02], u, Subdivide[0., 100., 2000]]]/kEffOf[parsKH[k, 0.02], u]]], {u, {0., 0.15, 0.45}}, {k, {7000., 20000.}}]];
recordPred["P0 = 0 gives the M1 logistic solution", "relative error < 1e-6", "largest relative error " <> sci[p0Err] <> " (6 settings, 100 yr)", p0Err < 1.*^-6];

(* 3.6 响应速度：随机 30 个滑块位置，计时一次完整面板构建（求解 + 指标 + 图形对象，不含前端渲染） *)
SeedRandom[numerics["seed"]];
timings = Table[First[AbsoluteTiming[panelT12[RandomChoice[gridU], RandomChoice[gridK], RandomChoice[gridH], RandomInteger[{0, 10}], RandomChoice[{30, 60, 100}]]]], {30}];
recordPred["time to rebuild the panel after a slider move", "< 0.1 s", "median " <> nf[1000 Median[timings], 3] <> " ms, max " <> nf[1000 Max[timings], 3] <> " ms over 30 random settings (front-end rendering not included)",
  Max[timings] < 0.1];

(* ================= 4. 报告用快照（与 Manipulate 同一组函数） ================= *)
snapHeads = {"u = 0.05 /yr: limit cycle", "u = 0.15 /yr (current): stable coexistence", "u = 0.40 /yr: predator cannot persist"};
snapTMax = 60;
snapSols = solveT12[ppB, #, p0B, snapTMax] & /@ snapU;
snapCol[j_] := {Style[snapHeads[[j]], 12, Bold, FontFamily -> "Helvetica"],
   tsNPlot[snapSols[[j]], ppB, snapU[[j]], snapTMax, ImageSize -> 330],
   tsPPlot[snapSols[[j]], ppB, snapU[[j]], snapTMax, ImageSize -> 330],
   phasePlot[snapSols[[j]], ppB, snapU[[j]], snapTMax, ImageSize -> 330]};
figSnap = Labeled[Grid[Transpose[snapCol /@ Range[3]], Spacings -> {1, 0.6}, Alignment -> Center],
  {Style["T12 \[CenterDot] three settings of the M3 explorer (K = 10 000, h = 0.02 yr, P0 = 2, N0 = 7000; 60-yr window)", 13, FontFamily -> "Helvetica"],
   Column[{legendT12, Style["Phase plane: black dot = start; filled = stable equilibrium; open = unstable coexistence point (trajectory approaches a limit cycle). The interactive version is in notebook 04, section 4.", 10, FontFamily -> "Helvetica"]}, Alignment -> Center]},
  {Top, Bottom}];

exportFig["T12_manipulate_snapshots", figSnap];
exportCSV["T12_predictions", {"quantity", "prediction (written before coding)", "result", "verdict"}, predT12];
Print["T12 (Manipulate): predictions: ", Count[predT12, {_, _, _, "matches"}], "/", Length[predT12], " match."];
