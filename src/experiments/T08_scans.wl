(* ::Package:: *)
(* src/experiments/T08_scans.wl — E1/E3 参数扫描：M1/M2/M3 控制扫描、M3 的 K 与 h 扫描找 Hopf、两参数稳定性图（T08）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T08_scans.wl
   预测写在 docs/progress.md（2026-12-07 · T08）。
   做法：每个参数点先用特征值判断吸引子（稳定平衡或极限环），再用长时间积分核验；
         离转变点很近的点收敛太慢，单独列出，不算错判。
   M2 用 rhsM3Nondim 的 q = 0 特例（h = 0 时两者完全相同，T07 已验证）。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[]; g = nondimGroups[];
{cB, qB, alB, deB, x0B, y0B} = g /@ {"c", "q", "alpha", "delta", "x0", "y0"};
rB = p["r"]; kB = p["K"]; aB = p["a"]; psB = rB/aB;
checksT08 = {};
recordT08[name_, ok_, detail_] := (AppendTo[checksT08, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);

(* ================= 0. 工具：平衡点、特征值、吸引子 ================= *)
Clear[xx, yy, cc, qq, aa, dd];
jSym = jacobian2D[rhsM3Nondim[{xx, yy}, cc, qq, aa, dd], {xx, yy}];
jNum[{c_, q_, al_, de_}, {xe_, ye_}] := jSym /. {xx -> xe, yy -> ye, cc -> c, qq -> q, aa -> al, dd -> de};
eigDom[m_] := First[MaximalBy[Eigenvalues[N[m]], Re]];
coexM3[{c_, q_, al_, de_}] := Module[{xs},
  If[al <= de q, Return[Missing["infeasible"]]];
  xs = de/(al - de q);
  If[1 - c - xs <= 0, Missing["infeasible"], {xs, (1 - c - xs) (1 + q xs)}]];

(* 理论吸引子：{类型, 平衡点, 主特征值}。类型："coex-stable" / "cycle" / "predator-free" / "extinct" *)
attractorM3[pars : {c_, q_, al_, de_}] := Module[{co = coexM3[pars], ev},
  Which[
    ! MissingQ[co], ev = eigDom[jNum[pars, co]];
      {If[Re[ev] < 0, "coex-stable", "cycle"], co, ev},
    c < 1, {"predator-free", {1 - c, 0.}, eigDom[jNum[pars, {1 - c, 0.}]]},
    True, {"extinct", {0., 0.}, eigDom[jNum[pars, {0., 0.}]]}]];

(* 长时间积分并分类：比较 [T/2 - w, T/2] 与 [T - w, T] 两个窗口里 x 的振幅。
   振幅 < 1e-6：已收敛；后窗振幅 / 前窗振幅 >= 0.99（不再缩小）：极限环；其余：仍在衰减的暂态（收敛中）。 *)
tLong = 8000.; wWin = 300.; ampTol = 1.*^-6;
classifyRun[pars : {c_, q_, al_, de_}, ini_List, T_: tLong] := Module[{sol, xs1, xs2, ys2, a1, a2, cls},
  sol = solve2D[rhsM3Nondim[#, c, q, al, de] &, ini, T, refOpts[]];
  xs1 = Table[sol[[1]][t], {t, T/2 - wWin, T/2, 0.05}];
  xs2 = Table[sol[[1]][t], {t, T - wWin, T, 0.05}];
  ys2 = Table[sol[[2]][t], {t, T - wWin, T, 0.05}];
  a1 = Max[xs1] - Min[xs1]; a2 = Max[xs2] - Min[xs2];
  cls = Which[a2 < ampTol, "converged", a2/a1 >= 0.99, "cycle", True, "decaying"];
  <|"class" -> cls, "amp1" -> a1, "amp2" -> a2, "xEnd" -> sol[[1]][T], "yEnd" -> sol[[2]][T],
    "xMin" -> Min[xs2], "xMax" -> Max[xs2], "yMin" -> Min[ys2], "yMax" -> Max[ys2]|>];
consistentQ[theory_String, meas_String] := If[theory === "cycle", meas === "cycle", meas =!= "cycle"];

(* ================= 1. 控制扫描（E1）：c = u/r ∈ [0, 1.2] ================= *)
cH = 1 - (1 + 2 qB deB/(alB - deB qB))/qB;         (* 2/9 *)
xsB = deB/(alB - deB qB);
cT3 = 1 - xsB; cT2 = 1 - deB/alB;
cList = Range[0., 1.2, 0.01];
nearTrans[c_] := Min[Abs[c - {cH, cT3, cT2, 1.}]] < 0.005;
t0 = AbsoluteTime[];
scanC = Table[Module[{pars3 = {c, qB, alB, deB}, pars2 = {c, 0., alB, deB}, th3, th2, m3, m2},
    th3 = attractorM3[pars3]; th2 = attractorM3[pars2];
    m3 = classifyRun[pars3, {x0B, y0B}]; m2 = classifyRun[pars2, {x0B, y0B}];
    <|"c" -> c, "u" -> c rB, "th3" -> th3, "th2" -> th2, "m3" -> m3, "m2" -> m2|>], {c, cList}];
Print["control scan: ", Length[cList], " values x 2 models, ", Round[AbsoluteTime[] - t0, 0.1], " s"];
mism3 = Select[scanC, ! nearTrans[#c] && ! consistentQ[#th3[[1]], #m3["class"]] &];
mism2 = Select[scanC, ! nearTrans[#c] && ! consistentQ[#th2[[1]], #m2["class"]] &];
recordT08["M3 control scan: eigenvalue attractor = long-run integration", mism3 === {},
  ToString[Count[scanC, a_ /; ! nearTrans[a["c"]]]] <> " points away from transitions, " <> ToString[Length[mism3]] <> " mismatches" <>
    If[mism3 === {}, "", " at c = " <> ToString[#c & /@ mism3]]];
recordT08["M2 control scan: eigenvalue attractor = long-run integration (no cycles)", mism2 === {} && FreeQ[#th2[[1]] & /@ scanC, "cycle"],
  ToString[Length[mism2]] <> " mismatches; theory never predicts a cycle"];
nearRows = Select[scanC, nearTrans[#c] &];
Print["  near-transition points {c, M3 theory, M3 measured, M2 theory, M2 measured}: ",
  {#c, #th3[[1]], #m3["class"], #th2[[1]], #m2["class"]} & /@ nearRows];
(* 共存区内野猪平衡与 c 无关 *)
coexRows3 = Select[scanC, MatchQ[#th3[[1]], "coex-stable"] && ! nearTrans[#c] &];
dxs3 = Max[Abs[#m3["xEnd"] - xsB] & /@ coexRows3];
recordT08["M3 stable coexistence: boar settles at x* = 0.2222 for every c in (c_H, c_T3)", dxs3 < 1.*^-6,
  "max |x(T) - x*| = " <> sci[dxs3] <> " over " <> ToString[Length[coexRows3]] <> " values of c"];

(* 转变点：FindRoot 求特征值实部为零 *)
trM3[c_?NumericQ] := Tr[jNum[{c, qB, alB, deB}, coexM3[{c, qB, alB, deB}]]];
cHnum = c /. FindRoot[trM3[c] == 0, {c, SetPrecision[0.2, 30]}, WorkingPrecision -> 30];
recordT08["Hopf point from Re(lambda) = 0 equals c_H = 2/9", Abs[cHnum - 2/9] < 1.*^-10, "c_H = " <> ToString[N[cHnum, 12]] <> ", error " <> sci[N[cHnum - 2/9]]];
lamYfree[c_?NumericQ, q_] := alB (1 - c)/(1 + q (1 - c)) - deB;
cT3num = c /. FindRoot[lamYfree[c, qB] == 0, {c, 0.7}];
cT2num = c /. FindRoot[lamYfree[c, 0.] == 0, {c, 0.8}];
recordT08["M3 transcritical (predator loss) at c_T3 = 1 - x* = 0.7778", Abs[cT3num - cT3] < 1.*^-10, "c_T3 = " <> nf[cT3num, 8]];
recordT08["M2 transcritical (predator loss) at c_T2 = 1 - delta/alpha = 0.8667", Abs[cT2num - cT2] < 1.*^-10, "c_T2 = " <> nf[cT2num, 8]];
dTrdc = (trM3[cH + 1.*^-4] - trM3[cH - 1.*^-4])/(2.*^-4);
recordT08["transversality at c_H: d(trace)/dc = -q x*/(1 + q x*) = -0.4", Abs[dTrdc + qB xsB/(1 + qB xsB)] < 1.*^-6, "numerical " <> nf[dTrdc, 6]];

(* ================= 2. Hopf 附近：振幅与周期（supercritical 检验） ================= *)
omegaH = Abs[Im[eigDom[jNum[{cH, qB, alB, deB}, coexM3[{cH, qB, alB, deB}]]]]];
periodH = 2 Pi/omegaH;
dcList = {0.004, 0.008, 0.016, 0.032, 0.064};
tHopf = 20000.;
hopfRows = Table[Module[{c = cH - dc, co, rin, rout, pk, per},
    co = coexM3[{c, qB, alB, deB}];
    rin = classifyRun[{c, qB, alB, deB}, co + {0.01, 0.}, tHopf];                 (* 从平衡点附近出发 *)
    rout = solve2DWithMaxima[rhsM3Nondim[#, c, qB, alB, deB] &, {x0B, y0B}, tHopf, refOpts[]];   (* 从外部出发 *)
    pk = Select[rout["xMax"], #[[1]] > tHopf - 2000 &];
    per = Mean[Differences[pk[[All, 1]]]];
    {dc, c, rin["class"], rin["xMax"] - rin["xMin"], Max[pk[[All, 2]]] - Min[Table[rout["sol"][[1]][t], {t, tHopf - wWin, tHopf, 0.05}]], per}],
  {dc, dcList}];
Print["Hopf rows {c_H - c, c, class(inside start), amplitude inside, amplitude outside, period}:"]; Print /@ hopfRows;
ampIn = hopfRows[[All, 4]]; ampOut = hopfRows[[All, 5]];
recordT08["near c_H: starts inside and outside reach the same cycle", Max[Abs[ampIn - ampOut]/ampOut] < 1.*^-3 && AllTrue[hopfRows[[All, 3]], # === "cycle" &],
  "max relative amplitude difference " <> sci[Max[Abs[ampIn - ampOut]/ampOut]]];
fitSmall = LinearModelFit[Transpose[{Log[dcList[[1 ;; 3]]], Log[ampIn[[1 ;; 3]]]}], s, s];
slopeSmall = fitSmall["BestFitParameters"][[2]];
recordT08["supercritical Hopf: amplitude ~ (c_H - c)^(1/2)", Abs[slopeSmall - 0.5] < 0.02,
  "log-log slope (3 smallest distances) = " <> nf[slopeSmall, 4] <> "; all 5 points: " <> nf[D[Fit[Transpose[{Log[dcList], Log[ampIn]}], {1, s}, s], s], 4]];
recordT08["cycle period -> 2 pi/omega_H = 17.207 tau (34.41 yr) as c -> c_H", Abs[hopfRows[[1, 6]]/periodH - 1] < 0.01,
  "period at c_H - 0.004: " <> nf[hopfRows[[1, 6]], 5] <> " tau (" <> nf[hopfRows[[1, 6]]/rB, 4] <> " yr) vs " <> nf[periodH, 5]];

(* ================= 3. K 扫描（E3）：M3 与 M2（h = 0），c = 0.3 ================= *)
groupsWith[changes_Association] := nondimGroups[Join[p, changes]];
parsOf[gr_, hZero_: False] := {gr["c"], If[hZero, 0., gr["q"]], gr["alpha"], gr["delta"]};
nStar = p["m"]/(aB (p["e"] - p["m"] p["h"]));
ahB = aB p["h"];
kHth = (1 + 2 ahB nStar)/(ahB (1 - cB));
kTth = nStar/(1 - cB);
kList = Range[3000., 20000., 250.];
t0 = AbsoluteTime[];
scanK = Table[Module[{gr = groupsWith[<|"K" -> k|>], th3, th2, m3},
    th3 = attractorM3[parsOf[gr]]; th2 = attractorM3[parsOf[gr, True]];
    m3 = classifyRun[parsOf[gr], {gr["x0"], gr["y0"]}];
    <|"K" -> k, "gr" -> gr, "th3" -> th3, "th2" -> th2, "m3" -> m3|>], {k, kList}];
Print["K scan: ", Length[kList], " values, ", Round[AbsoluteTime[] - t0, 0.1], " s"];
nearK[k_] := Min[Abs[k - {kHth, kTth}]/{kHth, kTth}] < 0.02;
mismK = Select[scanK, ! nearK[#K] && ! consistentQ[#th3[[1]], #m3["class"]] &];
recordT08["M3 K scan: eigenvalue attractor = long-run integration", mismK === {},
  ToString[Count[scanK, a_ /; ! nearK[a["K"]]]] <> " points away from K_H and K_T (2%), " <> ToString[Length[mismK]] <> " mismatches"];
trK[k_?NumericQ] := Module[{gr = groupsWith[<|"K" -> k|>]}, Tr[jNum[parsOf[gr], coexM3[parsOf[gr]]]]];
kHnum = k /. FindRoot[trK[k] == 0, {k, 10500.}];
recordT08["Hopf in K: Re(lambda) = 0 at K_H = (1 + 2ahN*)/(ah(1 - c)) = 11111", Abs[kHnum/kHth - 1] < 1.*^-8,
  "K_H = " <> nf[kHnum, 7] <> " boar (theory " <> nf[kHth, 7] <> ")"];
recordT08["M3 N* = m/(a(e - mh)) = 2222 boar for every K in the stable-coexistence range",
  Max[Abs[#K #m3["xEnd"] - nStar] & /@ Select[scanK, #th3[[1]] === "coex-stable" && ! nearK[#K] &]] < 1.*^-2,
  "max |N(T) - N*| = " <> sci[Max[Abs[#K #m3["xEnd"] - nStar] & /@ Select[scanK, #th3[[1]] === "coex-stable" && ! nearK[#K] &]]] <> " boar"];
m2feasible = Select[scanK, #th2[[1]] === "coex-stable" || #th2[[1]] === "cycle" &];
recordT08["h = 0 (M2): no Hopf for any K (coexistence always stable)", FreeQ[#th2[[1]] & /@ scanK, "cycle"],
  "max Re(lambda) over feasible K = " <> nf[Max[Re[#th2[[3]]] & /@ m2feasible], 4] <> " (per tau)"];
kH0 = (1 + 2 ahB nStar)/ahB;
recordT08["c = 0: K_H = 7778 < 10000, consistent with the T07 limit cycle at c = 0", kH0 < kB, "K_H(c = 0) = " <> nf[kH0, 6]];
cycleKs = Select[scanK, #th3[[1]] === "cycle" &][[All, "K"]];
Print["K values with a limit cycle: ", Min[cycleKs], " to ", Max[cycleKs], "; parameter-table K range ", params["K", "range"],
  " -> share of that range above K_H: ", nf[(params["K", "range"][[2]] - kHth)/(params["K", "range"][[2]] - params["K", "range"][[1]]), 3]];

(* ================= 4. h 扫描：K = 10000，c = 0.3 ================= *)
nStarH[h_] := p["m"]/(aB (p["e"] - p["m"] h));
fH[h_] := aB h kB (1 - cB) - 1 - 2 aB h nStarH[h];          (* trace 的符号指标 *)
hLoss = h /. FindRoot[nStarH[h] == kB (1 - cB), {h, 0.04}];
hList = Range[0., 0.040, 0.0005];
scanH = Table[Module[{gr = groupsWith[<|"h" -> h|>], th},
    th = attractorM3[parsOf[gr]];
    <|"h" -> h, "th" -> th, "f" -> fH[h], "Nstar" -> nStarH[h]|>], {h, hList}];
fMax = NMaximize[{fH[h], 0 <= h <= 0.04}, h];
recordT08["h scan (K = 10000, c = 0.3): no Hopf, coexistence stable for all h < h_loss",
  FreeQ[#th[[1]] & /@ scanH, "cycle"] && fMax[[1]] < 0,
  "max f(h) = " <> nf[fMax[[1]], 4] <> " at h = " <> nf[h /. fMax[[2]], 4] <> "; max Re(lambda) = " <>
    nf[Max[Re[#th[[3]]] & /@ Select[scanH, #th[[1]] === "coex-stable" &]], 4] <> "; coexistence lost at h = " <> nf[hLoss, 5]];
hCheck = Table[Module[{gr = groupsWith[<|"h" -> h|>], m}, m = classifyRun[parsOf[gr], {gr["x0"], gr["y0"]}];
    {h, attractorM3[parsOf[gr]][[1]], m["class"]}], {h, {0., 0.01, 0.02, 0.03, 0.039}}];
recordT08["h scan spot checks by long integration", AllTrue[hCheck, consistentQ[#[[2]], #[[3]]] &], ToString[hCheck]];

(* ================= 5. 两参数图：(u, K) 与 (h, K) ================= *)
regionCode[th_] := Switch[th[[1]], "coex-stable", 1, "cycle", 2, "predator-free", 0, "extinct", 3];
uGrid = Range[0., 0.55, 0.005]; kGrid = Range[2000., 20000., 200.];
mapUK = Table[regionCode[attractorM3[parsOf[groupsWith[<|"u0" -> u, "K" -> k|>]]]], {k, kGrid}, {u, uGrid}];
kHofU[u_] := (1 + 2 ahB nStar)/(ahB (1 - u/rB));
kTofU[u_] := nStar/(1 - u/rB);
(* 曲线两侧的格点分类应与解析曲线一致 *)
badUK = Flatten[Table[Module[{u = uGrid[[j]], k = kGrid[[i]], code = mapUK[[i, j]], expect},
     expect = Which[u >= rB, 3, k <= kTofU[u], 0, k < kHofU[u], 1, True, 2];
     If[code =!= expect && Min[Abs[k - kTofU[u]], Abs[k - kHofU[u]]] > 200, {{u, k, code, expect}}, {}]],
    {i, Length[kGrid]}, {j, Length[uGrid]}], 2];
recordT08["(u, K) map: eigenvalue regions match the analytic Hopf and transcritical curves", badUK === {},
  ToString[Length[uGrid] Length[kGrid]] <> " grid points, " <> ToString[Length[badUK]] <> " disagreements away from the curves"];
hGrid = Range[0., 0.048, 0.0005];
cBase = cB;
kHofH[h_] := (1 + 2 aB h nStarH[h])/(aB h (1 - cBase));
kTofH[h_] := nStarH[h]/(1 - cBase);
mapHK = Table[regionCode[attractorM3[parsOf[groupsWith[<|"h" -> h, "K" -> k|>]]]], {k, kGrid}, {h, hGrid}];
badHK = Flatten[Table[Module[{h = hGrid[[j]], k = kGrid[[i]], code = mapHK[[i, j]], expect},
     expect = Which[k <= kTofH[h], 0, h == 0 || k < kHofH[h], 1, True, 2];
     If[code =!= expect && (h == 0 || Min[Abs[k - kTofH[h]], Abs[k - kHofH[h]]] > 200), {{h, k, code, expect}}, {}]],
    {i, Length[kGrid]}, {j, Length[hGrid]}], 2];
recordT08["(h, K) map at c = 0.3: eigenvalue regions match the analytic curves", badHK === {},
  ToString[Length[hGrid] Length[kGrid]] <> " grid points, " <> ToString[Length[badHK]] <> " disagreements away from the curves"];
(* 长时间积分抽查：Hopf 曲线两侧（u 方向），K = 10000 与 15000 *)
spotUK = Table[Module[{gr = groupsWith[<|"u0" -> pt[[1]], "K" -> pt[[2]]|>], th, m},
    th = attractorM3[parsOf[gr]]; m = classifyRun[parsOf[gr], {gr["x0"], gr["y0"]}];
    {pt, th[[1]], m["class"]}],
  {pt, {{0.08, 10000.}, {0.14, 10000.}, {0.20, 15000.}, {0.30, 15000.}, {0.15, 5000.}, {0.45, 10000.}}}];
recordT08["(u, K) spot checks by long integration", AllTrue[spotUK, consistentQ[#[[2]], #[[3]]] &], ToString[spotUK]];
uHatK[k_] := rB (1 - (1 + 2 ahB nStar)/(ahB k));
Print["Hopf control rate u_H(K): K = 7000 -> ", nf[uHatK[7000.], 3], ", 10000 -> ", nf[uHatK[10000.], 3],
  ", 15000 -> ", nf[uHatK[15000.], 3], ", 20000 -> ", nf[uHatK[20000.], 3], " /yr (cycle when u < u_H)"];

(* ================= 6. 图 ================= *)
colM1 = GrayLevel[0.35]; colM2 = RGBColor[0.15, 0.45, 0.75]; colM3 = RGBColor[0.85, 0.35, 0.1];
styleSolid[col_] := Directive[col, Thickness[0.005]];
styleDash[col_] := Directive[col, Thickness[0.004], Dashing[{0.012, 0.008}]];
uMax = 0.6;
transLines[yr_] := {
  {colM3, Dotted, Line[{{cH rB, yr[[1]]}, {cH rB, yr[[2]]}}], Line[{{cT3 rB, yr[[1]]}, {cT3 rB, yr[[2]]}}]},
  {colM2, Dotted, Line[{{cT2 rB, yr[[1]]}, {cT2 rB, yr[[2]]}}]},
  {colM1, Dotted, Line[{{rB, yr[[1]]}, {rB, yr[[2]]}}]},
  {Black, PointSize[0.014], Point[{p["u0"], yr[[1]] + 0.0 (yr[[2]] - yr[[1]])}]}};
uOf[row_] := row["u"];
(* 组合图时每个子图都用 PlotRange -> All：ListLinePlot 默认的 Automatic 范围会把远离主体的线段裁掉 *)
llp[data_, opts___] := ListLinePlot[data, PlotRange -> All, opts];
sub[a_, b_] := Subscript[a, b];
noLabelTicks[lo_, hi_, step_] := Table[{t, ""}, {t, lo, hi, step}];
(* (a) 野猪：平衡分支 + M3 极限环包络
   无天敌分支 N = K(1 - u/r) 与 M1 的平衡完全相同，只画一条灰线；M2、M3 的共存分支在跨临界点（彩色圆点）与它相接。
   灰线对 M1 始终稳定；对 M2 只在 u > u_T2、对 M3 只在 u > u_T3 时稳定（左侧为鞍点）。 *)
m1Line = {{0, kB}, {rB, 0}, {uMax, 0}};
m2Coex = {{0, kB deB/alB}, {cT2 rB, kB deB/alB}};
m3CoexStable = {{cH rB, kB xsB}, {cT3 rB, kB xsB}};
m3CoexUnst = {{0, kB xsB}, {cH rB, kB xsB}};
cycRows = Select[scanC, #th3[[1]] === "cycle" &];
envN = {{uOf[#], kB #m3["xMin"]} & /@ cycRows, {uOf[#], kB #m3["xMax"]} & /@ cycRows};
envP = {{uOf[#], psB #m3["yMin"]} & /@ cycRows, {uOf[#], psB #m3["yMax"]} & /@ cycRows};
yrN = {0, 11000};
uLabel[u_, str_, col_, y_] := Text[Style[str, 9, col], {u + 0.004, y}, {-1, 0}];
labelsN = {
  uLabel[cH rB, Column[{Row[{sub["u", "H"], " = 0.111"}], "Hopf (M3)"}, Spacings -> 0], colM3, 9800], uLabel[cT3 rB, "0.389\npredator\nloss (M3)", colM3, 9300],
  uLabel[cT2 rB, "0.433\npredator\nloss (M2)", colM2, 6600], uLabel[rB, "u = r\nboar\nextinct", colM1, 4500],
  Text[Style[Row[{"current ", Subscript["u", "0"], " = 0.15"}], 9], {p["u0"], 300}, {-1.1, 0}],
  Text[Style["predator-free equilibrium N = K(1 \[Minus] u/r)\n(the M1 equilibrium; for M2/M3 a saddle\nleft of the coloured dot)", 9, colM1], {0.212, kB (1 - 0.212/rB) + 300}, {-1, -1}],
  {colM2, PointSize[0.016], Point[{cT2 rB, kB (1 - cT2)}]}, {colM3, PointSize[0.016], Point[{cT3 rB, kB (1 - cT3)}]}};
panelN = Show[
  llp[envN, PlotStyle -> {Directive[colM3, Thickness[0.003]], Directive[colM3, Thickness[0.003]]},
    Filling -> {1 -> {2}}, FillingStyle -> Directive[Opacity[0.15], colM3]],
  llp[{m1Line, m2Coex, m3CoexStable}, PlotStyle -> {styleSolid[colM1], styleSolid[colM2], styleSolid[colM3]}],
  llp[{m3CoexUnst}, PlotStyle -> {styleDash[colM3]}],
  PlotRange -> {{0, uMax}, yrN}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {None, "wild boar N (head)"}, Epilog -> Join[transLines[yrN], labelsN],
  FrameTicks -> {{Automatic, Automatic}, {noLabelTicks[0, uMax, 0.1], Automatic}},
  ImagePadding -> {{70, 15}, {8, 30}}, ImageSize -> 700, AspectRatio -> 0.42,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  PlotLabel -> Style["T08 \[CenterDot] E1 control scan: long-run state of M1, M2, M3 against the control rate u", 13]];
m2P = Table[{c rB, psB (1 - c - deB/alB)}, {c, 0, cT2, cT2/50}];
m3Pst = Table[{c rB, psB (1 - c - xsB) (1 + qB xsB)}, {c, cH, cT3, (cT3 - cH)/50}];
m3Pun = Table[{c rB, psB (1 - c - xsB) (1 + qB xsB)}, {c, 0, cH, cH/30}];
yrP = {0, 90};
panelP = Show[
  llp[envP, PlotStyle -> {Directive[colM3, Thickness[0.003]], Directive[colM3, Thickness[0.003]]},
    Filling -> {1 -> {2}}, FillingStyle -> Directive[Opacity[0.15], colM3]],
  llp[{{{cT3 rB, 0}, {uMax, 0}}, m2P, m3Pst},
    PlotStyle -> {styleSolid[colM1], styleSolid[colM2], styleSolid[colM3]}],
  llp[{m3Pun}, PlotStyle -> {styleDash[colM3]}],
  PlotRange -> {{0, uMax}, yrP}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {None, "predator P (leopards)"}, Epilog -> transLines[yrP],
  FrameTicks -> {{Automatic, Automatic}, {noLabelTicks[0, uMax, 0.1], Automatic}},
  ImagePadding -> {{70, 15}, {8, 8}}, ImageSize -> 700, AspectRatio -> 0.3,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12}];
(* 在转变点上 Re λ = 0（例如 c = 1 处 x = 0 的特征值），衰减时间无定义，不画 *)
decay[row_, key_] := Module[{th = row[key]}, If[th[[1]] === "cycle" || Abs[Re[th[[3]]]] < 1.*^-9, Missing[], 1/(-Re[th[[3]]])/rB]];
decM1 = Table[{c rB, 1/Abs[1 - c]/rB}, {c, Select[cList, Abs[# - 1] > 0.004 &]}];
decM2 = Select[{uOf[#], decay[#, "th2"]} & /@ scanC, NumericQ[#[[2]]] &];
decM3 = Select[{uOf[#], decay[#, "th3"]} & /@ scanC, NumericQ[#[[2]]] &];
yrD = {1, 3000};
panelD = Show[
  ListLogPlot[{decM1, decM2, decM3}, Joined -> True, PlotRange -> All,
    PlotStyle -> {styleSolid[colM1], styleSolid[colM2], styleSolid[colM3]}],
  PlotRange -> {{0, uMax}, Log[yrD]}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {"control rate u (1/yr)   [c = u/r, r = 0.5 /yr]", "decay time 1/|Re \[Lambda]| (yr)"},
  Epilog -> {transLines[Log[yrD]], {GrayLevel[0.3], Dashed, Line[{{0, Log[p["T"]]}, {uMax, Log[p["T"]]}}]},
    Text[Style["30-yr evaluation window", 10, GrayLevel[0.3]], {0.005, Log[p["T"]]}, {-1, -1.2}],
    Text[Style["M3 limit cycle\n(no decay)", 10, colM3], {cH rB/2, Log[400]}],
    Text[Style["slow near every transition\n(critical slowing down)", 10, GrayLevel[0.3]], {0.47, Log[1200]}]},
  ImagePadding -> {{70, 15}, {45, 8}}, ImageSize -> 700, AspectRatio -> 0.3,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12}];
figControl = Legended[Column[{panelN, panelP, panelD}, Spacings -> 0],
  Placed[Row[{LineLegend[{styleSolid[colM1], styleSolid[colM2], styleSolid[colM3]}, {"M1 (no predator)", "M2 (linear predation)", "M3 (Holling II)"}, LegendLayout -> "Row"],
     Spacer[20], LineLegend[{Directive[Black, Thickness[0.005]], Directive[Black, Dashing[{0.012, 0.008}]]}, {"stable", "unstable"}, LegendLayout -> "Row"],
     Spacer[20], SwatchLegend[{Directive[Opacity[0.25], colM3]}, {"M3 limit-cycle range (min\[Dash]max)"}]}], Below]];

(* K 扫描图 *)
kCyc = Select[scanK, #th3[[1]] === "cycle" &];
envK = {{#K, #K #m3["xMin"]} & /@ kCyc, {#K, #K #m3["xMax"]} & /@ kCyc};
kRange = params["K", "range"];
yrKN = {0, 16000};
bandK[yr_] := {Opacity[0.12], GrayLevel[0.4], Rectangle[{kRange[[1]], yr[[1]]}, {kRange[[2]], yr[[2]]}]};
kLines[yr_] := {{colM3, Dotted, Line[{{kHth, yr[[1]]}, {kHth, yr[[2]]}}], Line[{{kTth, yr[[1]]}, {kTth, yr[[2]]}}]},
  {Black, Dashed, Line[{{kB, yr[[1]]}, {kB, yr[[2]]}}]}};
panelKN = Show[
  llp[envK, PlotStyle -> {Directive[colM3, Thickness[0.003]], Directive[colM3, Thickness[0.003]]},
    Filling -> {1 -> {2}}, FillingStyle -> Directive[Opacity[0.15], colM3]],
  llp[{{{kTth, nStar}, {kHth, nStar}}, {{1905., 1333.33}, {20000, 1333.33}}, {{3000, 3000 (1 - cB)}, {kTth, kTth (1 - cB)}}},
    PlotStyle -> {styleSolid[colM3], styleSolid[colM2], styleSolid[colM1]}],
  llp[{{{kHth, nStar}, {20000, nStar}}}, PlotStyle -> {styleDash[colM3]}],
  PlotRange -> {{3000, 20000}, yrKN}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {None, "wild boar N (head)"}, Prolog -> bandK[yrKN],
  FrameTicks -> {{Automatic, Automatic}, {noLabelTicks[5000, 20000, 5000], Automatic}},
  Epilog -> {kLines[yrKN], Text[Style[Column[{Row[{sub["K", "H"], " = 11 111"}], "Hopf"}, Spacings -> 0], 10, colM3], {kHth, 14500}, {-1.1, 0}],
    Text[Style["baseline\nK = 10 000", 10], {kB, 14500}, {1.1, 0}],
    Text[Style["parameter-table K range", 10, GrayLevel[0.35]], {19800, 15300}, {1, 0}],
    Text[Style[Row[{sub["K", "T"], " = 3175: predator persists to the right"}], 9, colM3], {kTth, 700}, {-1.05, 0}]},
  ImagePadding -> {{70, 15}, {8, 30}}, ImageSize -> 700, AspectRatio -> 0.4,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  PlotLabel -> Style["T08 \[CenterDot] E3 enrichment scan (u = 0.15 /yr): Hopf bifurcation in K with saturating predation", 13]];
reK3 = Select[{#K, rB Re[#th3[[3]]]} & /@ scanK, #[[1]] >= kTth &];
reK2 = {#K, rB Re[#th2[[3]]]} & /@ m2feasible;
yrKR = {-0.08, 0.03};
panelKR = Show[
  llp[{reK3, reK2}, PlotStyle -> {styleSolid[colM3], styleSolid[colM2]}],
  PlotRange -> {{3000, 20000}, yrKR}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {"carrying capacity K (head)", "Re \[Lambda] of coexistence (1/yr)"},
  GridLines -> {None, {0}}, GridLinesStyle -> Directive[GrayLevel[0.4]], Prolog -> bandK[yrKR], Epilog -> kLines[yrKR],
  ImagePadding -> {{70, 15}, {45, 8}}, ImageSize -> 700, AspectRatio -> 0.3,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12}];
figK = Legended[Column[{panelKN, panelKR}, Spacings -> 0],
  Placed[Row[{LineLegend[{styleSolid[colM1], styleSolid[colM2], styleSolid[colM3]}, {Row[{"no predator (K < ", sub["K", "T"], ", M3)"}], "M2: h = 0", "M3: h = 0.02"}, LegendLayout -> "Row"],
     Spacer[20], LineLegend[{Directive[Black, Thickness[0.005]], Directive[Black, Dashing[{0.012, 0.008}]]}, {"stable", "unstable"}, LegendLayout -> "Row"],
     Spacer[20], SwatchLegend[{Directive[Opacity[0.25], colM3]}, {"M3 limit-cycle range"}]}], Below]];

(* 两参数图 *)
regionColors = {0 -> RGBColor[0.85, 0.85, 0.85], 1 -> RGBColor[0.70, 0.85, 0.95], 2 -> RGBColor[0.98, 0.78, 0.65], 3 -> RGBColor[0.6, 0.6, 0.6]};
(* Raster 的第 1 行画在底部，正好对应 kGrid 从小到大；格点画成以格点为中心的小方块 *)
mapPlot[map_, xs_, ys_, curves_, extra_, xlab_, title_] := Module[{dx = xs[[2]] - xs[[1]], dy = ys[[2]] - ys[[1]]},
  Show[Graphics[Raster[Map[List @@ (# /. regionColors) &, map, {2}],
      {{First[xs] - dx/2, First[ys] - dy/2}, {Last[xs] + dx/2, Last[ys] + dy/2}}]],
    curves, PlotRange -> {{First[xs] - dx/2, Last[xs] + dx/2}, {First[ys] - dy/2, Last[ys] + dy/2}}, PlotRangePadding -> None,
    Frame -> True, Axes -> False, AspectRatio -> 0.8, Epilog -> extra, PlotRangeClipping -> True, FrameLabel -> {xlab, "carrying capacity K (head)"},
    PlotLabel -> Style[title, 12], ImageSize -> 400, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 11}]];
uk = mapPlot[mapUK, uGrid, kGrid,
  {Plot[kHofU[u], {u, 0, 0.49}, PlotStyle -> Directive[colM3, Thickness[0.006]]],
   Plot[kTofU[u], {u, 0, 0.49}, PlotStyle -> Directive[Black, Thickness[0.005], Dashed]]},
  {{EdgeForm[Black], White, Disk[{p["u0"], kB}, {0.006, 220}]}, Text[Style["baseline", 10], {p["u0"] + 0.012, kB}, {-1, 0}],
   {GrayLevel[0.2], Dashed, Line[{{0, kRange[[1]]}, {0.55, kRange[[1]]}}]},
   Text[Style[Row[{"Hopf curve ", sub["K", "H"], "(u)"}], 10, colM3], {0.255, 13000}, {-1, 0}],
   Text[Style["limit cycle", 11], {0.04, 16000}, {-1, 0}], Text[Style["stable coexistence", 11], {0.2, 5200}],
   Text[Style["no predator", 11], {0.4, 3000}], Text[Style["boar\nextinct", 10, White], {0.525, 10000}]},
  "control rate u (1/yr)", "(a) M3 attractor in (u, K), h = 0.02"];
hk = mapPlot[mapHK, hGrid, kGrid,
  {Plot[kHofH[h], {h, 0.002, 0.0479}, PlotStyle -> Directive[colM3, Thickness[0.006]], PlotRange -> All],
   Plot[kTofH[h], {h, 0, 0.0479}, PlotStyle -> Directive[Black, Thickness[0.005], Dashed], PlotRange -> All]},
  {{EdgeForm[Black], White, Disk[{p["h"], kB}, {0.0005, 220}]}, Text[Style["baseline", 10], {p["h"] + 0.001, kB}, {-1, 0}],
   {GrayLevel[0.2], Dashed, Line[{{0, kRange[[1]]}, {0.048, kRange[[1]]}}]},
   Text[Style["limit cycle", 11], {0.022, 17000}], Text[Style["stable coexistence", 11], {0.006, 5000}, {-1, 0}],
   Text[Style["no predator", 11], {0.043, 3000}]},
  "handling time h (leopard\[CenterDot]yr/boar)", "(b) M3 attractor in (h, K), u = 0.15 /yr"];
figMaps = Legended[Labeled[GraphicsRow[{uk, hk}, Spacings -> 20, ImageSize -> 860],
    Style["T08 \[CenterDot] two-parameter stability maps (colour: eigenvalues on a grid; lines: analytic curves)", 13, FontFamily -> "Helvetica"], Top],
  Placed[Row[{SwatchLegend[Values[regionColors][[{2, 3, 1, 4}]], {"stable coexistence", "limit cycle", "predator cannot persist", "boar extinct (u \[GreaterEqual] r)"}, LegendLayout -> "Row"],
     Spacer[15], LineLegend[{Directive[colM3, Thickness[0.006]], Directive[Black, Dashed], Directive[GrayLevel[0.2], Dashed]}, {"Hopf curve", "transcritical (predator loss)", "lower end of table K range"}, LegendLayout -> "Row"]}], Below]];

(* Hopf 振幅图 *)
figHopf = Show[
  ListLogLogPlot[Transpose[{dcList, ampIn}], PlotStyle -> Directive[colM3, PointSize[0.025]]],
  LogLogPlot[Exp[fitSmall["BestFitParameters"][[1]]] d^0.5, {d, 0.003, 0.08}, PlotStyle -> Directive[GrayLevel[0.3], Dashed]],
  Frame -> True, Axes -> False, FrameLabel -> {Row[{"distance below the Hopf point  ", sub["c", "H"], " \[Minus] c"}], Row[{"cycle amplitude  ", sub["x", "max"], " \[Minus] ", sub["x", "min"]}]},
  PlotLabel -> Style[Row[{"T08 \[CenterDot] M3 near the Hopf point: amplitude \[Proportional] ", Superscript[Row[{"(", sub["c", "H"], " \[Minus] c)"}], "1/2"], " (supercritical)"}], 12],
  Epilog -> Text[Style["slope fitted on 3 smallest: " <> nf[slopeSmall, 3] <> "\nreference line: slope 1/2", 10], Scaled[{0.05, 0.9}], {-1, 1}],
  ImageSize -> 460, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 11}];

exportFig["T08_control_scan_M1_M2_M3", figControl];
exportFig["T08_M3_K_scan_hopf", figK];
exportFig["T08_stability_maps", figMaps];
exportFig["T08_hopf_amplitude", figHopf];

(* ================= 7. 数值结果 ================= *)
exportCSV["T08_checks", {"check", "result", "detail"}, checksT08];
exportCSV["T08_control_scan", {"c", "u_per_yr", "M3_theory", "M3_ReLambda", "M3_measured", "M3_N_min", "M3_N_max", "M3_P_min", "M3_P_max",
    "M2_theory", "M2_ReLambda", "M2_measured", "M2_N_end", "M2_P_end"},
  {#c, #u, #th3[[1]], Re[#th3[[3]]], #m3["class"], kB #m3["xMin"], kB #m3["xMax"], psB #m3["yMin"], psB #m3["yMax"],
     #th2[[1]], Re[#th2[[3]]], #m2["class"], kB #m2["xEnd"], psB #m2["yEnd"]} & /@ scanC];
exportCSV["T08_K_scan", {"K", "q", "alpha", "M3_theory", "M3_ReLambda_per_yr", "M3_measured", "N_min", "N_max", "M2_theory", "M2_ReLambda_per_yr"},
  {#K, #gr["q"], #gr["alpha"], #th3[[1]], rB Re[#th3[[3]]], #m3["class"], #K #m3["xMin"], #K #m3["xMax"], #th2[[1]], rB Re[#th2[[3]]]} & /@ scanK];
exportCSV["T08_h_scan", {"h", "theory", "ReLambda_per_tau", "f_trace_indicator", "Nstar"}, {#h, #th[[1]], Re[#th[[3]]], #f, #Nstar} & /@ scanH];
exportCSV["T08_hopf_amplitude", {"cH_minus_c", "c", "class_inside", "amp_inside", "amp_outside", "period_tau"}, hopfRows];
exportCSV["T08_map_uK", Prepend[uGrid, "K \\ u"], MapThread[Prepend, {mapUK, kGrid}]];
exportCSV["T08_map_hK", Prepend[hGrid, "K \\ h"], MapThread[Prepend, {mapHK, kGrid}]];
Print["T08: ", Count[checksT08[[All, 2]], "PASS"], "/", Length[checksT08], " checks pass."];
