(* ::Package:: *)
(* src/experiments/T11b_M5.wl — M5 离散年繁殖（支线，思想实验）：不动点稳定条件、倍周期点、
   Feigenbaum 图、Lyapunov 指数、离混沌边界多远（T11b / E6）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T11b_M5.wl
   预测写在 docs/progress.md（2026-12-07 · T11b）。
   定位：数学思想实验，不是对河南野猪的预测（design.md v1.3 M5 节）。
   模型：x_{n+1} = x + rho x (1 - x) - cd x = mu x - rho x^2，mu = 1 + rho - cd；z = (rho/mu) x 时为 logistic map。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[];
x0M5 = p["N0"]/p["K"];                         (* 0.7：与主线相同的初始状态 *)
kM5 = p["K"];
{muLo, muHi} = scanParams["M5_muRange"];
nTrans = numerics["M5_nTrans"]; nLyap = numerics["M5_nLyap"];
nTransFine = numerics["M5_nTransFine"]; nPlot = numerics["M5_nPlot"];
perTol = numerics["M5_periodTol"]; nFixed = numerics["M5_nFixedTest"];

checksM5 = {};
recordM5[name_, ok_, detail_] := (AppendTo[checksM5, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);

(* 文献常数（只用于对照，不参与计算）：logistic map 倍周期点（常见 6 位小数表值）、累积点、Feigenbaum delta *)
muLit = <|1 -> 3., 2 -> 1. + Sqrt[6.], 3 -> 3.544090, 4 -> 3.564407, 5 -> 3.568759|>;
muInfLit = 3.5699456718695445;
deltaLit = 4.669201609102990;

(* ================= 1. 符号检查 ================= *)
Clear[xs, rs, cds, mus, cs, dts];
fx = mapM5Nondim[xs, rs, cds];
muSym = 1 + rs - cds;
xStarM5 = 1 - cds/rs;
recordM5["x_star = 1 - cd/rho is a fixed point", Simplify[(fx /. xs -> xStarM5) - xStarM5] === 0, "f(x_star) - x_star = 0"];
recordM5["f'(x_star) = 1 - rho + cd = 2 - mu", Simplify[(D[fx, xs] /. xs -> xStarM5) - (2 - muSym)] === 0,
  "so x_star stable <=> |1 - rho + cd| < 1 <=> 1 < mu < 3"];
recordM5["f'(0) = mu", Simplify[(D[fx, xs] /. xs -> 0) - muSym] === 0, "x = 0 stable <=> mu < 1"];
recordM5["conjugacy z = (rho/mu) x gives z' = mu z (1 - z)",
  Simplify[(rs/muSym) fx - logisticMap[(rs/muSym) xs, muSym]] === 0, "M5 is the logistic map in disguise"];
recordM5["orbit stays in [0, mu/rho] <=> mu <= 4",
  Resolve[ForAll[{mus, rs}, mus > 0 && rs > 0, Equivalent[mus^2/(4 rs) <= mus/rs, mus <= 4]], Reals],
  "max f = mu^2/(4 rho) at x = mu/(2 rho)"];
recordM5["Euler on M1 with step dtau = M5 with rho = dtau, cd = c dtau",
  Simplify[eulerStep[rhsM1Nondim[#, cs] &, xs, dts] - mapM5Nondim[xs, dts, cs dts]] === 0,
  "same algebra, different meaning (numerical artefact vs model)"];

(* ================= 2. 编译的迭代工具 ================= *)
(* 只在 mu <= 4 的范围内使用（轨道有界）。 *)
m5IterC = Compile[{{x0, _Real}, {rho, _Real}, {cd, _Real}, {n, _Integer}},
  Module[{x = x0}, Do[x = x + rho x (1. - x) - cd x, {n}]; x]];
m5TailC = Compile[{{x0, _Real}, {rho, _Real}, {cd, _Real}, {nT, _Integer}, {nK, _Integer}},
  Module[{x = x0, out = Table[0., {nK}]},
    Do[x = x + rho x (1. - x) - cd x, {nT}];
    Do[x = x + rho x (1. - x) - cd x; out[[i]] = x, {i, nK}]; out]];
(* Lyapunov 指数 = 轨道上 ln|f'(x)| 的平均。f'(x) = mu - 2 rho x。
   Log 的参数设下限 1e-300：只为避免轨道恰好落在超稳定点（f' = 0，如 mu = 2 时 x = 1）时出现 Log[0]；
   这时真实 lambda_L = -infinity，下限只把它变成一个很大的负数，不影响其他格点。 *)
m5LyapC = Compile[{{x0, _Real}, {rho, _Real}, {cd, _Real}, {nT, _Integer}, {n, _Integer}},
  Module[{x = x0, s = 0., mu = 1. + rho - cd},
    Do[x = x + rho x (1. - x) - cd x, {nT}];
    Do[s += Log[Max[Abs[mu - 2. rho x], 1.*^-300]]; x = x + rho x (1. - x) - cd x, {n}];
    s/n]];
(* 周期：尾段中最小的 p 使 |x_{n+p} - x_n| < tol 对所有 n 成立；64 以内找不到记为 Infinity（非周期或周期 > 64） *)
periodOf[tail_List, tol_] := SelectFirst[Range[64], Max[Abs[Drop[tail, #] - Drop[tail, -#]]] < tol &, Infinity];

(* c_d = 0 时 rho = mu - 1，固定点 x_star = 1（即 N = K） *)
rhoOfMu[mu_] := mu - 1.;

(* ================= 3. 不动点稳定条件：随机 (rho, cd) 检验 ================= *)
SeedRandom[numerics["seed"]];
fpSamples = Select[Transpose[{RandomReal[{0.01, 3.2}, 600], RandomReal[{0., 1.}, 600]}],
  muM5 @@ # <= 4. &];
fpRows = Table[Module[{rho = s[[1]], cd = s[[2]], mu, xst, xn, xn1, pred, obs, near},
    mu = muM5[rho, cd]; xst = 1 - cd/rho;
    xn = m5IterC[x0M5, rho, cd, nFixed]; xn1 = mapM5Nondim[xn, rho, cd];
    pred = rho > cd && Abs[1 - rho + cd] < 1;
    obs = xst > 0 && Abs[xn - xst] < 1.*^-9 && Abs[xn1 - xn] < 1.*^-9;
    near = Abs[Abs[1 - rho + cd] - 1] < 0.005;
    {rho, cd, mu, pred, obs, near}], {s, fpSamples}];
fpFar = Select[fpRows, ! #[[6]] &];
fpMismatch = Select[fpFar, #[[4]] =!= #[[5]] &];
recordM5["fixed-point stability |1 - rho + cd| < 1 matches iteration",
  fpMismatch === {},
  ToString[Length[fpFar]] <> " samples away from the boundary, " <> ToString[Length[fpMismatch]] <>
    " mismatches; " <> ToString[Count[fpFar, {__, True, _, _}]] <> " predicted stable; " <>
    ToString[Length[fpRows] - Length[fpFar]] <> " near-boundary samples listed separately"];
nearRows = Select[fpRows, #[[6]] &];
Print["  near-boundary samples (pred, obs): ", {#[[3]], #[[4]], #[[5]]} & /@ nearRows];

(* ================= 4. 倍周期点：细扫描 + FindRoot 精确求解 ================= *)
{fLo, fHi} = scanParams["M5_fineRange"]; fStep = scanParams["M5_fineStep"];
fineMus = Range[fLo, fHi, fStep];
t0 = AbsoluteTime[];
finePeriods = Table[periodOf[m5TailC[x0M5, rhoOfMu[mu], 0., nTransFine, 256], perTol], {mu, fineMus}];
Print["fine scan: ", Length[fineMus], " values of mu, ", Round[AbsoluteTime[] - t0, 0.1], " s"];
(* 第 k 个转变：周期第一次 >= 2^k 的格点 *)
muScan = Association[Table[k -> Module[{i = FirstPosition[finePeriods, pp_ /; pp >= 2^k, {None}][[1]]},
    If[i === None, Missing[], fineMus[[i]]]], {k, 1, 5}]];
Print["scan transitions: ", muScan];

(* FindRoot：周期 2^(k-1) 轨道的乘子 = -1。在 z 变量（logistic map）中求解，WorkingPrecision 30。 *)
iterDeriv[z0_?NumericQ, mu_?NumericQ, n_Integer] := Module[{z = z0, d = 1},
  Do[d = d mu (1 - 2 z); z = mu z (1 - z), {n}]; {z, d}];
(* 拆成两个只接受数值的函数：否则 FindRoot 先做符号求值时，iterDeriv[zz, mm, n][[1]] 会被 Part 取成 zz *)
gZ[z0_?NumericQ, mu_?NumericQ, n_Integer] := iterDeriv[z0, mu, n][[1]] - z0;
gD[z0_?NumericQ, mu_?NumericQ, n_Integer] := iterDeriv[z0, mu, n][[2]] + 1;
refineBif[k_] := Module[{n = 2^(k - 1), muG, tail, zG, sol},
  muG = muScan[k] - fStep;                                    (* 转变前一格：周期 2^(k-1) 轨道仍吸引 *)
  tail = m5TailC[x0M5, rhoOfMu[muG], 0., nTransFine, n];
  zG = (rhoOfMu[muG]/muG) Last[tail];                         (* x -> z *)
  sol = FindRoot[{gZ[zz, mm, n] == 0, gD[zz, mm, n] == 0},
    {{zz, SetPrecision[zG, 30]}, {mm, SetPrecision[muScan[k], 30]}}, WorkingPrecision -> 30];
  mm /. sol];
muRef = Association[Table[k -> refineBif[k], {k, 1, 5}]];
bifRows = Table[{k, 2^(k - 1), 2^k, muScan[k], N[muRef[k], 12], muLit[k],
    muScan[k] - muLit[k], N[muRef[k] - muLit[k]]}, {k, 1, 5}];
Print["bifurcations {k, from, to, scan, FindRoot, literature, scan-lit, FindRoot-lit}:"];
Print /@ bifRows;
recordM5["mu_1 = 3 (FindRoot)", Abs[muRef[1] - 3] < 1.*^-20, "error " <> sci[N[muRef[1] - 3]]];
recordM5["mu_2 = 1 + sqrt(6) (FindRoot)", Abs[muRef[2] - (1 + Sqrt[6])] < 1.*^-20,
  "error " <> sci[N[muRef[2] - (1 + Sqrt[6])]]];
recordM5["mu_3, mu_4, mu_5 match 6-d.p. literature values", Max[Abs[N[{muRef[3], muRef[4], muRef[5]}] - {muLit[3], muLit[4], muLit[5]}]] < 1.*^-6,
  "max |FindRoot - lit| = " <> sci[Max[Abs[N[{muRef[3], muRef[4], muRef[5]}] - {muLit[3], muLit[4], muLit[5]}]]]];
scanErr = Max[Abs[bifRows[[All, 7]]]];
recordM5["scan transitions within 1e-3 of exact values", scanErr <= 1.*^-3,
  "max |scan - exact| = " <> sci[scanErr] <> "; signs " <> ToString[Sign /@ Chop[N[bifRows[[All, 4]] - (muRef /@ Range[5])], 1.*^-12]]];
deltaEst = Table[(muRef[k] - muRef[k - 1])/(muRef[k + 1] - muRef[k]), {k, 2, 4}];
muInfEst = muRef[5] + (muRef[5] - muRef[4])/(Last[deltaEst] - 1);
Print["Feigenbaum delta estimates: ", N[deltaEst, 8], "  (literature ", deltaLit, ")"];
Print["mu_inf extrapolated: ", N[muInfEst, 10], "  (literature ", muInfLit, ", diff ", N[muInfEst - muInfLit, 3], ")"];
recordM5["delta ratios approach 4.6692", Abs[Last[deltaEst] - deltaLit] < Abs[First[deltaEst] - deltaLit],
  "ratios " <> ToString[N[deltaEst, 6]]];

(* ================= 5. Lyapunov 指数 lambda_L(mu) ================= *)
muStep = scanParams["M5_muStep"];
gridMus = Range[muLo, muHi, muStep];
t0 = AbsoluteTime[];
lyap = Table[m5LyapC[x0M5, rhoOfMu[mu], 0., nTrans, nLyap], {mu, gridMus}];
gridPeriods = Table[periodOf[m5TailC[x0M5, rhoOfMu[mu], 0., nTrans, 256], perTol], {mu, gridMus}];
Print["Lyapunov grid: ", Length[gridMus], " values, ", Round[AbsoluteTime[] - t0, 0.1], " s"];

lyapFP[mu_] := Log[Abs[2 - mu]];
lyapP2[mu_] := Log[Abs[4 + 2 mu - mu^2]]/2;
selFP = Select[Transpose[{gridMus, lyap}], 1.01 <= #[[1]] <= 2.99 && Abs[#[[1]] - 2] >= 0.02 &];
errFP = Max[Abs[selFP[[All, 2]] - lyapFP /@ selFP[[All, 1]]]];
selP2 = Select[Transpose[{gridMus, lyap}], 3.01 <= #[[1]] <= 3.44 &];
errP2 = Max[Abs[selP2[[All, 2]] - lyapP2 /@ selP2[[All, 1]]]];
lyap4 = Last[lyap];
recordM5["lambda_L = ln|2 - mu| on the fixed-point branch", errFP < 1.*^-3, "max error " <> sci[errFP]];
recordM5["lambda_L = (1/2) ln|4 + 2mu - mu^2| on the period-2 branch", errP2 < 1.*^-3, "max error " <> sci[errP2]];
recordM5["lambda_L(4) = ln 2", Abs[lyap4 - Log[2.]] < 1.*^-2,
  "numerical " <> nf[lyap4, 6] <> " vs " <> nf[Log[2.], 6] <> ", error " <> sci[lyap4 - Log[2.]]];
(* 从 1.01 起：mu = 1 时 rho = 0，映射是恒等映射，lambda_L 恰为 0，没有信息量 *)
belowInf = Select[Transpose[{gridMus, lyap}], 1.01 <= #[[1]] < muInfLit - 0.001 &];
maxBelow = MaximalBy[belowInf, Last][[1]];
recordM5["lambda_L <= 0 below mu_inf (no chaos before the accumulation point)", maxBelow[[2]] <= 1.*^-3,
  "max lambda_L = " <> nf[maxBelow[[2]], 3] <> " at mu = " <> nf[maxBelow[[1]], 5]];
firstPos = SelectFirst[Transpose[{gridMus, lyap}], #[[1]] > 3.5 && #[[2]] > 0 &];
recordM5["first grid mu with lambda_L > 0 is just above mu_inf", firstPos[[1]] >= muInfLit && firstPos[[1]] - muInfLit < 0.01,
  "mu = " <> nf[firstPos[[1]], 5] <> ", lambda_L = " <> nf[firstPos[[2]], 3]];
aboveInf = Select[Transpose[{gridMus, lyap}], #[[1]] > muInfLit &];
fracPos = N[Count[aboveInf[[All, 2]], l_ /; l > 0]/Length[aboveInf]];
Print["fraction of grid in (mu_inf, 4] with lambda_L > 0: ", nf[fracPos, 3]];
mu3w = 3.835; l3w = m5LyapC[x0M5, rhoOfMu[mu3w], 0., nTrans, nLyap];
p3w = periodOf[m5TailC[x0M5, rhoOfMu[mu3w], 0., nTrans, 256], perTol];
recordM5["period-3 window (starts at 1 + sqrt 8 = 3.8284): lambda_L < 0", l3w < 0 && p3w == 3,
  "mu = 3.835: period " <> ToString[p3w] <> ", lambda_L = " <> nf[l3w, 3]];

(* ================= 6. mu > 4：模型失效（不裁剪） ================= *)
muB = scanParams["M5_muBreak"];
(* 变负后按 -rho x^2 发散；|x| 超过 1e6 即停止迭代，避免浮点溢出 *)
orbB = NestWhileList[mapM5Nondim[#, rhoOfMu[muB], 0.] &, x0M5, Abs[#] < 1.*^6 &, 1, 200];
negIdx = FirstPosition[orbB, v_ /; v < 0, {None}][[1]];
recordM5["mu = 4.05: orbit becomes negative (model breakdown)", negIdx =!= None,
  If[negIdx === None, "stayed positive for 200 years",
    "first negative at year " <> ToString[negIdx - 1] <> ", x = " <> nf[orbB[[negIdx]], 4] <>
      "; 3 years later x = " <> nf[orbB[[Min[negIdx + 3, Length[orbB]]]], 4]]];

(* ================= 7. Euler 对应：数值逐步比较 ================= *)
eulerOrbit[c_, dt_, n_] := NestList[eulerStep[rhsM1Nondim[#, c] &, #, dt] &, x0M5, n];
m5Orbit[rho_, cd_, n_] := NestList[mapM5Nondim[#, rho, cd] &, x0M5, n];
dEulerStable = Max[Abs[eulerOrbit[0.3, 2.5, 200] - m5Orbit[2.5, 0.75, 200]]];
recordM5["Euler(M1, dtau = 2.5, c = 0.3) == M5(rho = 2.5, cd = 0.75) step by step", dEulerStable < 1.*^-12,
  "max difference over 200 steps = " <> sci[dEulerStable] <> " (mu = 2.75, stable)"];
(* 混沌区（mu = 3.8）：两种写法只差浮点舍入顺序，差异会被按 e^lambda_L 的速度放大——这本身就是混沌的表现，不是算错 *)
eo = eulerOrbit[0., 2.8, 200]; mo = m5Orbit[2.8, 0., 200];
sepIdx = FirstPosition[Abs[eo - mo], d_ /; d > 0.1, {None}][[1]];
l38 = m5LyapC[x0M5, 2.8, 0., nTrans, nLyap];
Print["  chaotic case mu = 3.8: identical algebra, rounding-order differences reach 0.1 at step ",
  sepIdx - 1, "; lambda_L(3.8) = ", nf[l38, 4], ", ln(0.1/1e-16)/lambda_L = ", nf[Log[0.1/1.*^-16]/l38, 3]];

(* ================= 8. 离混沌边界多远 ================= *)
{rLoTab, rHiTab} = params["r", "range"];
muOfR[r_] := 1 + rhoFromR[r];               (* cd = 0 *)
muUpper = muOfR[rHiTab];
distRows = {
  {"long-run stochastic lambda_s (Bieber & Ruf 2005)", p["lambdaLongRun"]},
  {"heavily hunted boar (Servanty 2011)", p["lambdaHeavy"]},
  {"lightly hunted boar (Servanty 2011)", p["lambdaLight"]},
  {"good year: full mast + mild winter (Bieber & Ruf 2005)", p["lambdaGood"]},
  {"parameter table lower r = " <> nf[rLoTab, {2, 1}], muOfR[rLoTab]},
  {"baseline r = " <> nf[p["r"], {2, 1}] <> " (= table upper r = " <> nf[rHiTab, {2, 1}] <> ")", muUpper},
  {"highest single-year lambda, incl. sampling error (Bieber & Ruf 2005)", p["lambdaYearMax"]},
  {"period doubling (mu = 3)", 3.},
  {"chaos onset (mu_inf)", muInfLit},
  {"fully developed chaos (mu = 4)", 4.}};
distTable = Table[Module[{mu = d[[2]]},
    {d[[1]], mu, mu - 1, Log[mu], 2 - mu, If[mu < 3, Log[Abs[2 - mu]], m5LyapC[x0M5, mu - 1., 0., nTrans, nLyap]],
     muInfLit/mu}], {d, distRows}];
Print["distance to chaos {case, mu, rho, r_equiv = ln mu, f'(x_star), lambda_L, mu_inf/mu}:"];
Print /@ distTable;
recordM5["whole parameter-table range has a stable fixed point (mu < 3)", muUpper < 3,
  "mu in [" <> nf[muOfR[rLoTab], 4] <> ", " <> nf[muUpper, 4] <> "]" <> If[muUpper < 2, "; mu < 2, so convergence is monotone (no overshoot)", ""]];
Print["chaos needs r >= ln(mu_inf) = ", nf[Log[muInfLit], 4], " /yr = ", nf[Log[muInfLit]/rHiTab, 3],
  " x the table upper bound; annual multiplier ", nf[muInfLit, 4], " = ", nf[muInfLit/p["lambdaGood"], 3], " x Bieber & Ruf good year, ",
  nf[muInfLit/p["lambdaLight"], 3], " x Servanty light, ", nf[muInfLit/p["lambdaHeavy"], 3], " x heavy"];

(* ================= 9. 图 ================= *)
muInfLabel = "\!\(\*SubscriptBox[\(\[Mu]\), \(\[Infinity]\)]\)";
orbitPts = Flatten[Table[Module[{tail = m5TailC[x0M5, rhoOfMu[mu], 0., nTrans, nPlot]},
     {mu, #} & /@ DeleteDuplicates[Round[tail, 0.0005]]], {mu, Range[muLo, muHi, 0.002]}], 1];
Print["orbit diagram points: ", Length[orbitPts]];
padL = 70; padR = 20;
bandEpilog[yr_] := {Opacity[0.18], RGBColor[0.2, 0.6, 0.3], Rectangle[{muOfR[rLoTab], yr[[1]]}, {muUpper, yr[[2]]}]};
colServ = RGBColor[0.55, 0.35, 0.15]; colBR = RGBColor[0.45, 0.25, 0.65];
vline[x_, yr_] := Line[{{x, yr[[1]]}, {x, yr[[2]]}}];
(* 参数表范围的上沿就是基线 r = 0.5，所以不再单独画基线线 *)
refLines[yr_] := {
  {colServ, Thickness[0.004], vline[p["lambdaHeavy"], yr], vline[p["lambdaLight"], yr]},
  {colBR, Thickness[0.004], vline[p["lambdaLongRun"], yr], vline[p["lambdaGood"], yr]},
  {GrayLevel[0.4], Dashed, vline[3, yr]},
  {Red, Dashed, Line[{{muInfLit, yr[[1]]}, {muInfLit, yr[[2]]}}]}};
rTicks = Table[{Exp[r], ToString[NumberForm[r, {2, 1}]]}, {r, {0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.3}}];
yrOrb = {0, 1.38};
figOrbit = ListPlot[orbitPts, PlotStyle -> Directive[Black, PointSize[0.0012]],
  PlotRange -> {{muLo, muHi}, yrOrb}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {None, "\!\(\*SubscriptBox[\(N\), \(n\)]\)/K  (long-run years)", None,
    "equivalent continuous r = ln \[Mu]  (1/yr)"},
  FrameTicks -> {{Automatic, None}, {None, rTicks}},
  Prolog -> bandEpilog[yrOrb], Epilog -> {refLines[yrOrb],
    Text[Style["parameter-table range r = " <> nf[rLoTab, {2, 1}] <> "\[Dash]" <> nf[rHiTab, {2, 1}] <> " /yr\n(upper edge = baseline)", 10, Darker[Green, 0.3]], {muUpper + 0.04, 0.15}, {-1, 0}],
    Text[Style["Bieber & Ruf 2005: \[Lambda] = 1.05 (long run), 1.63 (good year)", 10, colBR], {muUpper + 0.04, 1.30}, {-1, 0}],
    Text[Style["Servanty 2011: \[Lambda] = 1.115, 1.242 (hunted)", 10, colServ], {muUpper + 0.04, 1.20}, {-1, 0}],
    Text[Style["\[Mu] = 3\n= highest single-year \[Lambda]\n(Bieber & Ruf 2005,\nincl. sampling error)", 10, GrayLevel[0.3]], {3.02, 0.14}, {-1, 0}],
    Text[Style[muInfLabel <> " \[TildeEqual] 3.570", 10, Red], {3.58, 0.06}, {-1, 0}]},
  ImagePadding -> {{padL, padR}, {8, 40}}, ImageSize -> 720, AspectRatio -> 0.42,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  PlotLabel -> Style["T11b \[CenterDot] M5 thought experiment (\!\(\*SubscriptBox[\(c\), \(d\)]\) = 0): orbit diagram and Lyapunov exponent", 13]];
yrL = {-2.8, 1.0};
lyapPos = Select[Transpose[{gridMus, lyap}], #[[2]] > 0 &];
figLyap = Show[
  ListLinePlot[Transpose[{gridMus, lyap}], PlotStyle -> Directive[GrayLevel[0.15], Thickness[0.0015]]],
  ListPlot[lyapPos, PlotStyle -> Directive[Red, PointSize[0.003]]],
  Plot[lyapFP[mu], {mu, 1.001, 2.999}, PlotStyle -> Directive[RGBColor[0.2, 0.4, 0.85], Dashed, Thickness[0.004]], PlotPoints -> 200],
  Plot[lyapP2[mu], {mu, 3.001, 1 + Sqrt[6] - 0.001}, PlotStyle -> Directive[RGBColor[0.2, 0.4, 0.85], Dashed, Thickness[0.004]]],
  PlotRange -> {{muLo, muHi}, yrL}, PlotRangePadding -> None, Frame -> True, Axes -> False,
  FrameLabel -> {"\[Mu] = 1 + \[Rho] \[Minus] \!\(\*SubscriptBox[\(c\), \(d\)]\)  (low-density annual multiplier)",
    "Lyapunov exponent \!\(\*SubscriptBox[\(\[Lambda]\), \(L\)]\)  (per year)"},
  GridLines -> {None, {0}}, GridLinesStyle -> Directive[GrayLevel[0.5]],
  Prolog -> bandEpilog[yrL], Epilog -> refLines[yrL],
  ImagePadding -> {{padL, padR}, {50, 8}}, ImageSize -> 720, AspectRatio -> 0.32,
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12}];
figM5 = Legended[Column[{figOrbit, figLyap}, Spacings -> 0],
  Placed[Row[{Column[{
     LineLegend[{Directive[GrayLevel[0.15]], Directive[RGBColor[0.2, 0.4, 0.85], Dashed]},
       {"numerical \!\(\*SubscriptBox[\(\[Lambda]\), \(L\)]\) (\!\(\*SuperscriptBox[\(10\), \(5\)]\) years after transient)", "analytic: ln|2\[Minus]\[Mu]| and (1/2)ln|4+2\[Mu]\[Minus]\!\(\*SuperscriptBox[\(\[Mu]\), \(2\)]\)|"}],
     PointLegend[{Red}, {"\!\(\*SubscriptBox[\(\[Lambda]\), \(L\)]\) > 0 (chaos)"}, LegendMarkerSize -> 8],
     SwatchLegend[{Directive[Opacity[0.25], RGBColor[0.2, 0.6, 0.3]]}, {"parameter-table r range (1+\[Rho] = \!\(\*SuperscriptBox[\(e\), \(r\)]\)); upper edge = baseline"}]}], Spacer[30],
     LineLegend[{colBR, colServ, Directive[GrayLevel[0.4], Dashed], Directive[Red, Dashed]},
       {"Bieber & Ruf 2005 \[Lambda] (long run, good year)", "Servanty 2011 \[Lambda] (hunted populations)", "\[Mu] = 3: period doubling", muInfLabel <> ": chaos onset"}]}],
   Below]];

(* 图 2：四个 mu 的物理时间序列（头数 vs 年），每格两条轨道：N0 = 7000 与 7001，展示对初值的敏感性 *)
tsCases = {{p["lambdaLongRun"], "long-run \[Lambda] = 1.05 (Bieber & Ruf 2005)"}, {muOfR[p["r"]], "baseline r = 0.5 /yr = good year"},
  {3.3, "\[Mu] = 3.3: period 2 (unrealistic)"}, {3.9, "\[Mu] = 3.9: chaos (unrealistic)"}};
nYears = 60;
tsPanel[{mu_, lab_}] := Module[{rho = rhoOfMu[mu], o1, o2, lL, sep},
  o1 = kM5 NestList[mapM5Nondim[#, rho, 0.] &, p["N0"]/kM5, nYears];
  o2 = kM5 NestList[mapM5Nondim[#, rho, 0.] &, (p["N0"] + 1)/kM5, nYears];
  lL = If[mu < 3, Log[Abs[2 - mu]], m5LyapC[x0M5, rho, 0., nTrans, nLyap]];
  ListLinePlot[{o1, o2}, DataRange -> {0, nYears}, PlotRange -> {{0, nYears}, {0, 14000}},
    PlotStyle -> {Directive[RGBColor[0.15, 0.35, 0.75], Thickness[0.004]], Directive[RGBColor[0.9, 0.45, 0.1], Dashed, Thickness[0.004]]},
    Mesh -> All, MeshStyle -> PointSize[0.008], Frame -> True, Axes -> False,
    FrameLabel -> {"year n", "wild boar N (head)"},
    PlotLabel -> Style[lab <> "\n\[Mu] = " <> nf[mu, {4, 3}] <> ",  \!\(\*SubscriptBox[\(\[Lambda]\), \(L\)]\) = " <> nf[lL, {4, 3}] <> " /yr", 11],
    GridLines -> {None, {kM5}}, GridLinesStyle -> Directive[GrayLevel[0.7], Dashed],
    ImageSize -> 360, AspectRatio -> 0.62, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 11}]];
figTs = Legended[Labeled[GraphicsGrid[Partition[tsPanel /@ tsCases, 2], Spacings -> {10, 10}, ImageSize -> 760],
    Style["T11b \[CenterDot] M5 time series (K = 10 000 boar, \!\(\*SubscriptBox[\(c\), \(d\)]\) = 0): one boar of difference in the start count", 13, FontFamily -> "Helvetica"], Top],
  Placed[LineLegend[{Directive[RGBColor[0.15, 0.35, 0.75]], Directive[RGBColor[0.9, 0.45, 0.1], Dashed]},
    {"\!\(\*SubscriptBox[\(N\), \(0\)]\) = 7000", "\!\(\*SubscriptBox[\(N\), \(0\)]\) = 7001"}, LegendLayout -> "Row"], Below]];

(* 两条轨道（7000 与 7001 头）何时相差超过 1000 头；初始差 1 头，按 e^(lambda_L n) 增长时预计 n ≈ ln(1000)/lambda_L *)
sepYear[mu_] := Module[{rho = rhoOfMu[mu], o1, o2},
  o1 = kM5 NestList[mapM5Nondim[#, rho, 0.] &, p["N0"]/kM5, 200];
  o2 = kM5 NestList[mapM5Nondim[#, rho, 0.] &, (p["N0"] + 1)/kM5, 200];
  FirstPosition[Abs[o1 - o2], d_ /; d > 1000, {None}][[1]] /. i_Integer :> i - 1];
Print["year at which N0 = 7000 and 7001 differ by > 1000 head: ",
  Table[{nf[c[[1]], {4, 3}], sepYear[c[[1]]]}, {c, tsCases}], "; estimate ln(1000)/lambda_L(3.9) = ",
  nf[Log[1000.]/m5LyapC[x0M5, rhoOfMu[3.9], 0., nTrans, nLyap], 3]];

exportFig["T11b_M5_feigenbaum_lyapunov", figM5];
exportFig["T11b_M5_timeseries_sensitivity", figTs];

(* ================= 10. 数值结果 ================= *)
exportCSV["T11b_M5_checks", {"check", "result", "detail"}, checksM5];
exportCSV["T11b_M5_lyapunov", {"mu", "rho_cd0", "r_equiv_ln_mu", "lambda_L", "period_le64"},
  Transpose[{gridMus, gridMus - 1, Log[gridMus], lyap, gridPeriods /. Infinity -> "none"}]];
exportCSV["T11b_M5_bifurcations", {"k", "period_from", "period_to", "mu_scan", "mu_FindRoot", "mu_literature_6dp", "scan_minus_lit", "FindRoot_minus_lit"},
  Map[If[NumericQ[#], N[#], #] &, bifRows, {2}]];
exportCSV["T11b_M5_fixed_point_test", {"rho", "cd", "mu", "predicted_stable", "observed_converged", "near_boundary"}, fpRows];
exportCSV["T11b_M5_distance_to_chaos", {"case", "mu", "rho_cd0", "r_equiv_ln_mu", "f_prime_at_xstar", "lambda_L", "mu_inf_over_mu"}, distTable];
Print["T11b: ", Count[checksM5[[All, 2]], "PASS"], "/", Length[checksM5], " checks pass."];
