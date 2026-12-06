(* ::Package:: *)
(* src/experiments/T07_M3.wl — M3（Holling II 饱和捕食）：平衡点、稳定性、h = 0 退化、有/无量纲等价、相图、极限环（T07）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T07_M3.wl
   预测写在 docs/progress.md（2026-12-06 · T07）。
   无量纲形式（design.md §3）：x' = x(1 - c - x) - xy/(1 + qx)，y' = y(αx/(1 + qx) - δ)。
   注：完整的参数扫描（扫描 K 找 Hopf、分岔图）属于 T08；这里只核对 c_H 的解析式与两侧的代表性情形。
*)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

g = nondimGroups[]; p = physValues[];
{cB, qB, alB, deB, x0B, y0B} = g /@ {"c", "q", "alpha", "delta", "x0", "y0"};
rB = p["r"];
rhsM3c[c_] := rhsM3Nondim[#, c, qB, alB, deB] &;
checksM3 = {};
recordM3[name_, ok_, detail_] := (AppendTo[checksM3, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);

(* ================= 1. 符号分析 ================= *)
Clear[xs, ys, cs, qs, as, ds];
f3 = rhsM3Nondim[{xs, ys}, cs, qs, as, ds];
xStarSym = ds/(as - ds qs);
yStarSym = (1 - cs - xStarSym) (1 + qs xStarSym);
coex3 = {xs -> xStarSym, ys -> yStarSym};
recordM3["coexistence point is an equilibrium", Simplify[f3 /. coex3] === {0, 0},
  "x* = " <> ToString[xStarSym, InputForm] <> ", y* = (1 - c - x*)(1 + q x*)"];
J3 = jacobian2D[f3, {xs, ys}];
J3co = Simplify[J3 /. coex3];
recordM3["J22 = 0 at coexistence", Simplify[J3co[[2, 2]]] === 0, ToString[J3co[[2, 2]]]];
xpSym = (qs (1 - cs) - 1)/(2 qs);
trFormula = xs (qs (1 - cs) - 1 - 2 qs xs)/(1 + qs xs);
recordM3["trace at coexistence = x*[q(1-c) - 1 - 2q x*]/(1 + q x*)",
  Simplify[Tr[J3co] - (trFormula /. coex3)] === 0, "so trace = 0 <=> x* = x_p = (q(1-c)-1)/(2q)"];
(* 可行（x*>0, y*>0）时 det > 0 *)
detCo3 = Simplify[Det[J3co]];
recordM3["det > 0 whenever coexistence is feasible",
  Resolve[ForAll[{cs, qs, as, ds}, qs > 0 && as > ds qs && ds > 0 && cs >= 0 && 1 - cs - ds/(as - ds qs) > 0,
    detCo3 > 0], Reals], "det = " <> ToString[Factor[detCo3], InputForm]];
cHSym = 1 - (1 + 2 qs xStarSym)/qs;
recordM3["Hopf point c_H = 1 - (1 + 2 q x*)/q makes trace vanish",
  Simplify[(Tr[J3co] /. cs -> cHSym)] === 0, ToString[Simplify[cHSym], InputForm]];
dTrdc = Simplify[D[trFormula /. coex3, cs]];
recordM3["transversality d(trace)/dc = -q x*/(1 + q x*) != 0",
  Simplify[dTrdc + qs xStarSym/(1 + qs xStarSym)] === 0, ToString[Simplify[dTrdc], InputForm]];
recordM3["q = 0 reduces M3 to M2 (nondim)",
  Simplify[(f3 /. qs -> 0) - rhsM2Nondim[{xs, ys}, cs, as, ds]] === {0, 0}, "symbolic"];
Clear[hS, aS, eS, mS, rS, kS, uS, nS, pS];
pSym = <|"r" -> rS, "K" -> kS, "a" -> aS, "h" -> hS, "e" -> eS, "m" -> mS|>;
recordM3["h = 0 reduces M3 to M2 (dimensional)",
  Simplify[(rhsM3Dim[{nS, pS}, uS, pSym] /. hS -> 0) - rhsM2Dim[{nS, pS}, uS, pSym]] === {0, 0}, "symbolic"];
recordM3["feasibility e > m h  <=>  alpha > delta q",
  Simplify[(as - ds qs) /. {as -> eS aS kS/rS, ds -> mS/rS, qs -> aS hS kS}] === Simplify[aS kS (eS - mS hS)/rS],
  "alpha - delta q = a K (e - m h)/r"];
(* 与 design.md 有量纲公式对照：N* = m/[a(e - mh)]，P* = N*[r(1 - N*/K) - u]/F(N_s)，N_s 即 N* *)
nStar3 = p["m"]/(p["a"] (p["e"] - p["m"] p["h"]));
pStar3 = nStar3 (p["r"] (1 - nStar3/p["K"]) - p["u0"])/holling2[nStar3, p];
xStarB = xStarSym /. {qs -> qB, as -> alB, ds -> deB};
recordM3["dimensional coexistence formula matches nondim (baseline)",
  Max[Abs[toNondim[{nStar3, pStar3}, p] - {xStarB, (1 - cB - xStarB) (1 + qB xStarB)}]] < 1.*^-12,
  "N* = " <> ToString[nStar3] <> " boar, P* = " <> ToString[pStar3] <> " leopards"];

(* ================= 2. 代表性 c 的数值 ================= *)
cHB = cHSym /. {qs -> qB, as -> alB, ds -> deB};
Print["Baseline q, alpha, delta = ", {qB, alB, deB}, "; x* = ", xStarB, "; Hopf point c_H = ", cHB,
  " (u_H = ", cHB rB, " /yr)"];
eqInfo[c_] := Module[{ys0 = (1 - c - xStarB) (1 + qB xStarB), jac, ev},
  jac = J3 /. {xs -> xStarB, ys -> ys0, cs -> c, qs -> qB, as -> alB, ds -> deB};
  ev = Eigenvalues[jac];
  <|"c" -> c, "xs" -> xStarB, "ys" -> ys0, "eig" -> ev, "lam" -> First[SortBy[ev, -Im[#] &]],
    "xp" -> (qB (1 - c) - 1)/(2 qB)|>];
cases3 = eqInfo /@ {cB, 0., cHB - 0.01, cHB, cHB + 0.01};
Scan[Print["c = ", #["c"], ": (x*, y*) = ", {#["xs"], #["ys"]}, ", x_p = ", #["xp"], ", eigenvalues ", #["eig"]] &, cases3];
recordM3["Re(lambda) changes sign across c_H (c_H -/+ 0.01)",
  Re[cases3[[3, "lam"]]] > 0 && Re[cases3[[5, "lam"]]] < 0 && Abs[Re[cases3[[4, "lam"]]]] < 1.*^-12,
  "Re lambda = " <> ToString[Re /@ cases3[[3 ;; 5, "lam"]]]];
infoB = cases3[[1]]; info0 = cases3[[2]];
Print["c = 0.3: decay time 1/|Re lambda| = ", 1/Abs[Re[infoB["lam"]]], " tau = ", 1/Abs[Re[infoB["lam"]]]/rB,
  " yr; period 2pi/Im = ", 2 Pi/Im[infoB["lam"]]/rB, " yr"];
(* Euler 年步长的线性稳定界，供 T05 对照 *)
exportCSV["T07_M3_equilibria", {"c", "x_star", "y_star", "x_p", "eig1", "eig2", "N_star_boar", "P_star_leopard"},
  {#["c"], #["xs"], #["ys"], #["xp"], ToString[#["eig"][[1]], InputForm], ToString[#["eig"][[2]], InputForm],
    p["K"] #["xs"], p["r"] #["ys"]/p["a"]} & /@ cases3];

(* ================= 3. 有/无量纲数值等价、h = 0 数值退化 ================= *)
tEndYr = 60.;
solDim = Module[{nn, pp, t}, NDSolveValue[{
     {nn'[t], pp'[t]} == rhsM3Dim[{nn[t], pp[t]}, p["u0"], p], nn[0] == p["N0"], pp[0] == p["P0"]},
    {nn, pp}, {t, 0, tEndYr}, Evaluate[refOpts[]]]];
solND = solve2D[rhsM3c[cB], {x0B, y0B}, rB tEndYr, refOpts[]];
dimDiff = Max[Table[Abs[toNondim[Through[solDim[t]], p] - Through[solND[rB t]]], {t, 0., tEndYr, 0.05}]];
recordM3["dimensional vs dimensionless M3 (0-60 yr, nondim units)", dimDiff < 1.*^-9, "max diff " <> sci[dimDiff]];
pH0 = Append[p, "h" -> 0.];
solH0 = Module[{nn, pp, t}, NDSolveValue[{
     {nn'[t], pp'[t]} == rhsM3Dim[{nn[t], pp[t]}, p["u0"], pH0], nn[0] == p["N0"], pp[0] == p["P0"]},
    {nn, pp}, {t, 0, tEndYr}, Evaluate[refOpts[]]]];
solM2dim = Module[{nn, pp, t}, NDSolveValue[{
     {nn'[t], pp'[t]} == rhsM2Dim[{nn[t], pp[t]}, p["u0"], p], nn[0] == p["N0"], pp[0] == p["P0"]},
    {nn, pp}, {t, 0, tEndYr}, Evaluate[refOpts[]]]];
h0Diff = Max[Table[Abs[toNondim[Through[solH0[t]] - Through[solM2dim[t]], p]], {t, 0., tEndYr, 0.05}]];
recordM3["h = 0: M3 trajectory = M2 trajectory (dimensional, 0-60 yr)", h0Diff < 1.*^-12, "max diff (nondim units) " <> sci[h0Diff]];

(* ================= 4. c = 0.3（基线）：稳定焦点，衰减很慢 ================= *)
TlongB = 1500.;
runB3 = solve2DWithMaxima[rhsM3c[cB], {x0B, y0B}, TlongB, refOpts[]];
solB3 = runB3["sol"];
valsB3 = Through[solB3[#]] & /@ Range[0., TlongB, 0.02];
recordM3["positivity (c = 0.3, tau <= 1500)", Min[valsB3] > 0,
  "min x = " <> sci[Min[valsB3[[All, 1]]]] <> ", min y = " <> sci[Min[valsB3[[All, 2]]]]];
oscB3 = oscillationFromMaxima[runB3["xMax"], xStarB, {1.*^-9, 1.*^-3}];
recordM3["c = 0.3 frequency from trajectory = Im(lambda)", Abs[oscB3["omega"]/Im[infoB["lam"]] - 1] < 1.*^-4,
  "omega " <> ToString[oscB3["omega"]] <> " vs " <> ToString[Im[infoB["lam"]]] <> " (" <> ToString[oscB3["n"]] <> " maxima)"];
recordM3["c = 0.3 decay rate from trajectory = Re(lambda)", Abs[oscB3["sigma"]/Re[infoB["lam"]] - 1] < 1.*^-3,
  "sigma " <> ToString[oscB3["sigma"]] <> " vs " <> ToString[Re[infoB["lam"]]]];
devAtT = Through[solB3[g["tauT"]]] - {xStarB, infoB["ys"]};
Print["c = 0.3 at the 30-yr horizon (tau = ", g["tauT"], "): state ", Through[solB3[g["tauT"]]],
  ", deviation from equilibrium ", devAtT, " = ", toDim[devAtT, p], " (boar, leopards)"];
maxDevLate[t1_, t2_] := Max[Abs[(Through[solB3[#]] - {xStarB, infoB["ys"]})[[1]]] & /@ Range[t1, t2, 0.05]];
Print["c = 0.3: max |x - x*| for tau in [15, 50] = ", maxDevLate[15., 50.], "; [500, 520] = ", maxDevLate[500., 520.],
  "; [1480, 1500] = ", maxDevLate[1480., 1500.]];

(* ================= 5. c = 0：不稳定焦点 ⇒ 极限环 =================
   Poincaré–Bendixson：轨迹有界、正象限内唯一平衡点不稳定 ⇒ 存在吸引的闭轨。数值上：
   (a) 从平衡点附近（内侧）和从基线初值（外侧）两个初值长时间积分，看是否收敛到同一闭轨；
   (b) 收紧容差重算，看周期与振幅是否不变（排除求解器伪影）；
   (c) 平衡点附近的增长率对照 Re(lambda) > 0。 *)
Tcyc = 3000.;
ys0 = info0["ys"];
icIn = {xStarB, ys0} (1 + 1.*^-6 {1, 0});
icOut = {x0B, y0B};
cycleStats[run_, tFrom_] := Module[{pk = Select[run["xMax"], #[[1]] >= tFrom &], sol = run["sol"], ts, vals},
  ts = Range[tFrom, Tcyc, 0.005];
  vals = N[Through[sol[#]] & /@ ts];
  pk = N[pk];
  <|"period" -> Mean[Differences[pk[[All, 1]]]], "periodSpread" -> Max[Differences[pk[[All, 1]]]] - Min[Differences[pk[[All, 1]]]],
    "xMax" -> Max[vals[[All, 1]]], "xMin" -> Min[vals[[All, 1]]], "yMax" -> Max[vals[[All, 2]]], "yMin" -> Min[vals[[All, 2]]],
    "nCycles" -> Length[pk]|>];
runIn = solve2DWithMaxima[rhsM3c[0.], icIn, Tcyc, refOpts[]];
runOut = solve2DWithMaxima[rhsM3c[0.], icOut, Tcyc, refOpts[]];
(* 收紧容差：机器精度下 AccuracyGoal 18 无法达到（第一次运行在 t = 0 报 ndtol、没有算出结果），
   所以改用 WorkingPrecision 24 的高精度积分（参数与初值用 SetPrecision，保证解的是同一个问题） *)
rhsM3hp = rhsM3Nondim[#, SetPrecision[0., 30], SetPrecision[qB, 30], SetPrecision[alB, 30], SetPrecision[deB, 30]] &;
runOutTight = solve2DWithMaxima[rhsM3hp, SetPrecision[icOut, 30], Tcyc,
  WorkingPrecision -> 24, PrecisionGoal -> 16, AccuracyGoal -> 18, MaxSteps -> Infinity, InterpolationOrder -> All];
csIn = cycleStats[runIn, 2500.]; csOut = cycleStats[runOut, 2500.]; csTight = cycleStats[runOutTight, 2500.];
Print["c = 0 cycle stats (tau in [2500, 3000]):"];
Print["  from inside : ", csIn];
Print["  from outside: ", csOut];
Print["  tight tol   : ", csTight];
relDiff[a_, b_] := Max[Abs[(Values[KeyTake[a, {"period", "xMax", "xMin", "yMax", "yMin"}]] -
     Values[KeyTake[b, {"period", "xMax", "xMin", "yMax", "yMin"}]])/Values[KeyTake[b, {"period", "xMax", "xMin", "yMax", "yMin"}]]]];
recordM3["c = 0: inside and outside starts reach the same closed orbit", relDiff[csIn, csOut] < 1.*^-6,
  "max relative difference of period/extrema " <> sci[relDiff[csIn, csOut]]];
recordM3["c = 0: cycle unchanged under tighter tolerance", relDiff[csOut, csTight] < 1.*^-6,
  "max relative difference " <> sci[relDiff[csOut, csTight]]];
recordM3["c = 0: cycle is periodic (spread of successive periods)", csOut["periodSpread"] < 1.*^-6 csOut["period"],
  "spread " <> sci[csOut["periodSpread"]] <> " on period " <> ToString[csOut["period"]]];
growth0 = oscillationFromMaxima[runIn["xMax"], xStarB, {1.*^-5, 1.*^-3}];
recordM3["c = 0: growth near equilibrium = Re(lambda) > 0", Abs[growth0["sigma"]/Re[info0["lam"]] - 1] < 1.*^-2,
  "sigma " <> ToString[growth0["sigma"]] <> " vs " <> ToString[Re[info0["lam"]]] <> " (" <> ToString[growth0["n"]] <> " maxima)"];
valsOut = Through[runOut["sol"][#]] & /@ Range[0., Tcyc, 0.01];
recordM3["positivity (c = 0, tau <= 3000)", Min[valsOut] > 0,
  "min x = " <> sci[Min[valsOut[[All, 1]]]] <> ", min y = " <> sci[Min[valsOut[[All, 2]]]]];
Print["c = 0 cycle in physical units: period ", csOut["period"]/rB, " yr; N in [", p["K"] csOut["xMin"], ", ",
  p["K"] csOut["xMax"], "] boar; P in [", p["r"]/p["a"] csOut["yMin"], ", ", p["r"]/p["a"] csOut["yMax"], "] leopards"];
Print["Linear period at the equilibrium 2pi/Im(lambda) = ", 2 Pi/Im[info0["lam"]], " tau (cycle period ", csOut["period"], " tau)"];
exportCSV["T07_M3_limit_cycle_c0", {"run", "period_tau", "period_spread", "x_min", "x_max", "y_min", "y_max", "n_maxima"},
  {{"inside start", csIn["period"], csIn["periodSpread"], csIn["xMin"], csIn["xMax"], csIn["yMin"], csIn["yMax"], csIn["nCycles"]},
   {"outside start", csOut["period"], csOut["periodSpread"], csOut["xMin"], csOut["xMax"], csOut["yMin"], csOut["yMax"], csOut["nCycles"]},
   {"outside, tight tol", csTight["period"], csTight["periodSpread"], csTight["xMin"], csTight["xMax"], csTight["yMin"], csTight["yMax"], csTight["nCycles"]}}];

(* ================= 6. 图 ================= *)
colN = RGBColor[0.55, 0.35, 0.15]; colP = RGBColor[0.15, 0.35, 0.6];
trajStyle = Directive[RGBColor[0.85, 0.37, 0.01], AbsoluteThickness[1.3]];
nullM3[c_] := ((1 - c - #) (1 + qB #)) &;
otherICs3 = {{0.95, 0.05}, {0.05, 0.4}, {0.5, 1.6}};
figPhaseB = phasePortrait2D[rhsM3c[cB], {{0, 1.}, {0, 1.8}}, nullM3[cB], xStarB,
  Join[{{solB3, 400., Directive[Black, AbsoluteThickness[1.6]]}},
    {solve2D[rhsM3c[cB], #, 400., refOpts[]], 400., trajStyle} & /@ otherICs3],
  {{{0, 0}, "saddle"}, {{1 - cB, 0}, "saddle"}, {{xStarB, infoB["ys"]}, "stable"}},
  Row[{"T07: M3 phase plane, c = ", cB, " (stable focus, \[Tau] \[Element] [0, 400])"}],
  {Text[Style["baseline start \[RightArrow]", 10], {x0B, y0B}, {1.05, 0.2}]}];
figPhase0 = phasePortrait2D[rhsM3c[0.], {{0, 1.05}, {0, 2.5}}, nullM3[0.], xStarB,
  {{runIn["sol"], 600., trajStyle}, {runOut["sol"], 300., Directive[GrayLevel[0.35], AbsoluteThickness[1]]}},
  {{{0, 0}, "saddle"}, {{1, 0}, "saddle"}, {{xStarB, ys0}, "unstable"}},
  Row[{"T07: M3 phase plane, c = 0 (unstable focus \[RightArrow] limit cycle)"}],
  {Black, AbsoluteThickness[2.2], Line[Through[runOut["sol"][#]] & /@ Range[2500., 2500. + csOut["period"], 0.02]]}];

tMaxYr3 = 300.;
win = {LightGray, Opacity[0.35], Rectangle[{0, -1*^6}, {pv["T"], 1*^6}]};
sol0long = runOut["sol"];
figTs3 = Column[{
   Plot[{p["K"] solB3[[1]][rB t], p["K"] sol0long[[1]][rB t]}, {t, 0, tMaxYr3},
     PlotStyle -> {Directive[colN, AbsoluteThickness[1.6]], Directive[GrayLevel[0.45], AbsoluteThickness[1.1]]},
     PlotLegends -> Placed[LineLegend[{"u = 0.15 /yr (c = 0.3): stable focus, slow decay", "u = 0 (c = 0): limit cycle"},
        LabelStyle -> 10], {0.65, 0.85}],
     Prolog -> win, PlotRange -> {0, 10000}, PlotPoints -> 400, FrameLabel -> {None, "wild boar N (head)"},
     ImagePadding -> {{60, 12}, {25, 30}},
     PlotLabel -> "T07: M3 in physical units, P0 = 2 (grey band: 30-yr evaluation window)",
     Evaluate[Sequence @@ $plotStyle], ImageSize -> 640],
   Plot[{p["r"]/p["a"] solB3[[2]][rB t], p["r"]/p["a"] sol0long[[2]][rB t]}, {t, 0, tMaxYr3},
     PlotStyle -> {Directive[colP, AbsoluteThickness[1.6]], Directive[GrayLevel[0.45], AbsoluteThickness[1.1]]},
     Prolog -> win, PlotRange -> {0, All}, PlotPoints -> 400, ImagePadding -> {{60, 12}, {45, 5}},
     FrameLabel -> {"time t (yr)", "predator P (leopards)"},
     Evaluate[Sequence @@ $plotStyle], ImageSize -> 640]}, Spacings -> 0.5];

exportFig["T07_M3_phase_c03", figPhaseB];
exportFig["T07_M3_phase_c0_limit_cycle", figPhase0];
exportFig["T07_M3_timeseries_physical", figTs3];
exportCSV["T07_M3_checks", {"check", "result", "detail"}, checksM3];
Print["T07: ", Count[checksM3[[All, 2]], "PASS"], "/", Length[checksM3], " checks pass."];
