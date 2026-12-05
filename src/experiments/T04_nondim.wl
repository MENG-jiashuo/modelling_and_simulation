(* ::Package:: *)
(* src/experiments/T04_nondim.wl — T04：M1 / M3（及 M1b）无量纲化的符号推导、单位检查、退化检查
   对应 design.md §3.1–§3.6。所有检查结果写入 results/T04_checks.csv。
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T04_nondim.wl *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

ClearAll[r, kK, u, a, h, e, m, t, x, y, xx, yy, c, q, alpha, delta, nn, pp, boar, leopard, yr];
(* 符号参数：K、E、N 是 Mathematica 保留符号，所以环境容量写作 kK *)
pSym = <|"r" -> r, "K" -> kK, "a" -> a, "h" -> h, "e" -> e, "m" -> m|>;
assume = r > 0 && kK > 0 && a > 0 && h >= 0 && e > 0 && m > 0 && u >= 0;
(* 物理参数用无量纲组合表示：c = u/r, q = a h K, alpha = e a K / r, delta = m / r *)
toGroups = {u -> c r, h -> q/(a kK), e -> alpha r/(a kK), m -> delta r};

checks = {};
record[name_String, ok_, detail_: ""] := (
  AppendTo[checks, {name, ok, ToString[detail, InputForm]}];
  Print[If[TrueQ[ok], "[PASS] ", "[FAIL] "], name, If[detail === "", "", "  :: " <> ToString[detail, InputForm]]]);

(* =====================================================================
   1. 链式法则代入：N(t) = K x(r t),  P(t) = (r/a) y(r t)
   ===================================================================== *)
Print["--- 1. Chain-rule substitution ---"];

(* M1 *)
lhsM1 = D[kK x[r t], t];
Print["M1: d/dt[K x(rt)] = ", lhsM1];
eqM1 = lhsM1 == rhsM1Dim[kK x[r t], u, pSym];
xdotM1 = Derivative[1][x][r t] /. First[Solve[eqM1, Derivative[1][x][r t]]];
xdotM1 = Simplify[xdotM1 /. toGroups /. x[r t] -> xx, assume];
Print["M1: dx/dtau = ", xdotM1];
record["M1 chain rule gives x' = x(1-x) - c x", Simplify[xdotM1 - rhsM1Nondim[xx, c]] === 0, xdotM1];

(* M3 *)
nnSub = kK x[r t]; ppSub = (r/a) y[r t];
rhsDim3 = rhsM3Dim[{nnSub, ppSub}, u, pSym];
eqsM3 = {D[nnSub, t] == rhsDim3[[1]], D[ppSub, t] == rhsDim3[[2]]};
Print["M3 prey LHS: ", D[nnSub, t], "   predator LHS: ", D[ppSub, t]];
solM3 = First[Solve[eqsM3, {Derivative[1][x][r t], Derivative[1][y][r t]}]];
derivM3 = {Derivative[1][x][r t], Derivative[1][y][r t]} /. solM3;
derivM3 = Simplify[derivM3 /. toGroups /. {x[r t] -> xx, y[r t] -> yy}, assume];
Print["M3: dx/dtau = ", derivM3[[1]]];
Print["M3: dy/dtau = ", derivM3[[2]]];
target3 = rhsM3Nondim[{xx, yy}, c, q, alpha, delta];
record["M3 chain rule gives design.md eq. (prey)", Simplify[derivM3[[1]] - target3[[1]]] === 0, derivM3[[1]]];
record["M3 chain rule gives design.md eq. (predator)", Simplify[derivM3[[2]] - target3[[2]]] === 0, derivM3[[2]]];

(* 中间步骤（design.md §3.3）：F(N) 与 dP/dt 的换算 *)
record["F(Kx) = a K x/(1 + a h K x)", Simplify[holling2[kK xx, pSym] - a kK xx/(1 + a h kK xx)] === 0];
record["dP/dt = (r^2/a) dy/dtau", Simplify[D[ppSub, t] - (r^2/a) Derivative[1][y][r t]] === 0];

(* M1b：固定天敌 P0，y0 = a P0 / r *)
eqM1b = D[kK x[r t], t] == rhsM1bDim[kK x[r t], u, (r/a) y0s, pSym];
xdotM1b = Derivative[1][x][r t] /. First[Solve[eqM1b, Derivative[1][x][r t]]];
xdotM1b = Simplify[xdotM1b /. toGroups /. x[r t] -> xx, assume];
record["M1b chain rule gives x' = x(1-x) - c x - x y0/(1+q x)",
  Simplify[xdotM1b - rhsM1bNondim[xx, c, q, y0s]] === 0, xdotM1b];

(* =====================================================================
   2. 量纲（单位）检查：每个加和项单位必须相同
   ===================================================================== *)
Print["--- 2. Unit check ---"];
unitOf = <|r -> 1/yr, u -> 1/yr, m -> 1/yr, kK -> boar, nn -> boar, pp -> leopard,
  a -> 1/(leopard yr), h -> leopard yr/boar, e -> leopard/boar, t -> yr|>;

ClearAll[dimOf];
dimOf[s_Symbol] /; KeyExistsQ[unitOf, s] := unitOf[s];
dimOf[v_?NumericQ] := 1;
dimOf[HoldPattern[Plus[terms__]]] := Module[{ds = dimOf /@ {terms}},
  If[Length[DeleteDuplicates[ds]] == 1, First[ds], Throw[{"inconsistent sum", {terms}, ds}, "unit"]]];
dimOf[HoldPattern[Times[f__]]] := Times @@ (dimOf /@ {f});
dimOf[Power[b_, n_?NumericQ]] := dimOf[b]^n;
dimOf[other_] := Throw[{"unknown symbol", other}, "unit"];
checkDim[expr_] := Catch[dimOf[expr], "unit"];

rhs3NP = rhsM3Dim[{nn, pp}, u, pSym];
dPrey = checkDim[rhs3NP[[1]]]; dPred = checkDim[rhs3NP[[2]]];
record["M3 prey equation: every term in boar/yr", dPrey === boar/yr, dPrey];
record["M3 predator equation: every term in leopard/yr", dPred === leopard/yr, dPred];
record["M1 equation: every term in boar/yr", checkDim[rhsM1Dim[nn, u, pSym]] === boar/yr];
record["M1b equation (P0 in leopard): every term in boar/yr",
  checkDim[rhsM1bDim[nn, u, pp, pSym]] === boar/yr];
record["Holling denominator 1 + a h N is dimensionless", checkDim[1 + a h nn] === 1];
record["groups c, q, alpha, delta are dimensionless",
  checkDim /@ {u/r, a h kK, e a kK/r, m/r} === {1, 1, 1, 1}];
record["scales: N_s = K [boar], P_s = r/a [leopard], t_s = 1/r [yr]",
  {checkDim[kK], checkDim[r/a], checkDim[1/r]} === {boar, leopard, yr}];
record["unit checker rejects a wrong expression (r N + a N)",
  MatchQ[checkDim[r nn + a nn], {"inconsistent sum", __}]];

(* =====================================================================
   3. 退化检查（design.md §3.6）
   ===================================================================== *)
Print["--- 3. Degenerate cases ---"];
record["nondim: M3 with q = 0 equals M2",
  Simplify[rhsM3Nondim[{xx, yy}, c, 0, alpha, delta] - rhsM2Nondim[{xx, yy}, c, alpha, delta]] === {0, 0}];
record["nondim: M3 with y = 0 equals {M1, 0}",
  Simplify[rhsM3Nondim[{xx, 0}, c, q, alpha, delta] - {rhsM1Nondim[xx, c], 0}] === {0, 0}];
record["nondim: M1 with c = 0 equals M0", Simplify[rhsM1Nondim[xx, 0] - rhsM0Nondim[xx]] === 0];
record["nondim: M1b with y0 = 0 equals M1", Simplify[rhsM1bNondim[xx, c, q, 0] - rhsM1Nondim[xx, c]] === 0];
record["nondim: M1b is the M3 prey equation with y frozen at y0",
  Simplify[rhsM1bNondim[xx, c, q, yy] - rhsM3Nondim[{xx, yy}, c, q, alpha, delta][[1]]] === 0];
record["dim: M3 with h = 0 equals M2",
  Simplify[(rhsM3Dim[{nn, pp}, u, pSym] /. h -> 0) - rhsM2Dim[{nn, pp}, u, pSym]] === {0, 0}];
record["dim: M2 with P = 0 equals {M1, 0}",
  Simplify[rhsM2Dim[{nn, 0}, u, pSym] - {rhsM1Dim[nn, u, pSym], 0}] === {0, 0}];
record["dim: M1 with u = 0 equals M0", Simplify[rhsM1Dim[nn, 0, pSym] - rhsM0Dim[nn, pSym]] === 0];

(* =====================================================================
   4. design.md 中平衡点公式的符号核对（M2/M3，有量纲 ↔ 无量纲）
   ===================================================================== *)
Print["--- 4. Equilibrium formulas in design.md ---"];
nStarM2 = m/(e a); pStarM2 = (r (1 - nStarM2/kK) - u)/a;
record["M2 coexistence (N*, P*) = (m/(ea), [r(1-N*/K)-u]/a) makes RHS zero",
  Simplify[rhsM2Dim[{nStarM2, pStarM2}, u, pSym]] === {0, 0}];
nStarM3 = m/(a (e - m h)); pStarM3 = nStarM3 (r (1 - nStarM3/kK) - u)/holling2[nStarM3, pSym];
record["M3 coexistence N* = m/[a(e - m h)], P* = N*[r(1-N*/K)-u]/F(N*) makes RHS zero",
  Simplify[rhsM3Dim[{nStarM3, pStarM3}, u, pSym], assume && e > m h] === {0, 0}];
xStar3 = delta/(alpha - delta q); yStar3 = (1 - c - xStar3) (1 + q xStar3);
record["M3 nondim x* = delta/(alpha - delta q), y* = (1-c-x*)(1+q x*) makes RHS zero",
  Simplify[rhsM3Nondim[{xStar3, yStar3}, c, q, alpha, delta]] === {0, 0}];
record["back-transform: K x* = N* and (r/a) y* = P* (M3)",
  Simplify[({kK xStar3, (r/a) yStar3} /. {c -> u/r, q -> a h kK, alpha -> e a kK/r, delta -> m/r}) -
    {nStarM3, pStarM3}, assume && e > m h] === {0, 0}];
record["M2 invasion: growth rate of rare predator at N_b = K(1-u/r) is e a N_b - m",
  Simplify[D[rhsM2Dim[{kK (1 - u/r), pp}, u, pSym][[2]], pp] - (e a kK (1 - u/r) - m)] === 0];

(* =====================================================================
   5. 指标换算（design.md §3.5）：H = ∫ u N dt = K ∫ c x dτ；用两个测试函数核对
   ===================================================================== *)
Print["--- 5. Metric transformation ---"];
Do[
  Module[{Hdim, Hnd},
    Hdim = Integrate[u kK fx[r tt], {tt, 0, bigT}, Assumptions -> assume && bigT > 0];
    Hnd = kK Integrate[(u/r) fx[s], {s, 0, r bigT}, Assumptions -> assume && bigT > 0];
    record["H transform with test x(tau) = " <> ToString[fx[Symbol["tau"]], InputForm],
      Simplify[Hdim - Hnd, assume && bigT > 0] === 0]],
  {fx, {Function[s, Exp[-s]], Function[s, 1/(1 + s^2)]}}];

(* =====================================================================
   6. 数值等价：有量纲与无量纲解反变换后在相同 t 网格比较（M1、M1b）
   ===================================================================== *)
Print["--- 6. Numerical equivalence (dim vs nondim) ---"];
pv0 = physValues[]; gN = nondimGroups[pv0];
pNum = <|"r" -> pv0["r"], "K" -> pv0["K"], "a" -> pv0["a"], "h" -> pv0["h"], "e" -> pv0["e"], "m" -> pv0["m"]|>;
tEq = pv0["T"]; tGridEq = Subdivide[0., tEq, 600];

solDimM1 = solve1D[rhsM1Dim[#, pv0["u0"], pNum] &, pv0["N0"], tEq, refOpts[]];
solNdM1 = solve1D[rhsM1Nondim[#, gN["c"]] &, gN["x0"], pv0["r"] tEq, refOpts[]];
errEqM1 = Max[Abs[solDimM1[#] - pv0["K"] solNdM1[pv0["r"] #]] & /@ tGridEq]/pv0["K"];
record["M1 dim vs nondim (u = u0, N0 = 7000, T = 30 yr): max |dN|/K < 1e-9", errEqM1 < 10^-9, sci[errEqM1]];

(* M1b：取 P0 使 y0 = 1.15、c = 0；从 N0 出发 *)
y0Test = 1.15; p0Test = y0Test pv0["r"]/pv0["a"];
solDimM1b = solve1D[rhsM1bDim[#, 0., p0Test, pNum] &, pv0["N0"], tEq, refOpts[]];
solNdM1b = solve1D[rhsM1bNondim[#, 0., gN["q"], y0Test] &, gN["x0"], pv0["r"] tEq, refOpts[]];
errEqM1b = Max[Abs[solDimM1b[#] - pv0["K"] solNdM1b[pv0["r"] #]] & /@ tGridEq]/pv0["K"];
record["M1b dim vs nondim (P0 = 38.3 leopards, u = 0): max |dN|/K < 1e-9", errEqM1b < 10^-9, sci[errEqM1b]];

(* 基线情景下的无量纲数值 *)
Print["Baseline nondimensional groups: ", gN];

exportCSV["T04_checks", {"check", "pass", "detail"}, checks];
nPass = Count[checks[[All, 2]], True];
Print["== T04 done: ", nPass, " / ", Length[checks], " checks passed. Saved results/T04_checks.csv"];
