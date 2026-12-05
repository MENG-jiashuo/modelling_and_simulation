(* ::Package:: *)
(* src/analysis.wl — 平衡点、稳定性、长时间积分与准静态扫描工具
   生产性积分统一使用 NDSolve（experiments.md §3）；自写 Euler/RK4 放在 integrators.wl（T05）。
*)

(* ---------- 通用积分设置 ---------- *)
(* InterpolationOrder -> All：让步点之间的插值与积分方法同阶。
   T03 诊断：不加此项时，步点上误差约 4e-12，但步点之间的默认插值误差约 2e-8（插值主导）。 *)
refOpts[] := Sequence[
  PrecisionGoal -> numerics["refPrecisionGoal"],
  AccuracyGoal -> numerics["refAccuracyGoal"],
  MaxSteps -> Infinity, InterpolationOrder -> All];

(* 一维自治 ODE x' = f[x]：积分到 T，返回 InterpolatingFunction
   f 是纯函数；opts 可覆盖精度设置 *)
solve1D[f_, x0_?NumericQ, T_?NumericQ, opts___] := Module[{x, t},
  NDSolveValue[{x'[t] == f[x[t]], x[0] == x0}, x, {t, 0, T}, opts]];

(* 一维：积分到 T，只返回终值 *)
settle1D[f_, x0_?NumericQ, T_?NumericQ, opts___] := solve1D[f, x0, T, opts][T];

(* ---------- 一维平衡点与稳定性 ---------- *)
(* 返回 {{xs, 特征值 f'(xs)}, ...}，只保留实数且 xs >= 0 的可行解 *)
equilibria1D[f_, xvar_Symbol] := Module[{sols, df},
  df = D[f[xvar], xvar];
  sols = Select[xvar /. Solve[f[xvar] == 0, xvar, Reals], # >= 0 &];
  {#, df /. xvar -> #} & /@ Sort[sols]];

stabilityLabel[lambda_] := Which[lambda < 0, "stable", lambda > 0, "unstable", True, "marginal"];

(* ---------- 准静态参数扫描（用于迟滞/分岔检测） ----------
   fOfParam[s] 返回参数为 s 时的右端纯函数 f。
   对每个参数值，从上一个终值 + kick 出发积分 T，记录终值。
   kick（例如 1e-6）是一个很小的正扰动：x = 0 是不变集，不加扰动时
   精确算术中永远离不开 0，跳变位置会由浮点下溢决定；kick 代表极少量迁入个体。
   这不是裁剪负值：精确解在 x0 > 0 时始终为正。 *)
quasiStaticScan[fOfParam_, sList_List, xStart_?NumericQ, T_?NumericQ, kick_?NumericQ, opts___] :=
  Module[{xPrev = xStart, out = {}, xEnd},
    Do[
      xEnd = settle1D[fOfParam[s], xPrev + kick, T, opts];
      AppendTo[out, {s, xEnd}];
      xPrev = xEnd,
      {s, sList}];
    out];

(* 扫描中第一次穿过阈值的位置：返回 {s_before, s_after}（跳变发生在这两点之间） *)
firstCrossing[scan_List, test_] := Module[{pos},
  pos = FirstPosition[scan[[All, 2]], _?test, {Missing[]}][[1]];
  If[MissingQ[pos] || pos == 1, Missing["NoCrossing"], {scan[[pos - 1, 1]], scan[[pos, 1]]}]];

(* ---------- 线性弛豫率（用来对照特征值） ----------
   在偏差 |x - xs| 从 dHi 降到 dLo 的区间，测指数衰减率 ln(dHi/dLo)/(t2 - t1)。
   用网格找到穿越区间，再用 Brent 法在区间内求根（不对 0 取对数）。
   初值离平衡太近（|x0 - xs| <= dHi）时无法测量，返回 Missing。 *)
relaxationRate[sol_, xstar_?NumericQ, T_?NumericQ, dHi_: 1.*^-4, dLo_: 1.*^-6] :=
  Module[{dev, t1, t2},
    dev[t_?NumericQ] := Abs[sol[t] - xstar];
    If[dev[0.] <= dHi, Return[Missing["StartsAtEquilibrium"]]];
    If[dev[T] > dLo, Return[Missing["NotConverged"]]];
    t1 = crossingTime[dev, dHi, T];
    t2 = crossingTime[dev, dLo, T];
    Log[dHi/dLo]/(t2 - t1)];

(* 第一次 dev(t) = level 的时间：网格找括号区间，再 Brent 求根 *)
crossingTime[dev_, level_, T_] := Module[{grid = Subdivide[0., T, 4000], vals, k, s},
  vals = dev /@ grid;
  k = FirstPosition[vals, _?(# < level &), {Missing[]}][[1]];
  If[MissingQ[k] || k < 2, Return[Missing["NoCrossing"]]];
  s /. FindRoot[dev[s] - level, {s, grid[[k - 1]], grid[[k]]}, Method -> "Brent"]];

(* 打印用：科学计数 *)
sci[x_?NumericQ] := If[x == 0, "0",
  Module[{ex = Floor[Log10[Abs[x]]]}, ToString[Round[x/10.^ex, 0.01]] <> "e" <> ToString[ex]]];
sci[l_List] := sci /@ l;
sci[x_] := ToString[x];

(* ---------- 二维（M2/M3 用，T06 起使用） ---------- *)
jacobian2D[rhs_List, vars_List] := D[rhs, {vars}];
