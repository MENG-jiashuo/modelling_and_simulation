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
(* 打印用：定点小数（wolframscript 的 Print 不渲染 NumberForm，要先转字符串） *)
nf[x_?NumericQ, spec_] := ToString[NumberForm[x, spec]];
nf[l_List, spec_] := nf[#, spec] & /@ l;
nf[x_, _] := ToString[x];

(* ---------- 二维（M2/M3 用，T06 起使用） ---------- *)
jacobian2D[rhs_List, vars_List] := D[rhs, {vars}];

(* 二维自治系统 {x, y}' = rhs[{x, y}]：积分到 T，返回 {xFun, yFun}；opts 一般传 refOpts[] *)
solve2D[rhs_, ini_List, T_?NumericQ, opts___] := Module[{x, y, t},
  NDSolveValue[{
      x'[t] == rhs[{x[t], y[t]}][[1]], y'[t] == rhs[{x[t], y[t]}][[2]],
      x[0] == ini[[1]], y[0] == ini[[2]]},
    {x, y}, {t, 0, T}, opts]];

(* 同上，并用 WhenEvent 记录 x 的每个极大值 {t, x, y}（x' 由正变负；x > 0 时 x' 的符号即 rhs[[1]] 的符号） *)
(* 只屏蔽 NDSolveValue::evcvmit：t 很大（~10^3）时，AccuracyGoal 14 要求事件时刻绝对误差 1e-14，
   相对精度超过机器精度，定位迭代达不到"要求"而报告；实际定位精度用相邻周期的一致性检查（T07：~1e-10）。 *)
solve2DWithMaxima[rhs_, ini_List, T_?NumericQ, opts___] := Module[{x, y, t, sol, pk},
  {sol, pk} = Quiet[Reap[NDSolveValue[{
      x'[t] == rhs[{x[t], y[t]}][[1]], y'[t] == rhs[{x[t], y[t]}][[2]],
      x[0] == ini[[1]], y[0] == ini[[2]],
      WhenEvent[rhs[{x[t], y[t]}][[1]] < 0, Sow[{t, x[t], y[t]}]]},
    {x, y}, {t, 0, T}, opts]], NDSolveValue::evcvmit];
  <|"sol" -> sol, "xMax" -> If[pk === {}, {}, First[pk]]|>];

(* 由相邻极大值测线性振荡：x - x* = A e^{σt} cos(ωt + φ) 时，极大值间隔恰为 2π/ω，高度比为 e^{σ·2π/ω}。
   只用高度 h = x_max - x* 落在 [hLo, hHi] 的极大值（线性区间、且高于积分误差）。 *)
oscillationFromMaxima[xMax_List, xstar_?NumericQ, {hLo_, hHi_}] := Module[{pk, dt, rates},
  pk = Select[xMax, hLo <= #[[2]] - xstar <= hHi &];
  If[Length[pk] < 3, Return[<|"n" -> Length[pk], "omega" -> Missing[], "sigma" -> Missing[]|>]];
  dt = Differences[pk[[All, 1]]];
  rates = Log[Rest[pk[[All, 2]] - xstar]/Most[pk[[All, 2]] - xstar]]/dt;
  <|"n" -> Length[pk], "omega" -> 2 Pi/Mean[dt], "sigma" -> Mean[rates],
    "periodSpread" -> (Max[dt] - Min[dt]), "sigmaSpread" -> (Max[rates] - Min[rates])|>];

(* 相图：方向场 + 非平凡零增长线 + 轨迹 + 平衡点
   nullX：x 的非平凡零增长线 y = nullX[x]；xVert：y 的非平凡零增长线 x = xVert（M2/M3 都是竖线）
   trajs：{{sol, T, style}, ...}；eqPts：{{{x, y}, "stable"|"unstable"|"saddle"}, ...} *)
phasePortrait2D[rhs_, {xr_, yr_}, nullX_, xVert_, trajs_List, eqPts_List, title_, extra_: {}] :=
  Module[{xv, yv, eqG},
    (* 用 Point 画标记：Disk + Scaled 半径在非正方形坐标下会变成椭圆 *)
    eqG = {If[#[[2]] == "stable", {Black, AbsolutePointSize[11], Point[#[[1]]]},
        {Black, AbsolutePointSize[11], Point[#[[1]]], White, AbsolutePointSize[7], Point[#[[1]]]}]} & /@ eqPts;
    Legended[Show[
      StreamPlot[rhs[{xv, yv}], {xv, xr[[1]], xr[[2]]}, {yv, yr[[1]], yr[[2]]},
        StreamStyle -> GrayLevel[0.78], StreamColorFunction -> None, StreamPoints -> Medium],
      Plot[nullX[xv], {xv, xr[[1]], xr[[2]]},
        PlotStyle -> Directive[RGBColor[0.2, 0.6, 0.2], Dashed, AbsoluteThickness[1.6]]],
      Graphics[{RGBColor[0.6, 0.2, 0.6], Dashed, AbsoluteThickness[1.6], Line[{{xVert, yr[[1]]}, {xVert, yr[[2]]}}]}],
      Sequence @@ (ParametricPlot[Through[#[[1]][t]], {t, 0, #[[2]]}, PlotStyle -> #[[3]], PlotPoints -> 800,
          MaxRecursion -> 4] & /@ trajs),
      Graphics[{eqG, extra}],
      PlotRange -> {xr, yr}, PlotRangeClipping -> True, AspectRatio -> 0.8,
      FrameLabel -> {"x = N/K (boar)", "y = aP/r (predator)"},
      PlotLabel -> title, Evaluate[Sequence @@ $plotStyle]],
     Placed[Column[{
        LineLegend[{Directive[RGBColor[0.2, 0.6, 0.2], Dashed], Directive[RGBColor[0.6, 0.2, 0.6], Dashed]},
          {"boar nullcline x' = 0", "predator nullcline y' = 0"}, LabelStyle -> 10],
        PointLegend[{Black, White}, {"stable equilibrium", "unstable / saddle"},
          LegendMarkers -> {Graphics[{Black, Disk[]}], Graphics[{EdgeForm[Black], White, Disk[]}]}, LabelStyle -> 10]}],
      After]]];

(* ---------- 管理实验：有量纲仿真与评价指标（experiments.md §2；T09、T10、T11 共用） ---------- *)
(* model："M1"（无天敌）| "M2" | "M3"。物理单位：N 头、P 只、t 年。
   uFun：控制率随时间的函数（常数控制用 (u &)）。
   多积分一个变量 H' = u(t) N，得到累计移除头数，避免事后数值积分。 *)
rhsDim[model_String, {nn_, pp_}, u_, p_] := Switch[model,
  "M1", {rhsM1Dim[nn, u, p], 0},
  "M2", rhsM2Dim[{nn, pp}, u, p],
  "M3", rhsM3Dim[{nn, pp}, u, p]];

simulateMgmt[model_String, uFun_, p_, {n0_, p0_}, tEnd_, opts___] := Module[{nn, pp, hh, t, f},
  f = rhsDim[model, {nn[t], pp[t]}, uFun[t], p];
  NDSolveValue[{nn'[t] == f[[1]], pp'[t] == f[[2]], hh'[t] == uFun[t] nn[t],
      nn[0] == n0, pp[0] == p0, hh[0] == 0}, {nn, pp, hh}, {t, 0, tEnd}, opts]];

(* f(t) = level 的所有穿越时刻：先在 dt 网格上找变号，再用 Brent 法在区间内求根。
   只擦到阈值而不穿过（切触）的情况会被漏掉；这里 dt = 0.01 年。
   AccuracyGoal 9：N ~ 10^3 时机器精度只能保证约 1e-12 的绝对误差，要求 1e-12 会报 brmp。 *)
levelCrossings[f_, level_?NumericQ, {t0_?NumericQ, t1_?NumericQ}, dt_: 0.01] := Module[{ts, vals, idx, tt},
  ts = Subdivide[N[t0], N[t1], Max[1, Round[(t1 - t0)/dt]]];
  vals = (f /@ ts) - level;
  idx = Flatten[Position[Sign[Most[vals]] Sign[Rest[vals]], -1]];
  (tt /. FindRoot[f[tt] == level, {tt, ts[[#]], ts[[# + 1]]}, Method -> "Brent", AccuracyGoal -> 9]) & /@ idx];

(* [t0, t1] 内 f > level 的总时长 *)
timeAbove[f_, level_, {t0_, t1_}, crossings_List] := Module[{edges, mids},
  edges = Join[{t0}, crossings, {t1}];
  mids = (Most[edges] + Rest[edges])/2;
  Total[Pick[Differences[edges], (f /@ mids) - level, _?Positive]]];

(* 评价指标：sol = {N, P, H} 的 InterpolatingFunction；评价窗口 [0, tEnd]，尾段 [tailStart, tEnd] *)
mgmtMetrics[sol_List, p_, tEnd_, tailStart_] := Module[{nf, pf, hf, grid, nv, pv, tail, cr, down, tt},
  {nf, pf, hf} = sol;
  grid = Subdivide[0., N[tEnd], Round[tEnd/0.005]];
  nv = nf /@ grid; pv = pf /@ grid;
  tail = Pick[nv, Thread[grid >= tailStart]];
  cr = levelCrossings[nf, p["Ntarget"], {0., tEnd}];
  down = Select[cr, nf'[#] < 0 &];
  <|"Npeak" -> Max[nv], "tPeak" -> grid[[First[Ordering[nv, -1]]]], "Nmin" -> Min[nv],
    "Texc" -> timeAbove[nf, p["Ntarget"], {0., tEnd}, cr], "H" -> hf[tEnd],
    "NT" -> nf[tEnd], "PT" -> pf[tEnd], "Pmin" -> Min[pv], "Pmax" -> Max[pv],
    "tailMin" -> Min[tail], "tailMax" -> Max[tail],
    "tailMean" -> NIntegrate[nf[tt], {tt, tailStart, tEnd}]/(tEnd - tailStart),
    "tFirstBelow" -> If[down === {}, Missing["NotReached"], First[down]], "crossings" -> cr|>];
