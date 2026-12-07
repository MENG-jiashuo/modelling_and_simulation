(* ::Package:: *)
(* src/experiments/T05_numerics.wl — 自写 Euler / RK4：收敛阶、稳定性、成本（T05，experiments.md §3）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T05_numerics.wl
   预测写在 docs/progress.md（2026-12-06 · T05）。

   三个代表性案例（experiments.md §3："平稳、快速变化和临界附近各取代表性案例"）：
     M0      x' = x(1 - x)，x0 = 0.1，τ ∈ [0, 10]：S 形快速增长段 + 平稳段，有解析解
     M1crit  M1 在 c = 1（跨临界点），x' = -x^2，x0 = 0.7：代数衰减的临界情形，有解析解 x0/(1 + x0 τ)
     M3      M3 基线（c, q, α, δ 取自 params.wl），(x0, y0) = (0.7, 0.06)，τ ∈ [0, 15]（= 30 年）：
             无解析解，对照 WorkingPrecision 32 的 NDSolve 参考解（它是数值参考，不是精确解）
*)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

g = nondimGroups[];
{cB, qB, alB, deB} = g /@ {"c", "q", "alpha", "delta"};
{x0B, y0B, tauTB} = g /@ {"x0", "y0", "tauT"};
Print["Baseline nondim: c=", cB, " q=", qB, " alpha=", alB, " delta=", deB,
  " x0=", x0B, " y0=", y0B, " tauT=", tauTB];

methods = {"Euler", "RK4"};

(* ==================================================================
   Part A. 收敛阶
   误差定义：在公共网格 τ = 0, 0.5, 1, ...（所有 Δt = 2^-k 都能整除 0.5）上，
   取 max_τ ||x_num(τ) - x_ref(τ)||_∞。M3 用无量纲变量（x = N/K, y = aP/r），
   两个物种已按各自尺度归一，不会让野猪量级掩盖天敌误差。
   斜率拟合区间（运行前固定，不看结果再挑）：Δt ≤ 1/8 且 error ≥ 1e-12（排除舍入平台）。
   ================================================================== *)

commonStep = 0.5;
dtList = 2.^-Range[1, 14];

exactM0[t_] := 1/(1 + (1/0.1 - 1) Exp[-t]);
exactM1crit[t_] := 0.7/(1 + 0.7 t);

(* M3 参考解：高精度 NDSolve；参数取与机器精度方法完全相同的二进制数（SetPrecision），保证解的是同一个问题 *)
m3RefSolve[wp_, pg_] := Module[{x, y, t, pars, ini},
  pars = SetPrecision[{cB, qB, alB, deB}, wp];
  ini = SetPrecision[{x0B, y0B}, wp];
  NDSolveValue[{
      {x'[t], y'[t]} == rhsM3Nondim[{x[t], y[t]}, Sequence @@ pars],
      x[0] == ini[[1]], y[0] == ini[[2]]},
    {x, y}, {t, 0, tauTB}, WorkingPrecision -> wp, PrecisionGoal -> pg, AccuracyGoal -> pg,
    MaxSteps -> Infinity, InterpolationOrder -> All]];
refM3 = m3RefSolve[32, 24];
refM3check = m3RefSolve[40, 30];
gridCommon = Range[0, tauTB, commonStep];
refM3Self = Max[Abs[N[Through[refM3[#]] - Through[refM3check[#]], 20]] & /@ gridCommon];
Print["M3 reference self-consistency (WP32 vs WP40) on common grid: ", sci[refM3Self]];
refM3Vals = N[Through[refM3[#]] & /@ gridCommon];   (* 转成机器精度用于比较 *)

cases = <|
  "M0" -> <|"f" -> (rhsM0Nondim[#] &), "x0" -> 0.1, "T" -> 10.,
    "ref" -> (exactM0 /@ Range[0, 10., commonStep]), "label" -> "M0 logistic"|>,
  "M1crit" -> <|"f" -> (rhsM1Nondim[#, 1.] &), "x0" -> 0.7, "T" -> 10.,
    "ref" -> (exactM1crit /@ Range[0, 10., commonStep]), "label" -> "M1 at c = 1"|>,
  "M3" -> <|"f" -> (rhsM3Nondim[#, cB, qB, alB, deB] &), "x0" -> {x0B, y0B}, "T" -> tauTB,
    "ref" -> refM3Vals, "label" -> "M3 baseline"|>
|>;

(* 计数器：实测右端计算次数（核对 1 与 4） *)
rhsCounter = 0;
countedF[f_] := Function[z, rhsCounter++; f[z]];

runOne[caseName_, method_, dt_] := Module[{cs = cases[caseName], sol, stride, sub, err, evals, time},
  rhsCounter = 0;
  sol = integrateFixed[method, countedF[cs["f"]], cs["x0"], cs["T"], dt];
  evals = rhsCounter;
  stride = Round[commonStep/dt];
  sub = sol[[2, 1 ;; -1 ;; stride]];
  err = Max[Abs[Flatten[{sub - cs["ref"]}]]];
  (* 运行时间：不带计数器的 f，RepeatedTiming 取去掉极端值后的平均（短任务计时噪声大） *)
  time = First[RepeatedTiming[integrateFixed[method, cs["f"], cs["x0"], cs["T"], dt], 0.5]];
  <|"case" -> caseName, "method" -> method, "dt" -> dt, "steps" -> Round[cs["T"]/dt],
    "rhsEvals" -> evals, "evalsPerStep" -> N[evals/Round[cs["T"]/dt]],
    "error" -> err, "runtime" -> time|>];

t0 = AbsoluteTime[];
conv = Flatten[Table[runOne[cn, m, dt], {cn, Keys[cases]}, {m, methods}, {dt, dtList}], 2];
Print["Part A runs done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];

(* RHS 计数核对 *)
Print["Measured RHS evaluations per step: ",
  Union[Round[#["evalsPerStep"], 10^-9] & /@ Select[conv, #["method"] == "Euler" &]], " (Euler), ",
  Union[Round[#["evalsPerStep"], 10^-9] & /@ Select[conv, #["method"] == "RK4" &]], " (RK4)"];

fitRule[row_] := row["dt"] <= 1/8 && row["error"] >= 1.*^-12;
slopeOf[caseName_, method_] := Module[{rows, data, a, b, lx},
  rows = Select[conv, #["case"] == caseName && #["method"] == method && fitRule[#] &];
  data = {Log10[#["dt"]], Log10[#["error"]]} & /@ rows;
  <|"slope" -> (Coefficient[Fit[data, {1, lx}, lx], lx]), "nFit" -> Length[data],
    "dtRange" -> MinMax[#["dt"] & /@ rows]|>];
slopes = Association @ Flatten @ Table[{cn, m} -> slopeOf[cn, m], {cn, Keys[cases]}, {m, methods}];
Do[Print["Slope ", k, ": ", nf[slopes[k, "slope"], {4, 3}], "  (", slopes[k, "nFit"],
    " points, dt in ", slopes[k, "dtRange"], ")"], {k, Keys[slopes]}];

(* 逐次减半的观测阶数 p_k = log2(e(Δt)/e(Δt/2))；对应 experiments.md 的 Δt, Δt/2, Δt/4 检查 *)
localOrders[caseName_, method_] := Module[{errs},
  errs = #["error"] & /@ Select[conv, #["case"] == caseName && #["method"] == method &];
  Log2[Most[errs]/Rest[errs]]];
Do[Print["Local orders ", cn, " ", m, ": ", nf[localOrders[cn, m], {3, 2}]],
  {cn, Keys[cases]}, {m, methods}];

(* 舍入平台：RK4 最小误差 *)
Do[Print["RK4 smallest error ", cn, ": ", sci[Min[#["error"] & /@
    Select[conv, #["case"] == cn && #["method"] == "RK4" &]]]], {cn, Keys[cases]}];

exportCSV["T05_convergence", {"case", "method", "dt", "steps", "rhs_evals", "max_error", "runtime_s"},
  {#["case"], #["method"], #["dt"], #["steps"], #["rhsEvals"], #["error"], #["runtime"]} & /@ conv];

(* 达到目标误差所需的右端计算次数（在 log-log 上对相邻点线性插值） *)
evalsForTol[caseName_, method_, tol_] := Module[{rows, k},
  rows = SortBy[Select[conv, #["case"] == caseName && #["method"] == method &], -#["dt"] &];
  k = FirstPosition[rows, _?(#["error"] <= tol &), {Missing[]}, {1}][[1]];
  If[MissingQ[k], Return[extrapEvals[caseName, method, tol]]];
  If[k == 1, Return[rows[[1, "rhsEvals"]]]];
  Module[{e1 = Log10[rows[[k - 1, "error"]]], e2 = Log10[rows[[k, "error"]]],
          n1 = Log10[rows[[k - 1, "rhsEvals"]]], n2 = Log10[rows[[k, "rhsEvals"]]]},
    Round[10^(n1 + (Log10[tol] - e1) (n2 - n1)/(e2 - e1))]]];
(* 超出已测步长范围时：用拟合区间内的 log(error)-log(evals) 直线外推，并标注 "extrapolated" *)
extrapEvals[caseName_, method_, tol_] := Module[{rows, data, a, b, le},
  rows = Select[conv, #["case"] == caseName && #["method"] == method && fitRule[#] &];
  data = {Log10[#["rhsEvals"]], Log10[#["error"]]} & /@ rows;
  {a, b} = CoefficientList[Fit[data, {1, le}, le], le];
  "~" <> ToString[Round[10^((Log10[tol] - a)/b), 1000]] <> " (extrapolated)"];
costTable = Flatten[Table[{cn, tol, evalsForTol[cn, "Euler", tol], evalsForTol[cn, "RK4", tol]},
  {cn, Keys[cases]}, {tol, {1.*^-3, 1.*^-6, 1.*^-9}}], 1];
Print["RHS evaluations needed for a target error {case, tol, Euler, RK4}:"];
Scan[Print, costTable];
exportCSV["T05_cost_to_tolerance", {"case", "target_error", "euler_rhs_evals", "rk4_rhs_evals"},
  costTable];

(* ==================================================================
   Part B1. 稳定性：M0（x* = 1，λ = -1）上的大步长
   Euler 恰好是 logistic map：令 z = Δt x/(1 + Δt)，则 z_{n+1} = μ z_n (1 - z_n)，μ = 1 + Δt。
   只对 Euler 做 Lyapunov 指数：λ_L = 平均 log|1 + Δt(1 - 2 x_n)|。λ_L > 0 才称"混沌型伪影"。
   ================================================================== *)

fM0 = rhsM0Nondim[#] &;
dtStab = {0.5, 1.5, 2.2, 2.5, 2.8};
nTrans = 2000; nKeep = 512;

classify[iter_] := Which[
  iter === "diverged", <|"behaviour" -> "diverged", "period" -> Missing[]|>,
  Max[Abs[iter - 1.]] < 1.*^-10, <|"behaviour" -> "converged to x* = 1", "period" -> 1|>,
  True, Module[{p = SelectFirst[Range[1, 64],
        Max[Abs[iter[[1 + # ;; -1]] - iter[[1 ;; -1 - #]]]] < 1.*^-9 &, Missing[]]},
    If[MissingQ[p], <|"behaviour" -> "aperiodic (no period <= 64)", "period" -> Missing[]|>,
      If[p == 1, <|"behaviour" -> "spurious fixed point x = " <> nf[First[iter], 6], "period" -> 1|>,
        <|"behaviour" -> "period-" <> ToString[p] <> " cycle", "period" -> p|>]]]];

lyapEuler[dt_] := Module[{iter = longRunIterates["Euler", fM0, 0.1, dt, nTrans, 20000]},
  If[iter === "diverged", Missing["diverged"], Mean[Log[Abs[1 + dt (1 - 2 iter)]]]]];

stabRows = Flatten[Table[
    Module[{iter = longRunIterates[m, fM0, 0.1, dt, nTrans, nKeep], cl},
      cl = classify[iter];
      <|"method" -> m, "dt" -> dt, "mu" -> If[m == "Euler", 1 + dt, Missing[]],
        "linearFactor" -> ampFactor[m, -dt],
        "behaviour" -> cl["behaviour"], "period" -> cl["period"],
        "values" -> If[iter === "diverged", {}, Union[Round[iter, 1.*^-6]][[;; UpTo[4]]]],
        "lyap" -> If[m == "Euler", lyapEuler[dt], Missing[]]|>],
    {m, methods}, {dt, dtStab}], 1];
Print["M0 large-step behaviour:"];
Scan[Print[#["method"], " dt=", #["dt"], "  R(-dt)=", nf[#["linearFactor"], 4], "  -> ",
    #["behaviour"], "  values ", #["values"],
    If[NumericQ[#["lyap"]], "  Lyapunov=" <> ToString[NumberForm[#["lyap"], 4]], ""]] &, stabRows];
exportCSV["T05_stability_M0", {"method", "dt", "mu_logistic_map", "linear_factor_R(-dt)", "long_run_behaviour",
    "period", "lyapunov_exponent"},
  {#["method"], #["dt"], #["mu"], #["linearFactor"], #["behaviour"], #["period"], #["lyap"]} & /@ stabRows /.
    Missing[___] -> "NA"];

(* 理论线性稳定界 *)
dtEulerM0 = maxStableStep["Euler", -1.];
dtRK4M0 = maxStableStep["RK4", -1.];
Print["Linear stability limit on M0 (lambda = -1): Euler dt < ", dtEulerM0, ", RK4 dt < ", dtRK4M0];

(* 轨道图：两种方法的长时间迭代值 vs Δt（数值伪影，不是种群动力学） *)
dtOrbit = Range[0.01, 3.2, 0.005];
orbitData[m_] := Module[{pts = {}, div = {}},
  (* 暂态步数：至少 5000 步且至少 τ = 200（临界附近收敛变慢，|R|^n 需要足够多步） *)
  Do[With[{it = longRunIterates[m, fM0, 0.1, dt, Max[5000, Ceiling[200/dt]], 120]},
      If[it === "diverged", AppendTo[div, dt], pts = Join[pts, {dt, #} & /@ Union[Round[it, 1.*^-7]]]]],
    {dt, dtOrbit}];
  <|"pts" -> pts, "diverged" -> div|>];
t0 = AbsoluteTime[];
orbitE = orbitData["Euler"]; orbitR = orbitData["RK4"];
Print["Orbit diagrams done in ", Round[AbsoluteTime[] - t0, 0.1], " s"];
firstNonConv[od_] := Min[Select[od["pts"], Abs[#[[2]] - 1] > 1.*^-6 &][[All, 1]]];
Print["First dt (grid 0.005) where long-run state != 1: Euler ", firstNonConv[orbitE],
  ", RK4 ", firstNonConv[orbitR]];
Print["First dt where iteration diverges: Euler ", Min[orbitE["diverged"]], ", RK4 ",
  If[orbitR["diverged"] === {}, "none <= 3.2", Min[orbitR["diverged"]]]];

(* ==================================================================
   Part B2. 稳定性：M3 基线共存点（稳定焦点）
   线性化特征值 λ = σ ± iω；Euler 稳定 ⇔ |1 + λΔt| < 1 ⇔ Δt < 2|σ|/|λ|^2。
   从平衡点附近（相对扰动 1e-4）出发，测偏离量每单位 τ 的增长率，对照 ln|R(λΔt)|/Δt。
   ================================================================== *)

{xsM3, ysM3} = {deB/(alB - deB qB), (1 - cB - deB/(alB - deB qB)) (1 + qB deB/(alB - deB qB))};
jM3 = jacobian2D[rhsM3Nondim[{xx, yy}, cB, qB, alB, deB], {xx, yy}] /. {xx -> xsM3, yy -> ysM3};
lamM3 = First[SortBy[Eigenvalues[jM3], -Im[#] &]];
dtEulerM3 = maxStableStep["Euler", lamM3];
dtRK4M3 = maxStableStep["RK4", lamM3];
Print["M3 baseline coexistence (x*, y*) = ", {xsM3, ysM3}, ", eigenvalues ", Eigenvalues[jM3]];
Print["M3 linear stability limit: Euler dt < ", dtEulerM3, " (tau) = ", dtEulerM3/pv["r"],
  " yr; RK4 dt < ", dtRK4M3, " (tau) = ", dtRK4M3/pv["r"], " yr"];

fM3 = rhsM3Nondim[#, cB, qB, alB, deB] &;
(* 偏离量用特征坐标的模 |w1|，w = V^-1 (state - eq)：线性化后 Euler/RK4 的步进矩阵与 J 共享特征向量，
   |w1| 每步精确乘以 |R(λΔt)|，没有欧氏范数在椭圆轨道上的周期起伏，拟合更干净。 *)
vInvM3 = Inverse[Transpose[Eigenvectors[jM3]]];
modalAmp[s_] := Abs[(vInvM3 . (s - {xsM3, ysM3}))[[1]]];
m3StabCase[m_, dt_] := Module[{x0 = {xsM3, ysM3} (1 + 1.*^-4 {1, -1}), T = 400., sol, dev, ts, fit, k0, lt},
  sol = integrateFixed[m, fM3, x0, T, dt];
  dev = modalAmp /@ sol[[2]];
  ts = sol[[1]];
  (* 增长率：对 log(偏离量) 在 τ ∈ [100, 400] 做线性拟合（偏离量保持在线性区间时有效） *)
  k0 = FirstPosition[ts, _?(# >= 100. &)][[1]];
  fit = Fit[Transpose[{ts[[k0 ;;]], Log[dev[[k0 ;;]]]}], {1, lt}, lt];
  <|"method" -> m, "dt" -> dt, "dt_over_limit" -> dt/If[m == "Euler", dtEulerM3, dtRK4M3],
    "predictedRate" -> Log[Abs[ampFactor[m, lamM3 dt]]]/dt, "measuredRate" -> Coefficient[fit, lt],
    "trueODErate" -> Re[lamM3], "maxDev" -> Max[dev[[k0 ;;]]], "minState" -> Min[sol[[2]]],
    "ts" -> ts, "dev" -> dev|>];
m3Stab = Join[
  m3StabCase["Euler", #] & /@ {0.05, 0.25, 0.3125, 0.5},
  m3StabCase["RK4", #] & /@ {0.5, 2.}];
Print["M3 perturbation growth rate per unit tau {method, dt, dt/limit, predicted, measured, true ODE, max dev}:"];
Scan[Print[{#["method"], #["dt"], nf[#["dt_over_limit"], 3], nf[#["predictedRate"], 5],
    nf[#["measuredRate"], 5], nf[#["trueODErate"], 5], sci[#["maxDev"]],
    "rel.diff " <> sci[Abs[#["measuredRate"]/#["predictedRate"] - 1]]}] &, m3Stab];
exportCSV["T05_stability_M3", {"method", "dt_tau", "dt_over_linear_limit", "predicted_rate", "measured_rate",
    "true_ode_rate", "max_deviation_tau100_400", "min_state_value"},
  {#["method"], #["dt"], #["dt_over_limit"], #["predictedRate"], #["measuredRate"], #["trueODErate"],
    #["maxDev"], #["minState"]} & /@ m3Stab];

(* 年步长（Δt = 1 yr = r·1 = 0.5 τ）的 Euler 在 M3 基线上：远离平衡点、从基线初值出发的非线性行为 *)
eulerAnnual = integrateFixed["Euler", fM3, {x0B, y0B}, 400., 0.5];
rk4Annual = integrateFixed["RK4", fM3, {x0B, y0B}, 400., 0.5];
refLong = NDSolveValue[{{xx'[t], yy'[t]} == fM3[{xx[t], yy[t]}], xx[0] == x0B, yy[0] == y0B}, {xx, yy},
  {t, 0, 400.}, Evaluate[refOpts[]]];
Print["Annual-step (dt = 0.5 tau) on M3 baseline, tail tau in [300,400]: x range Euler ",
  MinMax[Select[Transpose[eulerAnnual], #[[1]] >= 300 &][[All, 2, 1]]], ", RK4 ",
  MinMax[Select[Transpose[rk4Annual], #[[1]] >= 300 &][[All, 2, 1]]], ", NDSolve ",
  MinMax[refLong[[1]] /@ Range[300., 400., 0.5]], "; Euler min over run ", Min[eulerAnnual[[2]]]];

(* RK4 的假不动点：RK4 一步映射 Φ(x) = x 的全部实根（除 0 与 1 之外都是方法造成的，ODE 本身没有）
   RK4 在实轴上 R(z) > 0（四次多项式最小值约 0.27），所以越过线性界时 R(-Δt) 从 +1 穿出，
   x* = 1 不经倍周期、而是与一个假不动点交换稳定性。 *)
(* Φ(x) - x = Δt x (1 - x) Q(x, Δt)，Q 对 x 为 14 次多项式；Q 的实根就是假不动点。
   假不动点成对出现的位置：{Q = 0, ∂Q/∂x = 0}（Φ 的 saddle-node）。 *)
phiRK4 = Expand[rk4Step[fM0, xv, dv]];
qRK4 = Cancel[(phiRK4 - xv)/(dv xv (1 - xv))];
snRK4 = SortBy[{dv, xv} /. NSolve[{qRK4 == 0, D[qRK4, xv] == 0, 0 < dv < 3.2}, {xv, dv}, Reals,
    WorkingPrecision -> 30], First];
Print["RK4 spurious fixed points are born (saddle-node of the RK4 map) at {dt, x} = ", N[snRK4]];
rk4FixedPoints[dt_] := With[{sol = NSolve[(qRK4 /. dv -> dt) == 0, xv, Reals]}, If[sol === {}, {}, Sort[xv /. sol]]];
rk4SlopeAt[dt_, xs_] := D[phiRK4, xv] /. {dv -> dt, xv -> xs};
spuriousRows = Table[With[{fp = rk4FixedPoints[dt]},
    {dt, fp, rk4SlopeAt[dt, #] & /@ fp, rk4SlopeAt[dt, 1.]}], {dt, {2.7, 2.75, 2.785, 2.8, 3.0}}];
Scan[Print["RK4 dt=", #[[1]], ": spurious fixed points ", nf[#[[2]], 6], ", map slopes ", nf[#[[3]], 4],
    ", slope at x*=1 ", nf[#[[4]], 4]] &, spuriousRows];
(* 从 x0 = 0.1 出发，细网格上第一次停在假不动点的 Δt *)
onsetRK4 = SelectFirst[Range[2.70, 2.80, 0.0005],
  Abs[Last[longRunIterates["RK4", fM0, 0.1, #, 20000, 3]] - 1] > 1.*^-6 &];
Print["From x0 = 0.1, RK4 first settles on a spurious fixed point at dt = ", onsetRK4, " (grid 0.0005)"];
exportCSV["T05_rk4_spurious", {"quantity", "value"}, Join[
  {{"saddle-node dt (birth of spurious fixed points)", N[snRK4[[1, 1]]]},
   {"saddle-node x", N[snRK4[[1, 2]]]},
   {"linear stability limit of x*=1 (R(-dt)=1)", dtRK4M0},
   {"first dt from x0=0.1 that settles on spurious point (grid 0.0005)", onsetRK4}},
  {"dt=" <> ToString[#[[1]]] <> " spurious fixed points; map slopes", ToString[{#[[2]], #[[3]]}]} & /@ spuriousRows]];

(* 年步长 Euler 的振荡是否饱和：更长时间（τ = 2000）比较两个尾段的振幅 *)
eulerAnnualLong = integrateFixed["Euler", fM3, {x0B, y0B}, 2000., 0.5];
tailRange[sol_, {a_, b_}] := MinMax[Select[Transpose[sol], a <= #[[1]] <= b &][[All, 2, 1]]];
Print["Euler annual step, x range tau in [1000,1200]: ", tailRange[eulerAnnualLong, {1000, 1200}],
  "; [1800,2000]: ", tailRange[eulerAnnualLong, {1800, 2000}], "; min of x,y over run: ", Min[eulerAnnualLong[[2]]]];
exportCSV["T05_M3_annual_step", {"quantity", "value"}, {
  {"Euler dt=0.5 tau x range tau 300-400", ToString[tailRange[eulerAnnual, {300, 400}]]},
  {"RK4 dt=0.5 tau x range tau 300-400", ToString[tailRange[rk4Annual, {300, 400}]]},
  {"NDSolve x range tau 300-400", ToString[MinMax[refLong[[1]] /@ Range[300., 400., 0.5]]]},
  {"Euler dt=0.5 tau x range tau 1000-1200", ToString[tailRange[eulerAnnualLong, {1000, 1200}]]},
  {"Euler dt=0.5 tau x range tau 1800-2000", ToString[tailRange[eulerAnnualLong, {1800, 2000}]]},
  {"Euler dt=0.5 tau min(x,y) over run", Min[eulerAnnualLong[[2]]]}}];

(* ==================================================================
   Figures
   ================================================================== *)

colE = RGBColor[0.12, 0.47, 0.71]; colR = RGBColor[0.85, 0.37, 0.01];
caseMarker = <|"M0" -> "\[FilledCircle]", "M1crit" -> "\[FilledSquare]", "M3" -> "\[FilledUpTriangle]"|>;
convPts[cn_, m_, key_] := {#[key], #["error"]} & /@ Select[conv, #["case"] == cn && #["method"] == m &];
sty[m_, cn_] := Directive[If[m == "Euler", colE, colR], AbsoluteThickness[1.3],
  Switch[cn, "M0", Dashing[{}], "M1crit", Dashing[{0.02, 0.01}], "M3", Dashing[{0.005, 0.01}]]];
legendItems = Flatten[Table[m <> ", " <> cases[cn, "label"], {m, methods}, {cn, Keys[cases]}]];
convPlot[key_, xlabel_, title_, guides_, extra___] := ListLogLogPlot[
  Flatten[Table[convPts[cn, m, key], {m, methods}, {cn, Keys[cases]}], 1],
  Joined -> True, PlotMarkers -> Flatten[Table[{caseMarker[cn], 9}, {m, methods}, {cn, Keys[cases]}], 1],
  PlotStyle -> Flatten[Table[sty[m, cn], {m, methods}, {cn, Keys[cases]}]],
  Epilog -> guides,
  PlotLegends -> Placed[LineLegend[legendItems, LegendLayout -> {"Column", 2}, LabelStyle -> 10], Below],
  FrameLabel -> {xlabel, "max error on \[Tau] grid (dimensionless)"}, PlotLabel -> title,
  PlotRange -> {{Automatic, Automatic}, {1.*^-17, 1}}, extra, Evaluate[Sequence @@ $plotStyle]];

(* 参考斜率线；标签放在线段中点下方 *)
slopeGuide[p_, {x1_, x2_}, y1_, lab_] := {GrayLevel[0.35], Dashed, AbsoluteThickness[1],
  Line[{{Log[x1], Log[y1]}, {Log[x2], Log[y1] + p (Log[x2] - Log[x1])}}],
  Text[Style[lab, 10, GrayLevel[0.3]], {(Log[x1] + Log[x2])/2, Log[y1] + p (Log[x2] - Log[x1])/2}, {-1, 1.5}]};
figConv = convPlot["dt", "step size \[CapitalDelta]\[Tau] (dimensionless; 1 \[Tau] = 2 yr)",
  "T05: global error vs step size",
  {slopeGuide[1, {2.^-12, 2.^-2}, 1.*^-5, "slope 1"], slopeGuide[4, {2.^-9, 2.^-3}, 1.*^-15, "slope 4"]}];

(* T12 定稿：原图在 GraphicsRow 中被裁掉了 y 轴标签、小标题顶部和右端刻度；改为固定 ImagePadding，并加总标题 *)
figCost = Labeled[GraphicsRow[{
   convPlot["rhsEvals", "right-hand-side evaluations", "error vs work", {}, ImagePadding -> {{85, 25}, {50, 30}}, ImageSize -> 540],
   convPlot["runtime", "run time (s, RepeatedTiming)", "error vs run time", {}, ImagePadding -> {{85, 25}, {50, 30}}, ImageSize -> 540]},
  Spacings -> 10],
  Style["T05: cost of reaching a given accuracy, Euler vs RK4 (left: right-hand-side evaluations; right: wall-clock time)", 13, FontFamily -> "Helvetica"], Top];

(* 稳定性时间序列 *)
stabPanel[dt_] := Module[{e = integrateFixed["Euler", fM0, 0.1, 60. - Mod[60., dt], dt],
    r = integrateFixed["RK4", fM0, 0.1, 60. - Mod[60., dt], dt], mu = 1 + dt},
  Show[
    Plot[exactM0[t], {t, 0, 60}, PlotStyle -> Directive[Black, AbsoluteThickness[1.5]]],
    ListLinePlot[{Transpose[e], Transpose[r]}, PlotStyle -> {colE, colR}, PlotMarkers -> {Automatic, 5}],
    PlotRange -> {{0, 60}, {-0.05, 1.5}}, FrameLabel -> {"\[Tau]", "x = N/K"},
    PlotLabel -> Style[Row[{"\[CapitalDelta]\[Tau] = ", dt, "   (Euler \[Congruent] logistic map, \[Mu] = ", mu, ")"}], 11],
    Evaluate[Sequence @@ $plotStyle], ImageSize -> 330]];
figStab = Column[{
   Grid[Partition[stabPanel /@ dtStab, UpTo[3]], Spacings -> {1, 1}],
   SwatchLegend[{Black, colE, colR}, {"exact ODE solution", "Euler", "RK4"}, LegendLayout -> "Row"]},
  Alignment -> Center];
figStab = Labeled[figStab, Style["T05: Euler and RK4 on x' = x(1 - x) with large steps (oscillations are numerical artefacts)", 13,
    FontFamily -> "Helvetica"],
  Top];

(* 轨道图 *)
orbitPlot[od_, m_, col_, lim_, extra_: {}] := ListPlot[od["pts"], PlotStyle -> Directive[col, PointSize[0.003]],
  PlotRange -> {{0, 3.2}, {0, 1.6}}, FrameLabel -> {"step size \[CapitalDelta]\[Tau]", "long-run iterates of x"},
  PlotLabel -> m <> ": long-run values (true ODE: always x \[RightArrow] 1)",
  Epilog -> {GrayLevel[0.4], Dashed, Line[{{lim, 0}, {lim, 1.6}}],
    Text[Style[Row[{"linear limit ", NumberForm[lim, {4, 3}]}], 10], {lim, 1.5}, {1.1, 0}],
    If[od["diverged"] =!= {}, {Red, AbsoluteThickness[3], Line[{{Min[od["diverged"]], 0.01}, {3.2, 0.01}}],
      Text[Style["diverges", 10, Red], {Min[od["diverged"]], 0.06}, {1.1, 0}]}, {}],
    extra},
  Evaluate[Sequence @@ $plotStyle], ImageSize -> 480];
figOrbit = GraphicsRow[{orbitPlot[orbitE, "Euler", colE, dtEulerM0],
    orbitPlot[orbitR, "RK4", colR, dtRK4M0, {GrayLevel[0.4], Dotted, Line[{{snRK4[[1, 1]], 0}, {snRK4[[1, 1]], 1.6}}],
      Text[Style[Column[{"spurious fixed points", Row[{"appear at ", NumberForm[N[snRK4[[1, 1]]], {4, 3}]}]},
        Alignment -> Right], 10], {snRK4[[1, 1]], 0.3}, {1.05, 0}]}]},
  ImageSize -> 1000, Spacings -> 10];

(* M3 平衡点附近扰动的演化 *)
m3StabPlot = ListLogPlot[
  Transpose[{#["ts"], #["dev"]}][[1 ;; -1 ;; Max[1, Round[0.5/#["dt"]]]]] & /@ m3Stab,
  Joined -> True, PlotStyle -> (Directive[#, AbsoluteThickness[1.4]] & /@
    {Lighter[colE, 0.6], Lighter[colE, 0.3], colE, Darker[colE, 0.4], colR, Darker[colR, 0.3]}),
  PlotLegends -> Placed[LineLegend[(#["method"] <> ", \[CapitalDelta]\[Tau] = " <> ToString[#["dt"]] <>
      " (" <> ToString[NumberForm[#["dt_over_limit"], 2]] <> " \[Times] limit)") & /@ m3Stab, LabelStyle -> 10], After],
  FrameLabel -> {"\[Tau] (dimensionless; 1 \[Tau] = 2 yr)", "perturbation amplitude |w| (eigen-coordinates)"},
  PlotLabel -> Row[{"T05: perturbation at the M3 coexistence point (Euler limit \[CapitalDelta]\[Tau] = ",
    NumberForm[dtEulerM3, 3], ")"}],
  PlotRange -> All, Evaluate[Sequence @@ $plotStyle], ImageSize -> 700];

figAnnual = Show[
  ParametricPlot[Through[refLong[t]], {t, 0, 400}, PlotStyle -> Directive[Black, AbsoluteThickness[1.6]], PlotPoints -> 400],
  ListLinePlot[Transpose[eulerAnnual[[2]]][[{1, 2}]] // Transpose, PlotStyle -> Directive[colE, AbsoluteThickness[0.8]]],
  ListPlot[rk4Annual[[2]][[1 ;; -1 ;; 4]], PlotStyle -> Directive[colR, PointSize[0.008]]],
  Graphics[{Black, Disk[{xsM3, ysM3}, 0.006]}],
  PlotRange -> {{0, 0.75}, {0, 1.6}}, AspectRatio -> 0.8,
  FrameLabel -> {"x = N/K", "y = aP/r"},
  PlotLabel -> "T05: M3 baseline with a 1-year step (\[CapitalDelta]\[Tau] = 0.5), \[Tau] \[Element] [0, 400]",
  Epilog -> Inset[SwatchLegend[{Black, colE, colR}, {"NDSolve (reference)", "Euler, 1-yr step", "RK4, 1-yr step (every 4th point)"},
     LabelStyle -> 10], Scaled[{0.97, 0.97}], {Right, Top}],
  Evaluate[Sequence @@ $plotStyle]];
exportFig["T05_M3_annual_step_phase", figAnnual];
exportFig["T05_convergence", figConv];
exportFig["T05_cost", figCost];
exportFig["T05_large_step_timeseries", figStab];
exportFig["T05_orbit_diagram_step", figOrbit];
exportFig["T05_M3_euler_stability", m3StabPlot];
Print["T05 figures exported."];
