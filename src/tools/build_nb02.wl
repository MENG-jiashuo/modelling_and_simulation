(* ::Package:: *)
(* src/tools/build_nb02.wl — 生成并执行 notebooks/02_numerics.nb（T05）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/tools/build_nb02.wl *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "nbtools.wl"}]];

cells = {
  Cell["02 \[LongDash] Numerical methods: self-written Euler and RK4 (T05)", "Title"],
  txt["Project: Modelling Wild Boar Population Management under Predator Recovery Scenarios in Henan (DESE71019). This notebook covers task T05: fixed-step Euler and classical fourth-order Runge\[Dash]Kutta (RK4) written from the standard formulas in src/integrators.wl, their convergence order, linear and nonlinear stability, and cost. Production simulations elsewhere use NDSolve; the self-written methods are used here to quantify accuracy and to show which oscillations are numerical artefacts. All computation is in src/experiments/T05_numerics.wl (about 2.5 minutes, mostly repeated timing). Run top to bottom from a fresh kernel."],

  sec["0. Setup"],
  setupCell,

  sec["1. The two integrators"],
  txt["What: one step of each method for an autonomous system x' = f(x), where x may be a scalar or a list. Euler: x + \[CapitalDelta]t f(x), one right-hand-side (RHS) evaluation per step. RK4: four stages k1\[Ellipsis]k4 combined with weights 1/6, 1/3, 1/3, 1/6, four RHS evaluations per step. On the linear test equation z' = \[Lambda]z one step multiplies z by R(\[Lambda]\[CapitalDelta]t), with R(w) = 1 + w (Euler) and R(w) = 1 + w + w^2/2 + w^3/6 + w^4/24 (RK4); a mode is damped iff |R| < 1."],
  in["Column[{Definition[eulerStep], Definition[rk4Step], Definition[ampFactor]}]"],

  sec["2. Convergence order (step halving)"],
  txt["What: three representative cases, integrated with \[CapitalDelta]\[Tau] = 2^-1 \[Ellipsis] 2^-14: M0 logistic (x0 = 0.1, \[Tau] \[LessEqual] 10, analytic solution), M1 at the transcritical point c = 1 (algebraic decay, analytic solution x0/(1 + x0 \[Tau])), and M3 at baseline parameters over the 30-year window (reference solution from NDSolve with WorkingPrecision 32, checked against WorkingPrecision 40). Error = maximum over the common grid \[Tau] = 0, 0.5, 1, \[Ellipsis] in dimensionless variables, so boar and predator errors are on the same scale. The fitting range was fixed before the run: \[CapitalDelta]\[Tau] \[LessEqual] 1/8 and error \[GreaterEqual] 10^-12.\nPrediction: log-log slopes 1 (Euler) and 4 (RK4); RK4 reaches a round-off plateau near 10^-15.\nResult: Euler slopes 0.999, 1.005, 1.000; RK4 slopes 3.983, 3.994, 4.002 (M0, M1 at c = 1, M3). The RK4 plateau is 2.0\[Times]10^-15, 7.2\[Times]10^-16 and 4.2\[Times]10^-15; below \[CapitalDelta]\[Tau] \[TildeTilde] 10^-3 the error no longer decreases, as expected from accumulated round-off."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T05_numerics.wl\"}]];"],
  in["figConv"],
  in["Dataset[KeyValueMap[<|\"case\" -> #1[[1]], \"method\" -> #1[[2]], \"slope\" -> #2[\"slope\"], \"points\" -> #2[\"nFit\"]|> &, slopes]]"],

  sec["3. Cost: error versus work and run time"],
  txt["What: right-hand-side evaluations counted with a counter wrapped around f (not assumed), and wall-clock time from RepeatedTiming (trimmed mean of repeated runs, because single short timings are noisy). Same machine and implementation for both methods.\nPrediction: 1 and 4 RHS evaluations per step; for the same accuracy RK4 needs far fewer evaluations.\nResult: measured 1 and 4 evaluations per step. To reach an error of 10^-3 on M0, Euler needs about 1252 evaluations and RK4 about 80; for 10^-6 RK4 needs 233, while Euler does not reach it within the tested steps (extrapolated about 1.3\[Times]10^6). One RK4 step costs about 7 times an Euler step in run time (more than 4 because of the stage combination overhead), yet RK4 is far cheaper at equal accuracy."],
  in["figCost"],
  in["TableForm[costTable, TableHeadings -> {None, {\"case\", \"target error\", \"Euler RHS evals\", \"RK4 RHS evals\"}}]"],

  sec["4. Stability with large steps on x' = x(1 \[Minus] x)"],
  txt["What: long-run behaviour of both methods on the M0 equation (true solution always tends to x* = 1, eigenvalue \[Lambda] = \[Minus]1) for large steps; Lyapunov exponent of the Euler iteration; orbit diagram over \[CapitalDelta]\[Tau]; real fixed points of the RK4 one-step map.\nPrediction: Euler is exactly the logistic map with \[Mu] = 1 + \[CapitalDelta]\[Tau]: convergence for \[CapitalDelta]\[Tau] < 2, period 2 from \[CapitalDelta]\[Tau] = 2, period 4 near 2.449, irregular behaviour near 2.57, divergence above 3. RK4 is linearly stable at x* = 1 for \[CapitalDelta]\[Tau] < 2.785.\nResult: Euler matches the prediction (period 2 at 2.2, period 4 at 2.5, Lyapunov exponent +0.434 at 2.8, divergence from 3.005). RK4 differs from the prediction: its one-step map acquires a pair of spurious fixed points at \[CapitalDelta]\[Tau] = 2.7457 (a saddle-node of the map), below the linear limit, and from x0 = 0.1 it settles on the spurious stable point for \[CapitalDelta]\[Tau] \[GreaterEqual] 2.746 (x = 0.871 at \[CapitalDelta]\[Tau] = 2.8). Because R(w) > 0 on the real axis, RK4 does not period-double; x* = 1 exchanges stability with the spurious point instead. All of these are artefacts of the discretisation, not population dynamics."],
  in["figStab"],
  in["Dataset[KeyDrop[#, \"values\"] & /@ stabRows]"],
  in["figOrbit"],
  in["{\"RK4 saddle-node of spurious fixed points {dt, x}\" -> N[snRK4], \"from x0 = 0.1 first spurious at dt\" -> onsetRK4}"],

  sec["5. Stability at the M3 coexistence point and a one-year step"],
  txt["What: the M3 baseline coexistence point is a stable focus with eigenvalues \[Lambda] = \[Minus]0.01556 \[PlusMinus] 0.33827 i. Linear stability of the discretisation needs |R(\[Lambda]\[CapitalDelta]\[Tau])| < 1. A small perturbation (10^-4) is followed for \[Tau] = 400 and its growth rate (in eigen-coordinates) is compared with ln|R(\[Lambda]\[CapitalDelta]\[Tau])|/\[CapitalDelta]\[Tau]. Then the full baseline trajectory is integrated with a one-year step (\[CapitalDelta]\[Tau] = 0.5).\nPrediction: Euler limit \[CapitalDelta]\[Tau] = 2|Re \[Lambda]|/|\[Lambda]|^2 = 0.271 (0.54 yr); RK4 limit about 8.58. Above the Euler limit a perturbation grows although the ODE equilibrium is stable.\nResult: measured growth rates agree with the prediction to a relative difference between 10^-7 and 7\[Times]10^-5 for all six runs. With a one-year step, Euler settles on a bounded spurious oscillation (x between 0.100 and 0.415, the same amplitude at \[Tau] \[TildeTilde] 1000 and \[Tau] \[TildeTilde] 2000), whereas NDSolve and RK4 with the same step stay within 0.2208\[Dash]0.2236 and converge slowly. A yearly-step Euler version of M3 would therefore show oscillations that the continuous model does not have; this is separate from the discrete-generation model M5."],
  in["m3StabPlot"],
  in["Dataset[KeyDrop[#, {\"ts\", \"dev\"}] & /@ m3Stab]"],
  in["figAnnual"]
};

buildNotebook["02_numerics.nb", cells];
