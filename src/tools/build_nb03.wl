(* ::Package:: *)
(* src/tools/build_nb03.wl — 生成并执行 notebooks/03_M2_M3.nb（T06、T07）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/tools/build_nb03.wl *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "nbtools.wl"}]];

cells = {
  Cell["03 \[LongDash] M2 and M3: predator\[Dash]prey models with control (T06, T07)", "Title"],
  txt["Project: Modelling Wild Boar Population Management under Predator Recovery Scenarios in Henan (DESE71019). This notebook covers T06 (M2, linear predation) and T07 (M3, Holling type II predation). Dimensionless variables x = N/K, y = aP/r, \[Tau] = r t; groups c = u/r, q = a h K, \[Alpha] = e a K/r, \[Delta] = m/r (design.md \[Section]3). Baseline: c = 0.3, q = 3, \[Alpha] = 3, \[Delta] = 0.4, starting from N0 = 7000 boar and P0 = 2 leopards (x0 = 0.7, y0 = 0.06). All parameter values are scenario values (src/params.wl). Every claim below is checked against eigenvalues and long integrations; the full parameter scans (E1/E3, Hopf in K) belong to T08."],

  sec["0. Setup"],
  setupCell,

  sec["1. M2: linear predation (T06)"],
  txt["What: x' = x(1 \[Minus] c \[Minus] x \[Minus] y), y' = y(\[Alpha]x \[Minus] \[Delta]). Symbolic equilibria and Jacobian, a Dulac function, numerical checks of positivity, boundedness, the P(0) = 0 limit, the predator invasion rate and the persistence threshold, and oscillation frequency/decay measured from successive maxima of x along the trajectory.\nPrediction: coexistence point (\[Delta]/\[Alpha], 1 \[Minus] c \[Minus] \[Delta]/\[Alpha]) = (0.1333, 0.5667), feasible iff \[Alpha](1 \[Minus] c) > \[Delta] (equivalently e a N_b > m); trace \[Minus]x* < 0 and determinant \[Alpha]x*y* > 0, so it is stable whenever feasible; baseline eigenvalues \[Minus]0.0667 \[PlusMinus] 0.4714 i; Dulac function 1/(xy) gives divergence \[Minus]1/y < 0, so no limit cycles; invasion rate at the predator-free state \[Alpha](1 \[Minus] c) \[Minus] \[Delta] = 1.7; predator persistence requires c < 1 \[Minus] \[Delta]/\[Alpha] = 0.8667.\nResult: 18/18 checks pass. Measured \[Omega] = 0.471409 and \[Sigma] = \[Minus]0.0666745 from 15 maxima (relative differences 10^-5 and 1.2\[Times]10^-4). With P(0) = 0 the boar trajectory equals the M1 solution exactly. The measured invasion rate matches \[Alpha] max(1 \[Minus] c, 0) \[Minus] \[Delta] for 29 values of c (maximum difference 2.85\[Times]10^-7; the first run with AccuracyGoal 14 gave 1.8\[Times]10^-6 because y \[TildeTilde] 10^-8 needs a smaller absolute tolerance). c = 0.85 gives coexistence and c = 0.9 predator loss, on either side of 0.8667. Within the 30-year window the baseline boar population falls to a minimum of 279 head at 13.2 years while the predator peaks at 50.5 leopards at 6.5 years."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T06_M2.wl\"}]];"],
  in["Dataset[AssociationThread[{\"check\", \"result\", \"detail\"}, #] & /@ checksM2]"],
  in["figPhaseM2"],
  in["figTsM2"],
  in["figInvM2"],

  sec["2. M3: saturating (Holling II) predation (T07)"],
  txt["What: x' = x(1 \[Minus] c \[Minus] x) \[Minus] xy/(1 + qx), y' = y(\[Alpha]x/(1 + qx) \[Minus] \[Delta]). Symbolic equilibrium and Jacobian, the Hopf condition in c, the h = 0 limit (symbolic and numerical), numerical equivalence of the dimensional and dimensionless equations, the baseline focus, and the c = 0 (no control) case.\nPrediction: x* = \[Delta]/(\[Alpha] \[Minus] \[Delta]q) = 0.2222 independent of c; J22 = 0 and det > 0 when feasible, so stability changes only when the trace vanishes, i.e. when x* equals the hump of the boar nullcline x_p = (q(1 \[Minus] c) \[Minus] 1)/(2q): c_H = 1 \[Minus] (1 + 2qx*)/q = 2/9. At c = 0.3, x_p = 0.183 < x*: stable focus with eigenvalues \[Minus]0.0156 \[PlusMinus] 0.338 i and decay time about 128 years. At c = 0, x_p = 0.333 > x*: unstable focus, hence (Poincar\[EAcute]\[Dash]Bendixson, bounded orbits) an attracting limit cycle. h = 0 reproduces M2; dimensional and dimensionless solutions agree to solver tolerance.\nResult: 21/21 checks pass. Re \[Lambda] = +0.0020, \[Minus]2.8\[Times]10^-17, \[Minus]0.0020 at c_H \[Minus] 0.01, c_H, c_H + 0.01, with d(trace)/dc = \[Minus]qx*/(1 + qx*) \[NotEqual] 0. At c = 0.3 the frequency and decay rate measured from 48 maxima agree with the eigenvalue (relative 6\[Times]10^-6 and 5\[Times]10^-4); at the 30-year horizon the state is still 347 boar below and 14.6 leopards above the equilibrium, so the window shows a transient. At c = 0 trajectories started inside (equilibrium + 10^-6) and outside (baseline start) converge to the same closed orbit (relative difference 9\[Times]10^-12), successive periods agree to 2\[Times]10^-10, and a WorkingPrecision-24 rerun changes period and extrema by 2\[Times]10^-11: an attracting limit cycle, not a transient or solver artefact. Its period is 34.9 years, with N between 334 and 7010 head and P between 13 and 79 leopards. h = 0 trajectories coincide with M2; dimensional versus dimensionless difference 2.1\[Times]10^-12."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T07_M3.wl\"}]];"],
  in["Dataset[AssociationThread[{\"check\", \"result\", \"detail\"}, #] & /@ checksM3]"],
  in["figPhaseB"],
  in["figPhase0"],
  in["figTs3"]
};

buildNotebook["03_M2_M3.nb", cells];
