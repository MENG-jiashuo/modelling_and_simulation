(* ::Package:: *)
(* src/tools/build_nb01.wl — 生成并执行 notebooks/01_M0_M1_M1b.nb
   notebook 只负责加载 src/ 的代码并展示结果；计算逻辑全部在 src/。
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/tools/build_nb01.wl *)

root = ParentDirectory[DirectoryName[$InputFileName], 2];
nbPath = FileNameJoin[{root, "notebooks", "01_M0_M1_M1b.nb"}];

txt[s_String] := Cell[s, "Text"];
in[s_String] := Cell[s, "Input"];
sec[s_String] := Cell[s, "Section"];

cells = {
  Cell["01 \[LongDash] M0, M1 and M1b: logistic growth, constant control, predator-pit hysteresis", "Title"],
  txt["Project: Modelling Wild Boar Population Management under Predator Recovery Scenarios in Henan (DESE71019). This notebook covers the system diagram (T12, core figure 1), tasks T01 (parameters), T03 (M0/M1), T04 (non-dimensionalisation) and T08b (M1b hysteresis). All model and analysis code lives in src/*.wl; this notebook loads it, runs the experiment scripts and displays the results. Run it top to bottom from a fresh kernel. Figures are exported to figures/ and numbers to results/."],

  sec["0. Setup"],
  in["$projectRoot = ParentDirectory[NotebookDirectory[]];\nGet[FileNameJoin[{$projectRoot, \"src\", \"init.wl\"}]];\n{$Version, numerics[\"seed\"]}"],

  sec["1. System boundary and model relations (T12, core figure 1)"],
  txt["What: one diagram of what is inside the model and what is not (spec.md \[Section]2.1\[Dash]2.2): two state variables (wild boar N in head, one representative large predator P, the North China leopard as ecological background), the flows between them (net logistic growth, predation with a saturating functional response, conversion to leopard gain, leopard mortality, human removal u N), the predator-arrival scenario P(0) = P0, and a list of processes outside the boundary.\nPrediction: the five flows written on the diagram add up exactly to the model equations in src/models.wl: growth \[Minus] removal \[Minus] predation = dN/dt and gain \[Minus] mortality = dP/dt for M3; setting h = 0 gives M2 and P = 0 gives M1.\nResult: the symbolic differences are {0, 0} (M3), {0, 0} (M2) and 0 (M1), so the diagram and the code describe the same model."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T12_system_diagram.wl\"}]];"],
  in["Dataset[AssociationThread[{\"check\", \"result\", \"detail\"}, #] & /@ checksT12d]"],
  in["figSystem"],

  sec["2. Parameters and dimensionless groups (T01)"],
  txt["What: the single parameter table (src/params.wl) with value, unit, source and plausible range. Values marked \"scenario\" are assumptions or order-of-magnitude reasoning, not measurements; see the note field of each entry. Wild boar r is anchored below by Servanty et al. (2011): asymptotic \[Lambda] = 1.242 (lightly hunted) and 1.115 (heavily hunted), i.e. ln \[Lambda] = 0.217 and 0.109 per year including hunting mortality. N0 = 7000 is the Luanchuan estimate reported by Xinhua (2024). K is back-calculated by assuming N0 is the M1 equilibrium under the current control u0."],
  in["paramTable[]"],
  in["nondimGroups[]"],
  in["Column[Values[refs]]"],

  sec["3. M0 and M1: analytic check, equilibria and the c = 1 threshold (T03)"],
  txt["What: compare NDSolve with the M0 analytic solution; scan c = u/r for M1 and compare long-run states and relaxation rates with the equilibria and eigenvalues.\nPrediction: error at the level of the solver tolerance; x* = 1 \[Minus] c for c < 1 and x* = 0 for c \[GreaterEqual] 1; eigenvalue \[Minus]|1 \[Minus] c| at the stable equilibrium (transcritical bifurcation at c = 1); at c = 1 the decay is algebraic, x(\[Tau]) = x0/(1 + x0 \[Tau]).\nResult: with PrecisionGoal 12, AccuracyGoal 14 and InterpolationOrder \[Rule] All the maximum error is 7.3\[Times]10^-12 K. Default NDSolve gives 1.6\[Times]10^-7 K on a dense grid but 2.7\[Times]10^-8 K at its own steps: the default dense-output interpolation, not the step error, dominates. Long-run scan: |x_end \[Minus] x*| \[LessEqual] 1.4\[Times]10^-16 for |c \[Minus] 1| \[GreaterEqual] 0.05; at c = 1, x(2000) = 4.9964\[Times]10^-4, equal to x0/(1 + x0 \[Tau]). Fitted relaxation rates match |1 \[Minus] c| within 0.21% for 149 values of c (critical slowing down at c = 1)."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T03_M0_M1.wl\"}]];"],
  in["Column[{figM0a, figM0b}, Spacings -> 2]"],
  in["figM1bif"],
  in["figM1rate"],
  in["figM1ts"],

  sec["4. Non-dimensionalisation, unit and degeneracy checks (T04)"],
  txt["What: substitute N = K x(r t), P = (r/a) y(r t) into the dimensional M1, M3 and M1b equations and check symbolically that they reduce to the dimensionless forms with c = u/r, q = a h K, \[Alpha] = e a K/r, \[Delta] = m/r; check units of every additive term; check the degenerate limits (q = 0 \[Rule] M2, y = 0 \[Rule] M1, c = 0 \[Rule] M0, h = 0 \[Rule] M2); verify the equilibrium formulas in design.md and the transformation of the harvest metric H; compare dimensional and dimensionless numerical solutions on the same time grid.\nPrediction: all checks pass; numerical difference at solver-tolerance level.\nResult: 31/31 checks pass; dimensional vs dimensionless maximum difference 1.6\[Times]10^-15 K (M1) and 2.4\[Times]10^-14 K (M1b)."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T04_nondim.wl\"}]];"],
  in["Dataset[AssociationThread[{\"check\", \"pass\", \"detail\"}, #] & /@ checks]"],

  sec["5. M1b: fixed predator density, saddle-node and hysteresis (T08b)"],
  txt["What: branch model M1b, x' = x(1 \[Minus] x) \[Minus] c x \[Minus] x y0/(1 + q x), in which the leopard density y0 = a P0/r is held fixed (predator dynamics slow or externally maintained). Quasi-static up- and down-scans of y0 (step 0.001, each step integrated for \[Tau] = 4000 from the previous end state plus a 10^-6 kick, because x = 0 is invariant), analytic branches, and eigenvalues at every scan end point.\nPrediction: x = 0 is stable iff y0 > 1 \[Minus] c (transcritical point y_TC); when q(1 \[Minus] c) > 1 a saddle-node at y_SN = (1 + q(1 \[Minus] c))^2/(4q) with fold at x_p = (q(1 \[Minus] c) \[Minus] 1)/(2q); bistability and hysteresis for y_TC < y0 < y_SN; no hysteresis when q(1 \[Minus] c) \[LessEqual] 1.\nResult: q = 3, c = 0: up-scan jump at y0 = 1.334 (theory 4/3, error 6.7\[Times]10^-4); down-scan jump at 0.998 (theory 1; delayed by 0.002 because of critical slowing down, matching the two end points flagged as unconverged by the eigenvalue check); loop width 0.336 vs 0.333. q = 3, c = 0.3: 0.801 vs 0.8008 and 0.698 vs 0.7. q = 0.5: up- and down-scans agree to 3.8\[Times]10^-15 away from y0 = 1, so no hysteresis. With baseline scales the c = 0 bistable window corresponds to P0 \[TildeTilde] 33\[Dash]44 leopards. Caveat: M1b is listed in CLAUDE.md but not yet in docs/design.md v1.2."],
  in["Get[FileNameJoin[{$projectRoot, \"src\", \"experiments\", \"T08b_M1b_hysteresis.wl\"}]];"],
  in["figMain"],
  in["figCtrl"],
  in["figBi"]
};

nb = Notebook[cells, StyleDefinitions -> "Default.nb", WindowSize -> {1100, 900}];
Export[nbPath, nb, "NB"];
Print["Written (unevaluated): ", nbPath];

(* 执行：在内核中逐格求值，把 Print 与输出写成 Print/Output 单元。
   注：UsingFrontEnd + NotebookEvaluate 在 wolframscript 下会死锁（内核与前端互相等待），所以不用。
   NotebookDirectory[] 在脚本中无定义，这里临时让它返回 notebooks/ 目录。 *)
evalCells[cl_List] := Module[{out = {}, printed, res},
  Do[
    If[MatchQ[cell, Cell[_String, "Input", ___]],
      printed = {};
      res = Block[{Print = Function[Null, AppendTo[printed, Row[{##}]], HoldAll],
                   NotebookDirectory = (FileNameJoin[{root, "notebooks"}] <> $PathnameSeparator &)},
        ToExpression[cell[[1]]]];
      AppendTo[out, cell];
      Scan[AppendTo[out, Cell[BoxData[ToBoxes[#, StandardForm]], "Print"]] &, printed];
      If[res =!= Null, AppendTo[out, Cell[BoxData[ToBoxes[res, StandardForm]], "Output"]]],
      AppendTo[out, cell]],
    {cell, cl}];
  out];

t0 = AbsoluteTime[];
evaluated = evalCells[cells];
Export[nbPath, Notebook[evaluated, StyleDefinitions -> "Default.nb", WindowSize -> {1100, 900}], "NB"];
Print["Evaluated notebook written: ", nbPath, "  (", Round[AbsoluteTime[] - t0, 0.1], " s, ",
  Round[FileByteCount[nbPath]/10.^6, 0.01], " MB)"];
