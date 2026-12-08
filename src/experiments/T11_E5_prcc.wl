(* ::Package:: *)
(* src/experiments/T11_E5_prcc.wl — T11 补充：参数敏感性的偏秩相关系数（PRCC），报告图 13
   运行：在仓库根目录，先运行 T11_E5_ensemble.wl（生成 results/T11_samples.csv、T11_runs.csv），再
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T11_E5_prcc.wl
   背景：报告草稿里的 PRCC 图由组员在仓库外画出；这里用同一批 T11 数据在 Mathematica 中重算，使图和数字可在仓库中复现。
   做法：
   - 数据：T11 的 1000 个参数样本，M3 组（P0 = 2），u = 0.15 /yr；不重新积分。
   - 输出量：是否达标（第 20–30 年 N 始终 <= 3500），0/1 变量。
   - PRCC：参数与输出量都做秩变换（并列取平均秩）；对每个参数，把它和输出量分别对其余 5 个参数的秩做线性回归（含常数项），
     两组残差的 Pearson 相关即为 PRCC（方法见 Marino et al. 2008, J. Theor. Biol. 254:178–196）。
   - 不确定性：bootstrap（2000 次有放回重抽样，SeedRandom[2026]）的 2.5% / 97.5% 分位；t 检验，自由度 n − 2 − 5。
   预测见 docs/progress.md（2026-12-08 · T11 补充：PRCC）。只整理数值，不写管理结论（CLAUDE.md §9）。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];
SeedRandom[numerics["seed"]];

uSel = 0.15; targetP = 3500.; nBoot = 2000;
keysP = {"r", "K", "a", "h", "e", "m"};
labelsP = <|"r" -> "boar growth rate r", "K" -> "carrying capacity K", "a" -> "attack rate a",
  "h" -> "handling time h", "e" -> "conversion efficiency e", "m" -> "leopard mortality m"|>;
checksPRCC = {}; predPRCC = {};
recordC[name_, ok_, detail_] := (AppendTo[checksPRCC, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);
recordP[name_, pred_, res_, ok_] := (AppendTo[predPRCC, {name, pred, res, If[TrueQ[ok], "matches", "does not match"]}];
  Print[If[TrueQ[ok], "PRED ok   ", "PRED miss "], name, "  predicted: ", pred, "  result: ", res]);

(* ---------- 读 T11 的样本与运行结果 ---------- *)
readCSV[name_] := Module[{d = Import[FileNameJoin[{$resDir, name <> ".csv"}], "CSV"]}, AssociationThread[First[d], #] & /@ Rest[d]];
samplesP = readCSV["T11_samples"];
runsP = Select[readCSV["T11_runs"], #["arm"] === "M3" && Abs[#["u_per_yr"] - uSel] < 1.*^-9 &];
sampleAssocP = AssociationThread[samplesP[[All, "sample"]], samplesP];
xMat = N[Table[sampleAssocP[run["sample"]][k], {run, runsP}, {k, keysP}]];   (* n × 6 *)
yVec = N[Boole[#["tailMax"] <= targetP] & /@ runsP];
nS = Length[yVec];

(* ---------- PRCC ---------- *)
avgRank[v_List] := Module[{o = Ordering[v], s, r = ConstantArray[0., Length[v]], i = 1, j, n = Length[v]},
  s = v[[o]];
  While[i <= n, j = i; While[j < n && s[[j + 1]] == s[[i]], j++]; r[[o[[i ;; j]]]] = (i + j)/2.; i = j + 1];
  r];
resid[t_List, z_List] := With[{aMat = Transpose[Prepend[z, ConstantArray[1., Length[t]]]]}, t - aMat . LeastSquares[aMat, t]];
prcc[x_, y_] := Module[{rx = avgRank /@ Transpose[x], ry = avgRank[y]},
  Table[With[{z = Delete[rx, k]}, Correlation[resid[rx[[k]], z], resid[ry, z]]], {k, Length[rx]}]];

rho = prcc[xMat, yVec];
dof = nS - 2 - (Length[keysP] - 1);
(* 尾概率用 30 位精度算：机器精度下 1 − CDF 会下溢成 0 *)
pVal = N[2 SurvivalFunction[StudentTDistribution[dof], SetPrecision[Abs[#] Sqrt[dof/(1 - #^2)], 30]]] & /@ rho;
boot = Table[With[{idx = RandomInteger[{1, nS}, nS]}, prcc[xMat[[idx]], yVec[[idx]]]], {nBoot}];
ci = {Quantile[#, 0.025], Quantile[#, 0.975]} & /@ Transpose[boot];   (* 每个参数 {lo, hi} *)

(* ---------- 检查与预测 ---------- *)
recordC["data: 1000 samples, M3 arm, u = 0.15; share meeting 3500 equals T11 (48.4%)",
  nS == 1000 && Abs[Mean[yVec] - 0.484] < 1.*^-12, "n = " <> ToString[nS] <> ", share = " <> ToString[Mean[yVec]]];
recordC["rank transform: average ranks sum to n(n+1)/2 for every column (ties in the 0/1 outcome handled)",
  And @@ (Abs[Total[avgRank[#]] - nS (nS + 1)/2] < 1.*^-6 & /@ Append[Transpose[xMat], yVec]), "6 parameters + outcome"];
predVals = <|"h" -> -0.65, "e" -> 0.59, "m" -> -0.37, "a" -> 0.34, "r" -> -0.19, "K" -> -0.19|>;
rhoA = AssociationThread[keysP, rho];
recordP["PRCC values (2 decimals)", "h -0.65, e +0.59, m -0.37, a +0.34, r -0.19, K -0.19 (Python check and draft figure)",
  StringRiffle[(# <> " " <> nf[rhoA[#], {3, 3}]) & /@ Keys[predVals], ", "],
  And @@ KeyValueMap[Round[rhoA[#1], 0.01] == #2 &, predVals]];
halfW = (#[[2]] - #[[1]])/2 & /@ ci;
recordP["95% bootstrap interval half-width about 1.96(1 - rho^2)/sqrt(n); no interval contains 0",
  "0.035 at |rho| = 0.65, 0.06 at |rho| = 0.19",
  StringRiffle[MapThread[#1 <> " " <> nf[#2, {3, 3}] &, {keysP, halfW}], ", "] <> "; intervals containing 0: " <>
   ToString[Count[ci, {lo_, hi_} /; lo <= 0 <= hi]],
  Count[ci, {lo_, hi_} /; lo <= 0 <= hi] == 0 && Max[Abs[halfW - 1.96 (1 - rho^2)/Sqrt[nS]]] < 0.02];
recordP["signs: a, e positive; h, m, K, r negative", "as stated",
  StringRiffle[MapThread[#1 <> If[#2 > 0, " +", " -"] &, {keysP, rho}], ", "],
  rhoA["a"] > 0 && rhoA["e"] > 0 && rhoA["h"] < 0 && rhoA["m"] < 0 && rhoA["K"] < 0 && rhoA["r"] < 0];

rowsP = Table[{keysP[[k]], labelsP[keysP[[k]]], rho[[k]], ci[[k, 1]], ci[[k, 2]], pVal[[k]]}, {k, Length[keysP]}];
exportCSV["T11_prcc", {"parameter", "label", "PRCC", "boot95_low", "boot95_high", "p_value_t_test"}, rowsP];
exportCSV["T11_prcc_checks", {"check", "result", "detail"}, checksPRCC];
exportCSV["T11_prcc_predictions", {"quantity", "prediction", "result", "verdict"}, predPRCC];

(* ---------- 图：按 |PRCC| 从大到小排列，点 + bootstrap 区间 ---------- *)
ordP = Ordering[Abs[rho], All, Greater];
colPos = RGBColor[0.85, 0.37, 0.01]; colNeg = RGBColor[0.12, 0.40, 0.65];
nK = Length[keysP];
figPRCC = Graphics[{
    Table[With[{k = ordP[[i]], yy = nK + 1 - i}, {
       If[rho[[k]] > 0, colPos, colNeg],
       AbsoluteThickness[2.5], Line[{{ci[[k, 1]], yy}, {ci[[k, 2]], yy}}],
       AbsolutePointSize[9], Point[{rho[[k]], yy}],
       Black, Text[Style[nf[rho[[k]], {3, 2}], 11, FontFamily -> "Helvetica"],
        {rho[[k]], yy}, {If[rho[[k]] > 0, -1.6, 1.6], -1.4}]}], {i, nK}],
    GrayLevel[0.4], Dashed, Line[{{0, 0.4}, {0, nK + 0.6}}]},
   Frame -> True, Axes -> False, AspectRatio -> 0.62, ImageSize -> 560,
   PlotRange -> {{-1, 1}, {0.4, nK + 0.6}},
   FrameTicks -> {{Table[{nK + 1 - i, labelsP[keysP[[ordP[[i]]]]]}, {i, nK}], None}, {Automatic, None}},
   FrameLabel -> {Column[{"partial rank correlation coefficient (PRCC)",
     Style["dots: PRCC; bars: 95% bootstrap interval (2000 resamples)", 10, GrayLevel[0.3]]}, Alignment -> Center], None},
   PlotLabel -> Style["Sensitivity of meeting the 3500-head target (M3, u = 0.15 /yr, 1000 samples)", 12],
   GridLines -> {Range[-1, 1, 0.25], None}, GridLinesStyle -> Directive[GrayLevel[0.9]],
   BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
   ImagePadding -> {{Automatic, 15}, {Automatic, Automatic}}];
exportFig["T11_E5_prcc", figPRCC];

Print["T11 PRCC: ", Count[checksPRCC, {_, "PASS", _}], "/", Length[checksPRCC], " checks pass; predictions: ",
  Count[predPRCC, {___, "matches"}], "/", Length[predPRCC], " match."];
Scan[Print[#[[1]], "  ", nf[#[[3]], {4, 3}], "  [", nf[#[[4]], {4, 3}], ", ", nf[#[[5]], {4, 3}], "]  p = ", sci[#[[6]]]] &, rowsP];
