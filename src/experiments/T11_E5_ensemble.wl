(* ::Package:: *)
(* src/experiments/T11_E5_ensemble.wl — E5：参数与初始条件 ensemble（T11）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T11_E5_ensemble.wl
   设计决定与预测见 docs/progress.md（2026-12-07 · T11 抽样设计决定 / 理论预测）。
   - 参数：r、K、a、h、e、m 在参数表范围上独立均匀抽样（情景范围，不是实证分布），剔除 e <= mh，取 1000 个可行样本。
   - 每个样本跑 u = 0, 0.10, 0.15, 0.20, 0.30 /yr，M3（P0 = 2）与无天敌（P0 = 0）配对；N0 = 7000，T = 30 年。
   - 达标：第 20–30 年 N 始终 <= N_target（主结果 3500，另报 2000、5000）。
   - 初值网格：基线参数，N0 × P0 = 5 × 5，另加 P0 = 0。
   只整理数值结果，不写管理结论（CLAUDE.md §9）。比例是情景范围上的比例，不是现实成功概率。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];
SeedRandom[numerics["seed"]];

p = physValues[];
{n0B, p0B, u0B, tEnd} = p /@ {"N0", "P0", "u0", "T"};
targets = {2000., 3500., 5000.}; mainTarget = 3500.;
tailStart = 20.;
uList = {0., 0.10, 0.15, 0.20, 0.30};
(* 样本量：默认 1000；冒烟测试可在命令行给一个小数，例如 ... -file T11_E5_ensemble.wl 20 *)
nSamples = If[Length[$ScriptCommandLine] > 1, ToExpression[$ScriptCommandLine[[2]]], 1000];
nHalf = Floor[nSamples/2];
sampledKeys = {"r", "K", "a", "h", "e", "m"};
checksT11 = {}; predT11 = {};
recordT11[name_, ok_, detail_] := (AppendTo[checksT11, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);
recordPred[name_, pred_, res_, ok_] := (AppendTo[predT11, {name, pred, res, If[TrueQ[ok], "matches", "does not match"]}];
  Print[If[TrueQ[ok], "PRED ok   ", "PRED miss "], name, "  predicted: ", pred, "  result: ", res]);
pct[x_] := nf[100. x, {4, 1}] <> "%";

(* ================= 0. 抽样 ================= *)
ranges = AssociationMap[params[#, "range"] &, sampledKeys];
draws = 0;
samples = {};
While[Length[samples] < nSamples,
  draws++;
  Module[{s = AssociationMap[RandomReal[ranges[#]] &, sampledKeys]},
    If[s["e"] > s["m"] s["h"], AppendTo[samples, s]]]];
parsOf[s_] := Join[p, s];
Print["accepted ", nSamples, " samples after ", draws, " draws"];

(* ================= 1. 解析：长期状态（T08 条件）与特征值核验 ================= *)
nStarOf[s_] := s["m"]/(s["a"] (s["e"] - s["m"] s["h"]));
kEffOf[s_, u_] := s["K"] (1 - u/s["r"]);
kHOf[s_, u_] := (1 + 2 s["a"] s["h"] nStarOf[s])/(s["a"] s["h"] (1 - u/s["r"]));
classOf[s_, u_] := Which[u >= s["r"], "boar extinct", kEffOf[s, u] <= nStarOf[s], "predator cannot persist",
  s["K"] > kHOf[s, u], "limit cycle", True, "stable coexistence"];
classNames = {"stable coexistence", "limit cycle", "predator cannot persist", "boar extinct"};
(* 有量纲 Jacobian（符号一次，数值代入） *)
Clear[nnS, ppS, uuS, rS, kS, aS, hS, eS, mS];
symP = <|"r" -> rS, "K" -> kS, "a" -> aS, "h" -> hS, "e" -> eS, "m" -> mS|>;
jSym = D[rhsM3Dim[{nnS, ppS}, uuS, symP], {{nnS, ppS}}];
jNum[s_, u_, {n_, pp_}] := jSym /. {nnS -> n, ppS -> pp, uuS -> u, rS -> s["r"], kS -> s["K"], aS -> s["a"], hS -> s["h"], eS -> s["e"], mS -> s["m"]};
pStarOf[s_, u_] := With[{ns = nStarOf[s]}, ns (s["r"] (1 - ns/s["K"]) - u)/holling2[ns, parsOf[s]]];
(* 按特征值分类：u >= r 野猪灭绝；否则看无天敌平衡 (K_eff, 0) 处天敌的增长率；可入侵时看共存点特征值实部 *)
eigClass[s_, u_] := Module[{ke = kEffOf[s, u], inv, ev},
  If[u >= s["r"], Return[{"boar extinct", Missing[]}]];
  inv = s["e"] holling2[ke, parsOf[s]] - s["m"];
  If[inv <= 0, Return[{"predator cannot persist", inv}]];
  ev = Max[Re[Eigenvalues[jNum[s, u, {nStarOf[s], pStarOf[s, u]}]]]];
  {If[ev < 0, "stable coexistence", "limit cycle"], ev}];
eigTab = Table[eigClass[s, u], {s, samples}, {u, uList}];
classTab = Table[classOf[s, u], {s, samples}, {u, uList}];
mism = Count[Flatten[MapThread[If[#1 =!= #2[[1]] && (! NumericQ[#2[[2]]] || Abs[#2[[2]]] > 1.*^-9), 1, 0] &, {classTab, eigTab}, 2]], 1];
recordT11["long-run class from the T08 conditions = class from eigenvalues", mism == 0,
  ToString[mism] <> " disagreements over " <> ToString[nSamples Length[uList]] <> " (sample, u) pairs"];

(* 长时间积分抽查：u = 0.15，离分界足够远（|Re λ| 或天敌增长率 > 0.005 /yr）的 40 个样本 *)
spotPool = Select[Range[nSamples], NumericQ[eigTab[[#, 3, 2]]] && Abs[eigTab[[#, 3, 2]]] > 0.005 &];
spotIdx = Take[RandomSample[spotPool], Min[40, Length[spotPool]]];
spot = Table[Module[{s = samples[[i]], u = u0B, sol, cls = classTab[[i, 3]], ns, w1, w2, amp, res},
    sol = simulateMgmt["M3", u &, parsOf[s], {n0B, p0B}, 3000., Evaluate[refOpts[]]];
    ns = nStarOf[s];
    w1 = sol[[1]] /@ Subdivide[2400., 2700., 3000]; w2 = sol[[1]] /@ Subdivide[2700., 3000., 3000];
    amp = Max[w2] - Min[w2];
    res = Which[
      cls === "stable coexistence", Abs[sol[[1]][3000.] - ns]/ns < 1.*^-3,
      cls === "limit cycle", amp > 0.01 ns && Abs[(Max[w1] - Min[w1])/amp - 1] < 0.01,
      cls === "predator cannot persist", sol[[2]][3000.] < 1.*^-3,
      True, False];
    {i, cls, res}], {i, spotIdx}];
recordT11["long integrations (3000 yr, " <> ToString[Length[spot]] <> " samples at u = 0.15) agree with the class", AllTrue[spot, #[[3]] &],
  ToString[Count[spot, {_, _, True}]] <> "/" <> ToString[Length[spot]] <> " agree; classes checked: " <> ToString[Normal[Counts[spot[[All, 2]]]]]];

(* ================= 2. 运行：每个样本 × 每个 u × 两组 ================= *)
(* 指标：在 0.01 年网格上取值一次，再求各阈值的穿越时刻 *)
crossFromGrid[f_, grid_, vals_, level_] := Module[{idx, tt},
  idx = Flatten[Position[Sign[Most[vals] - level] Sign[Rest[vals] - level], -1]];
  (tt /. FindRoot[f[tt] == level, {tt, grid[[#]], grid[[# + 1]]}, Method -> "Brent", AccuracyGoal -> 9]) & /@ idx];
ensMetrics[sol_] := Module[{nfun, pfun, hfun, grid, nv, pv, tail, tailGrid, texc, first},
  {nfun, pfun, hfun} = sol;
  grid = Subdivide[0., tEnd, 3000]; nv = nfun[grid]; pv = pfun[grid];
  tailGrid = Subdivide[tailStart, tEnd, 1000]; tail = nfun[tailGrid];   (* 尾段网格含两个端点 *)
  texc = Table[timeAbove[nfun, tg, {0., tEnd}, crossFromGrid[nfun, grid, nv, tg]], {tg, targets}];
  first = SelectFirst[crossFromGrid[nfun, grid, nv, mainTarget], nfun'[#] < 0 &, Missing["NotReached"]];
  <|"Texc2000" -> texc[[1]], "Texc3500" -> texc[[2]], "Texc5000" -> texc[[3]], "tFirstBelow" -> first,
    "H" -> hfun[tEnd], "NT" -> nfun[tEnd], "PT" -> pfun[tEnd], "tailMax" -> Max[tail], "tailMin" -> Min[tail],
    "tailMean" -> (Total[Differences[tailGrid] (Most[tail] + Rest[tail])/2])/(tEnd - tailStart),
    "Nmin" -> Min[nv], "Pmin" -> Min[pv]|>];
runOne[s_, u_, arm_] := ensMetrics[simulateMgmt[arm, u &, parsOf[s], {n0B, If[arm === "M3", p0B, 0.]}, tEnd, Evaluate[refOpts[]]]];

t0 = AbsoluteTime[];
runs = Table[<|"M3" -> runOne[s, u, "M3"], "M1" -> runOne[s, u, "M1"]|>, {s, samples}, {u, uList}];
runTime = AbsoluteTime[] - t0;
Print["ensemble runs: ", nSamples Length[uList] 2, " in ", Round[runTime, 0.1], " s"];
met[i_, j_, arm_, key_] := runs[[i, j]][arm][key];

(* ================= 3. 核验 ================= *)
(* 无天敌组 = logistic 解析解 *)
aCoefOf[s_, u_] := kEffOf[s, u]/n0B - 1;
gOf[s_, u_] := s["r"] - u;
m1N[s_, u_, t_] := kEffOf[s, u]/(1 + aCoefOf[s, u] Exp[-gOf[s, u] t]);
m1Texc[s_, u_, tg_] := If[kEffOf[s, u] >= tg, tEnd, Min[tEnd, -Log[(kEffOf[s, u]/tg - 1)/aCoefOf[s, u]]/gOf[s, u]]];
m1H[s_, u_] := If[u == 0, 0., u (kEffOf[s, u]/gOf[s, u]) Log[(Exp[gOf[s, u] tEnd] + aCoefOf[s, u])/(1 + aCoefOf[s, u])]];
m1TailMax[s_, u_] := Max[m1N[s, u, tailStart], m1N[s, u, tEnd]];
m1Err = Max[Flatten[Table[Module[{s = samples[[i]], u = uList[[j]]},
     {Table[Abs[met[i, j, "M1", "Texc" <> ToString[Round[tg]]] - m1Texc[s, u, tg]], {tg, targets}],
      If[u == 0, Abs[met[i, j, "M1", "H"]], Abs[met[i, j, "M1", "H"]/m1H[s, u] - 1]],
      Abs[met[i, j, "M1", "tailMax"]/m1TailMax[s, u] - 1]}], {i, nSamples}, {j, Length[uList]}]]];
recordT11["no-predator arm equals the analytic logistic T_exc (3 targets), H and tail maximum", m1Err < 1.*^-6,
  "largest error " <> sci[m1Err] <> " (years for T_exc, relative for H and tail max) over " <> ToString[nSamples Length[uList]] <> " runs"];
(* 正性 *)
(* 不裁剪负值。若出现绝对误差量级（AccuracyGoal = 14）的负数，把最差的那次在对数变量 ln N、ln P 中重解：
   对数变量的解恒为正，可得到真实最小值，并检验指标不受影响。 *)
posTab = Table[{met[i, j, "M3", "Nmin"], met[i, j, "M3", "Pmin"], met[i, j, "M1", "Nmin"]}, {i, nSamples}, {j, Length[uList]}];
posMin = Min[posTab];
nNeg = Count[Flatten[posTab], _?Negative];
logSolve[s_, u_, {n0_, p0_}] := Module[{x, y, t},
  NDSolveValue[{x'[t] == s["r"] (1 - Exp[x[t]]/s["K"]) - u - s["a"] Exp[y[t]]/(1 + s["a"] s["h"] Exp[x[t]]),
     y'[t] == s["e"] s["a"] Exp[x[t]]/(1 + s["a"] s["h"] Exp[x[t]]) - s["m"], x[0] == Log[n0], y[0] == Log[p0]},
    {x, y}, {t, 0, tEnd}, Evaluate[refOpts[]]]];
posDetail = If[posMin > 0, "smallest value " <> sci[posMin] <> "; no negative values",
  Module[{w = First[Position[posTab, posMin]], s, u, ls, std, lg = Subdivide[0., tEnd, 30000], logN, logP, nfLog, dT, dTail},
    s = samples[[w[[1]]]]; u = uList[[w[[2]]]];
    ls = logSolve[s, u, {n0B, p0B}];
    std = simulateMgmt["M3", u &, parsOf[s], {n0B, p0B}, tEnd, Evaluate[refOpts[]]];
    logN = ls[[1]][lg]; logP = ls[[2]][lg];
    nfLog = Function[t, Exp[ls[[1]][t]]];
    dT = Abs[timeAbove[nfLog, mainTarget, {0., tEnd}, levelCrossings[nfLog, mainTarget, {0., tEnd}]] - met[w[[1]], w[[2]], "M3", "Texc3500"]];
    dTail = Abs[Max[Exp[ls[[1]][Subdivide[tailStart, tEnd, 1000]]]]/met[w[[1]], w[[2]], "M3", "tailMax"] - 1];   (* 相对误差，与无天敌核验一致 *)
    posLog = {Exp[Min[logN]], Exp[Min[logP]], dT, dTail, Max[Abs[Exp[logN] - std[[1]][lg]]]};
    ToString[nNeg] <> " grid values below 0, smallest " <> sci[posMin] <> " (" <> {"M3 N", "M3 P", "no-predator N"}[[w[[3]]]] <>
     ", sample " <> ToString[w[[1]]] <> ", u = " <> nf[u, 2] <> "), i.e. at the solver's absolute tolerance (AccuracyGoal 14). Re-solved in ln N, ln P: true minima N = " <>
     sci[posLog[[1]]] <> ", P = " <> sci[posLog[[2]]] <> "; T_exc differs by " <> sci[dT] <> " yr, tail max by " <> sci[dTail] <>
     " (relative); largest |N_log - N_std| = " <> sci[posLog[[5]]]]];
recordT11["positivity of N and P (no clipping; negatives only at the solver's absolute tolerance, checked in log variables)",
  posMin > 0 || (posMin > -1.*^-12 && posLog[[1]] > 0 && posLog[[2]] > 0 && posLog[[3]] < 1.*^-6 && posLog[[4]] < 1.*^-6), posDetail];
(* 极低谷值（确定性模型无法表示个体灭绝；仅作解读提示） *)
lowN = Count[Flatten[posTab[[All, All, 1]]], _?(# < 1 &)]; lowP = Count[Flatten[posTab[[All, All, 2]]], _?(# < 0.1 &)];
Print["M3 runs with N_min < 1 head: ", lowN, "; with P_min < 0.1 leopard: ", lowP, " (of ", nSamples Length[uList], ")"];
lowRows = Flatten[Table[Module[{idx = Flatten[Position[classTab[[All, j]], c]]},
     {uList[[j]], c, Length[idx], Count[posTab[[idx, j, 1]], _?(# < 1 &)], Count[posTab[[idx, j, 2]], _?(# < 0.1 &)]}], {j, Length[uList]}, {c, classNames}], 1];
(* 基线参数用同一套代码，应复现 T09/T10 *)
baseRun = ensMetrics[simulateMgmt["M3", u0B &, p, {n0B, p0B}, tEnd, Evaluate[refOpts[]]]];
recordT11["ensemble code reproduces the T09/T10 baseline (T_exc = 24.934 yr, H = 24 070 head)",
  Abs[baseRun["Texc3500"] - 24.9337] < 1.*^-3 && Abs[baseRun["H"] - 24070] < 1,
  "T_exc = " <> nf[baseRun["Texc3500"], 6] <> " yr, H = " <> nf[baseRun["H"], 7]];

(* ================= 4. 预测对照 ================= *)
rejFrac = 1. - nSamples/draws;
rejSE = Sqrt[0.1144 (1 - 0.1144)/draws];
recordPred["share of draws rejected because e <= m h", "0.1144 (integral over m, h)",
  pct[rejFrac] <> " of " <> ToString[draws] <> " draws (1 SE = " <> pct[rejSE] <> ")", Abs[rejFrac - 0.1144] < 3 rejSE];
predShares = <|0. -> {0.158, 0.779, 0.063, 0.}, 0.10 -> {0.261, 0.643, 0.096, 0.}, 0.15 -> {0.346, 0.519, 0.134, 0.},
  0.20 -> {0.397, 0.358, 0.244, 0.}, 0.30 -> {0.297, 0.114, 0.254, 0.335}|>;   (* 顺序同 classNames *)
classShare[j_] := N[Lookup[Counts[classTab[[All, j]]], classNames, 0]/nSamples];
shareDev = Max[Table[Abs[classShare[j] - predShares[uList[[j]]]], {j, Length[uList]}]];
recordPred["M3 long-run class shares by u (stable / cycle / no predator / boar extinct)", "pre-computed on 150 000 analytic samples; within 4 points",
  StringRiffle[Table["u = " <> nf[uList[[j]], 2] <> ": " <> StringRiffle[pct /@ classShare[j], " / "], {j, Length[uList]}], "; "] <>
   "; largest deviation " <> nf[100 shareDev, 2] <> " points", shareDev < 0.04];
(* 比较定理：N_M3(t) <= N_M1(t) *)
dTexc = Table[met[i, j, "M1", "Texc3500"] - met[i, j, "M3", "Texc3500"], {i, nSamples}, {j, Length[uList]}];
dH = Table[met[i, j, "M1", "H"] - met[i, j, "M3", "H"], {i, nSamples}, {j, Length[uList]}];
dTail = Table[met[i, j, "M1", "tailMax"] - met[i, j, "M3", "tailMax"], {i, nSamples}, {j, Length[uList]}];
recordPred["comparison theorem: T_exc, H and tail max never larger with predators (every pair)", "100% of 5000 pairs (up to tolerance)",
  "min paired differences: dT_exc = " <> sci[Min[dTexc]] <> " yr, dH = " <> sci[Min[dH]] <> " head, d tail max = " <> sci[Min[dTail]] <> " head",
  Min[dTexc] > -1.*^-6 && Min[dH] > -1.*^-3 && Min[dTail] > -1.*^-3];
success[arm_, j_, tg_] := Boole[met[#, j, arm, "tailMax"] <= tg] & /@ Range[nSamples];
m1SharePred = <|0. -> {0, 0, 0}, 0.10 -> {0, 0, 0.036}, 0.15 -> {0, 0.034, 0.198}, 0.20 -> {0.022, 0.220, 0.470}, 0.30 -> {0.420, 0.697, 0.873}|>;
m1Share = Table[N[Mean[success["M1", j, tg]]], {j, Length[uList]}, {tg, targets}];
m1Dev = Max[Abs[m1Share - (m1SharePred /@ uList)]];
recordPred["no-predator share meeting the target (tail max <= 2000 / 3500 / 5000)", "analytic shares, within 4 points",
  StringRiffle[Table["u = " <> nf[uList[[j]], 2] <> ": " <> StringRiffle[pct /@ m1Share[[j]], " / "], {j, Length[uList]}], "; "] <>
   "; largest deviation " <> nf[100 m1Dev, 2] <> " points", m1Dev < 0.04];
noPredIdx = Flatten[Position[classTab[[All, 3]], "predator cannot persist"]];
medNoPred = Median[dTexc[[noPredIdx, 3]]];
recordPred["paired T_exc gain at u = 0.15 in samples where the predator cannot persist", "median < 1 yr",
  "median " <> nf[medNoPred, 3] <> " yr over " <> ToString[Length[noPredIdx]] <> " samples", medNoPred < 1];

(* ================= 5. 汇总：分位数、达标比例、样本量稳定性 ================= *)
qs = {0.05, 0.25, 0.5, 0.75, 0.95};
qOf[list_] := Quantile[list, qs];
summaryKeys = {"Texc3500", "H", "tailMean", "tailMax", "NT", "PT"};
summary = Flatten[Table[Join[{uList[[j]], arm, key}, qOf[Table[met[i, j, arm, key], {i, nSamples}]]],
    {j, Length[uList]}, {arm, {"M1", "M3"}}, {key, summaryKeys}], 2];
pairedSummary = Table[Join[{uList[[j]], "paired gain (no predator - M3)"}, qOf[dTexc[[All, j]]], qOf[dH[[All, j]]]], {j, Length[uList]}];
wilson[k_, n_] := Module[{ph = k/n, z = 1.96}, {(ph + z^2/(2 n))/(1 + z^2/n) - z Sqrt[ph (1 - ph)/n + z^2/(4 n^2)]/(1 + z^2/n),
   (ph + z^2/(2 n))/(1 + z^2/n) + z Sqrt[ph (1 - ph)/n + z^2/(4 n^2)]/(1 + z^2/n)}];
shareRows = Flatten[Table[Module[{k = Total[success[arm, j, tg]]},
     Join[{uList[[j]], arm, tg, N[k/nSamples]}, N[wilson[k, nSamples]]]], {j, Length[uList]}, {arm, {"M1", "M3"}}, {tg, targets}], 2];
(* 按长期状态分组：u = 0.15 时 M3 的 T_exc 与配对收益 *)
byClass = Table[Module[{idx = Flatten[Position[classTab[[All, 3]], c]]},
    If[idx === {}, {c, 0}, Join[{c, Length[idx]}, qOf[dTexc[[idx, 3]]], qOf[Table[met[i, 3, "M3", "Texc3500"], {i, idx}]],
      {N[Mean[Boole[Table[met[i, 3, "M3", "tailMax"] <= mainTarget, {i, idx}]]]]}]]], {c, classNames}];
Print["u = 0.15 by class {class, n, dT_exc quantiles, M3 T_exc quantiles, M3 share meeting 3500}: "]; Print /@ byClass;
(* 样本量稳定性：前 500 个 vs 全部 *)
statsAt[n_] := Join[
  Flatten[Table[N[Mean[Take[success[arm, j, mainTarget], n]]], {arm, {"M1", "M3"}}, {j, Length[uList]}]],
  Flatten[Table[Median[Take[dTexc[[All, j]], n]], {j, Length[uList]}]]];
iqrD = Table[Subtract @@ Reverse[Quantile[dTexc[[All, j]], {0.25, 0.75}]], {j, Length[uList]}];
convShareDev = Max[Abs[Take[statsAt[nHalf], 10] - Take[statsAt[nSamples], 10]]];
convMedDev = Max[MapThread[If[#3 > 0, Abs[#1 - #2]/#3, Abs[#1 - #2]] &, {Drop[statsAt[nHalf], 10], Drop[statsAt[nSamples], 10], iqrD}]];
recordPred["sample-size stability: first " <> ToString[nHalf] <> " vs all " <> ToString[nSamples] <> " samples", "shares within 3 points; medians of paired T_exc gain within 10% of IQR",
  "largest share change " <> nf[100 convShareDev, 2] <> " points; largest median change " <> nf[100 convMedDev, 2] <> "% of IQR",
  convShareDev < 0.03 && convMedDev < 0.1];

(* ================= 6. 初值网格（基线参数） ================= *)
n0Grid = N[Subdivide @@ Append[params["N0", "range"], 4]];
p0Grid = N[Subdivide @@ Append[params["P0", "range"], 4]];
icRuns = Table[Module[{sol = simulateMgmt["M3", u &, p, {n0, p0v}, tEnd, Evaluate[refOpts[]]]}, ensMetrics[sol]],
  {u, uList}, {n0, n0Grid}, {p0v, Prepend[p0Grid, 0.]}];
icTexc = icRuns[[3, All, All, "Texc3500"]];     (* u = 0.15；列 1 是 P0 = 0 *)
recordT11["initial-condition grid: P0 = 0 gives T_exc = 30 yr for every N0 (N tends to 7000)", AllTrue[icTexc[[All, 1]], Abs[# - tEnd] < 1.*^-9 &],
  "T_exc(P0 = 0) = " <> ToString[icTexc[[All, 1]]]];
monoP0 = And @@ Table[OrderedQ[Reverse[icTexc[[k, 2 ;;]]]], {k, Length[n0Grid]}];
monoN0 = And @@ Table[OrderedQ[icTexc[[All, l]]], {l, 2, Length[p0Grid] + 1}];
monoN0down = And @@ Table[OrderedQ[Reverse[icTexc[[All, l]]]], {l, 2, Length[p0Grid] + 1}];
recordPred["initial-condition grid (u = 0.15): M3 T_exc falls as P0 rises and rises with N0", "monotone in both",
  "decreasing in P0 for every N0: " <> ToString[monoP0] <> "; increasing in N0 for every P0 > 0: " <> ToString[monoN0] <>
   " (decreasing in N0 for every P0 > 0: " <> ToString[monoN0down] <> "; e.g. P0 = " <> nf[p0Grid[[2]], 3] <> ": T_exc = " <>
   StringRiffle[nf[icTexc[[All, 3]], 4], ", "] <> " yr for N0 = " <> StringRiffle[ToString /@ Round[n0Grid], ", "] <> ")", monoP0 && monoN0];

Print["T11: ", Count[checksT11, {_, "PASS", _}], "/", Length[checksT11], " checks pass; predictions: ",
  Count[predT11, {_, _, _, "matches"}], "/", Length[predT11], " match."];

(* ================= 7. 图 ================= *)
colM1 = GrayLevel[0.35]; colM3 = RGBColor[0.85, 0.35, 0.1];
armCol = <|"M1" -> colM1, "M3" -> colM3|>; armLab = <|"M1" -> "no predator (= M1)", "M3" -> "M3, P0 = 2"|>;
classCol = {RGBColor[0.55, 0.75, 0.9], RGBColor[0.96, 0.7, 0.55], GrayLevel[0.8], GrayLevel[0.45]};
baseOpts = Sequence[Frame -> True, Axes -> False, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  GridLines -> {None, Automatic}, GridLinesStyle -> Directive[GrayLevel[0.9]]];
uTicks = Table[{j, ToString[NumberForm[uList[[j]], {3, 2}]]}, {j, Length[uList]}];
(* 分位数符号：细线 5–95%，粗条 25–75%，白点中位数 *)
glyph[x_, q_, col_] := {col, AbsoluteThickness[1.5], Line[{{x, q[[1]]}, {x, q[[5]]}}],
  EdgeForm[None], Rectangle[{x - 0.07, q[[2]]}, {x + 0.07, q[[4]]}],
  AbsolutePointSize[9], Point[{x, q[[3]]}], White, AbsolutePointSize[5], Point[{x, q[[3]]}]};
yMaxOf[key_] := 1.05 Max[Table[Quantile[Table[met[i, j, arm, key], {i, nSamples}], 0.95], {j, Length[uList]}, {arm, {"M1", "M3"}}]];
quantPanel[key_, ylab_, yr_, last_, top_, title_: None] := Graphics[
  Table[{glyph[j - 0.12, qOf[Table[met[i, j, "M1", key], {i, nSamples}]], colM1],
    glyph[j + 0.12, qOf[Table[met[i, j, "M3", key], {i, nSamples}]], colM3]}, {j, Length[uList]}],
  PlotRange -> {{0.5, Length[uList] + 0.5}, yr}, Evaluate[baseOpts], AspectRatio -> 0.3, ImageSize -> 640,
  FrameLabel -> {If[last, "constant control rate u (1/yr), identical in both arms", None], ylab},
  FrameTicks -> {{Automatic, Automatic}, {If[last, uTicks, Table[{j, ""}, {j, Length[uList]}]], None}},
  ImagePadding -> {{75, 15}, {If[last, 45, 6], If[top, 30, 6]}},
  PlotLabel -> If[title === None, None, Style[title, 13]]];
figInd = Legended[Column[{
    quantPanel["Texc3500", Row[{Subscript["T", "exc"], " (yr), target 3500"}], {-1, 31}, False, True,
      "T11 \[CenterDot] E5: 1000 parameter samples (uniform over the table ranges), N0 = 7000, 30-yr window"],
    quantPanel["H", "H in 30 yr (head)", {0, yMaxOf["H"]}, False, False],
    quantPanel["tailMean", "mean N, years 20\[Dash]30 (head)", {0, yMaxOf["tailMean"]}, True, False]}, Spacings -> 0],
  Placed[Row[{SwatchLegend[{colM1, colM3}, {armLab["M1"], armLab["M3"]}, LegendLayout -> "Row"], Spacer[20],
     Style["line: 5\[Dash]95% of samples; bar: 25\[Dash]75%; dot: median", 11, FontFamily -> "Helvetica"]}], Below]];

sharePanel[tg_, pos_] := Module[{rows = Select[shareRows, #[[3]] == tg &]},
  Graphics[{
    Table[With[{r = SelectFirst[rows, #[[1]] == uList[[j]] && #[[2]] === arm &], dx = If[arm === "M1", -0.08, 0.08]},
      {armCol[arm], Thickness[0.004], Line[{{j + dx, r[[5]]}, {j + dx, r[[6]]}}], PointSize[0.022], Point[{j + dx, r[[4]]}]}],
     {j, Length[uList]}, {arm, {"M1", "M3"}}],
    Table[{armCol[arm], Thickness[0.002], Dashed, Line[Table[{j + If[arm === "M1", -0.08, 0.08],
        SelectFirst[rows, #[[1]] == uList[[j]] && #[[2]] === arm &][[4]]}, {j, Length[uList]}]]}, {arm, {"M1", "M3"}}]},
   PlotRange -> {{0.5, Length[uList] + 0.5}, {-0.02, 1.02}}, Evaluate[baseOpts], AspectRatio -> 0.8, ImageSize -> 300,
   ImagePadding -> {{If[pos == 1, 65, 40], 10}, {50, 30}},
   FrameLabel -> {"control rate u (1/yr)", If[pos == 1, "share of samples meeting the target", None]},
   FrameTicks -> {{Automatic, None}, {uTicks, None}},
   PlotLabel -> Style[Row[{Subscript["N", "target"], " = ", Round[tg], If[tg == mainTarget, " (main)", ""]}], 12]]];
figShare = Legended[Labeled[GraphicsRow[MapIndexed[sharePanel[#1, #2[[1]]] &, targets], Spacings -> 10, ImageSize -> 920],
    Style["T11 \[CenterDot] E5: share of parameter samples with N \[LessEqual] target throughout years 20\[Dash]30 (bars: 95% Wilson interval)", 13, FontFamily -> "Helvetica"], Top],
  Placed[Row[{SwatchLegend[{colM1, colM3}, {armLab["M1"], armLab["M3"]}, LegendLayout -> "Row"], Spacer[20],
     Style["shares over the scenario ranges, not real-world probabilities", 11, Italic, FontFamily -> "Helvetica"]}], Below]];

classBars = Graphics[Table[Module[{cum = Prepend[Accumulate[classShare[j]], 0]},
    Table[{classCol[[k]], EdgeForm[GrayLevel[0.3]], Rectangle[{j - 0.35, cum[[k]]}, {j + 0.35, cum[[k + 1]]}]}, {k, Length[classNames]}]],
   {j, Length[uList]}],
  PlotRange -> {{0.5, Length[uList] + 0.5}, {0, 1}}, Frame -> True, FrameTicks -> {{Automatic, None}, {uTicks, None}},
  FrameLabel -> {"control rate u (1/yr)", "share of samples"}, AspectRatio -> 0.85, ImageSize -> 400,
  PlotLabel -> Style["(a) long-run state of M3 by control rate", 12],
  BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 11}];
gainPanel = Graphics[Table[Module[{row = byClass[[k]]},
     If[row[[2]] == 0, {}, {glyph[k, row[[3 ;; 7]], classCol[[k]] /. GrayLevel[0.8] -> GrayLevel[0.6]],
       Text[Style["n = " <> ToString[row[[2]]], 9], {k, -1.5}]}]], {k, 3}],
  PlotRange -> {{0.4, 3.6}, {-3, 31}}, Evaluate[baseOpts], AspectRatio -> 0.85, ImageSize -> 400,
  FrameTicks -> {{Automatic, None}, {Table[{k, Style[{"stable\ncoexistence", "limit\ncycle", "predator\ncannot persist"}[[k]], 10]}, {k, 3}], None}},
  FrameLabel -> {None, Row[{"paired gain in ", Subscript["T", "exc"], " (yr)"}]},
  PlotLabel -> Style["(b) years less above 3500 thanks to predators, u = 0.15", 12]];
figClass = Legended[Labeled[GraphicsRow[{classBars, gainPanel}, Spacings -> 20, ImageSize -> 860],
    Style["T11 \[CenterDot] E5: long-run state of M3 (from eigenvalues) and the paired predator effect by state", 13, FontFamily -> "Helvetica"], Top],
  Placed[SwatchLegend[classCol, classNames, LegendLayout -> "Row"], Below]];

tFmt[x_] := ToString[NumberForm[x, {3, 1}]];
pFmt[x_] := If[Abs[x - Round[x]] < 1.*^-9, ToString[Round[x]], ToString[x]];
icPanel[j_] := Module[{vals = icRuns[[j, All, All, "Texc3500"]], cf = ColorData["SunsetColors"]},
  Graphics[{Table[{cf[1 - vals[[k, l]]/30.], EdgeForm[White], Rectangle[{l - 0.5, k - 0.5}, {l + 0.5, k + 0.5}],
       Black, Text[Style[tFmt[vals[[k, l]]], 9, If[vals[[k, l]] > 20, White, Black]], {l, k}]},
      {k, Length[n0Grid]}, {l, Length[p0Grid] + 1}]},
   Frame -> True, FrameTicks -> {{Table[{k, Round[n0Grid[[k]]]}, {k, Length[n0Grid]}], None},
     {Table[{l, pFmt[Prepend[p0Grid, 0.][[l]]]}, {l, Length[p0Grid] + 1}], None}},
   FrameLabel -> {"arriving predators P0 (leopards)", "initial boar N0 (head)"}, ImageSize -> 330, AspectRatio -> 0.9,
   PlotLabel -> Style["u = " <> ToString[NumberForm[uList[[j]], {3, 2}]] <> " /yr", 12],
   BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 11}]];
figIC = Labeled[GraphicsRow[icPanel /@ {1, 3, 5}, Spacings -> 10, ImageSize -> 980],
  Style[Row[{"T11 \[CenterDot] E5: initial-condition grid at baseline parameters, M3: years above 3500 in the 30-yr window, ", Subscript["T", "exc"], " (column P0 = 0: no predator)"}], 13, FontFamily -> "Helvetica"], Top];

runShare = Table[N[Accumulate[success["M3", j, mainTarget]]/Range[nSamples]], {j, Length[uList]}];
figConv = ListLinePlot[Table[Transpose[{Range[10, nSamples], runShare[[j, 10 ;;]]}], {j, Length[uList]}], PlotRange -> {{10, nSamples}, {0, 1}},
  PlotStyle -> (Directive[#, AbsoluteThickness[1.8]] & /@ {GrayLevel[0.6], Black, RGBColor[0.85, 0.35, 0.1], RGBColor[0.2, 0.55, 0.3], RGBColor[0.55, 0.25, 0.65]}),
  Frame -> True, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12}, ImageSize -> 600, AspectRatio -> 0.5, ScalingFunctions -> {"Log", None},
  GridLines -> {{nHalf}, Automatic}, GridLinesStyle -> Directive[GrayLevel[0.85]],
  FrameLabel -> {"number of samples used (log scale; grid line: half of the samples)", "running share meeting 3500 (M3)"},
  PlotLabels -> Placed[("u = " <> ToString[NumberForm[#, {3, 2}]]) & /@ uList, After],
  PlotLabel -> Style["T11 \[CenterDot] E5: sample-size stability of the main share (M3, target 3500)", 13]];

exportFig["T11_E5_indicators_by_strategy", figInd];
exportFig["T11_E5_target_share", figShare];
exportFig["T11_E5_classes_and_gain", figClass];
exportFig["T11_E5_initial_conditions", figIC];
exportFig["T11_E5_sample_size", figConv];

(* ================= 8. 数值结果 ================= *)
fmt[v_] := If[NumericQ[v], v, "not reached"];
exportCSV["T11_checks", {"check", "result", "detail"}, checksT11];
exportCSV["T11_predictions", {"quantity", "prediction (written before coding)", "result", "verdict"}, predT11];
exportCSV["T11_samples", Join[{"sample"}, sampledKeys, {"Nstar_M3"}, ("class_u_" <> ToString[NumberForm[#, {3, 2}]]) & /@ uList],
  Table[Join[{i}, samples[[i]] /@ sampledKeys, {nStarOf[samples[[i]]]}, classTab[[i]]], {i, nSamples}]];
runKeys = {"Texc2000", "Texc3500", "Texc5000", "tFirstBelow", "H", "NT", "PT", "tailMax", "tailMin", "tailMean", "Nmin", "Pmin"};
exportCSV["T11_runs", Join[{"sample", "u_per_yr", "arm", "M3_class"}, runKeys],
  Flatten[Table[Join[{i, uList[[j]], arm, classTab[[i, j]]}, fmt /@ (runs[[i, j]][arm] /@ runKeys)],
    {i, nSamples}, {j, Length[uList]}, {arm, {"M1", "M3"}}], 2]];
exportCSV["T11_summary_quantiles", {"u_per_yr", "arm", "indicator", "q05", "q25", "median", "q75", "q95"}, summary];
exportCSV["T11_paired_gain", {"u_per_yr", "quantity", "dTexc_q05", "dTexc_q25", "dTexc_median", "dTexc_q75", "dTexc_q95",
   "dH_q05", "dH_q25", "dH_median", "dH_q75", "dH_q95"}, pairedSummary];
exportCSV["T11_target_share", {"u_per_yr", "arm", "N_target", "share", "wilson95_low", "wilson95_high"}, shareRows];
exportCSV["T11_by_class_u015", {"class", "n", "dTexc_q05", "dTexc_q25", "dTexc_median", "dTexc_q75", "dTexc_q95",
   "M3_Texc_q05", "M3_Texc_q25", "M3_Texc_median", "M3_Texc_q75", "M3_Texc_q95", "M3_share_meeting_3500"},
  Map[If[Length[#] < 13, PadRight[#, 13, ""], #] &, byClass]];
exportCSV["T11_initial_conditions", Join[{"u_per_yr", "N0", "P0"}, runKeys],
  Flatten[Table[Join[{uList[[j]], n0Grid[[k]], Prepend[p0Grid, 0.][[l]]}, fmt /@ (icRuns[[j, k, l]] /@ runKeys)],
    {j, Length[uList]}, {k, Length[n0Grid]}, {l, Length[p0Grid] + 1}], 2]];
nStars = nStarOf /@ samples;
exportCSV["T11_low_values", {"u_per_yr", "M3_class", "n", "runs_with_Nmin_below_1_head", "runs_with_Pmin_below_0.1"}, lowRows];
exportCSV["T11_info", {"quantity", "value", "note"}, {
  {"feasible samples", nSamples, "uniform over the parameter-table ranges of r, K, a, h, e, m; seed " <> ToString[numerics["seed"]]},
  {"draws", draws, "draws needed (rejected if e <= m h)"},
  {"rejected share", rejFrac, "prediction 0.1144"},
  {"Nstar_q05", Quantile[nStars, 0.05], "M3 coexistence N* = m/(a(e - m h)), head; prediction 449"},
  {"Nstar_median", Median[nStars], "prediction 1704"},
  {"Nstar_q95", Quantile[nStars, 0.95], "prediction 15036"},
  {"M3 runs with N_min < 1 head", lowN, "of " <> ToString[nSamples Length[uList]] <> " M3 runs (deterministic model cannot represent extinction)"},
  {"M3 runs with P_min < 0.1 leopard", lowP, "of " <> ToString[nSamples Length[uList]] <> " M3 runs"},
  {"ensemble wall time (s)", runTime, ToString[2 nSamples Length[uList]] <> " integrations plus metrics"}}];
Print["N* quantiles 5/50/95%: ", nf[{Quantile[nStars, 0.05], Median[nStars], Quantile[nStars, 0.95]}, 5]];

