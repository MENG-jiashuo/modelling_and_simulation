(* ::Package:: *)
(* src/experiments/T12_cross_check.wl — T12：跨实验核对共用的关键数字
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T12_cross_check.wl
   做法：从参数表解析地算出每个共用量，再到 results/ 下各实验的 CSV 中读出同一个量逐一比较。
   - 解析量：相对差 < 1e-9；积分得到的量：相对差 < 1e-6；
   - 分界值（Hopf、跨临界）在网格扫描里只能用"夹逼"核对：理论值必须落在分类改变的两个相邻网格点之间。
   - 测得的极限环周期（T07 在 c = 0）与 Hopf 处的周期 2π/ω_H 不是同一个量，不放进比较。
   预测见 docs/progress.md（2026-12-07 · T12 理论预测，第 8 条）。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

p = physValues[];
{r, kk, a, h, e, m, u0, n0, tWin} = p /@ {"r", "K", "a", "h", "e", "m", "u0", "N0", "T"};
c0 = u0/r;
(* ---------- 解析值（只用参数表） ---------- *)
nStar3 = m/(a (e - m h));                           (* M3 共存点野猪数 *)
pStar3[u_] := nStar3 (r (1 - nStar3/kk) - u) (1 + a h nStar3)/(a nStar3);
nStar2 = m/(e a);                                   (* M2 共存点野猪数 *)
cH = 1 - (1 + 2 a h nStar3)/(a h kk);               (* Hopf：K(1 - c) = 2N* + 1/(ah) *)
kH = (1 + 2 a h nStar3)/(a h (1 - c0));
cT3 = 1 - nStar3/kk; cT2 = 1 - nStar2/kk;          (* 天敌消失（跨临界） *)
inv3 = e a kk (1 - c0)/(1 + a h kk (1 - c0)) - m;   (* 基线下 M3 天敌入侵率 *)
inv2 = e a kk (1 - c0) - m;
hM1 = u0 kk (1 - c0) tWin;                           (* 无天敌：N 恒为 7000，H = u K_eff T *)

rows = {};
add[q_, ana_, file_, where_, val_, tol_] := Module[{d = Abs[val/ana - 1]},
  AppendTo[rows, {q, ana, file, where, val, d, If[d < tol, "agree", "DIFFER"]}]];
addBracket[q_, ana_, file_, where_, {lo_, hi_}] :=
  AppendTo[rows, {q, ana, file, where, "between " <> ToString[lo] <> " and " <> ToString[hi], "bracket", If[lo < ana <= hi, "agree", "DIFFER"]}];

(* ---------- 读 CSV：表头 -> 列 ---------- *)
readCSV[name_] := Module[{d = Import[FileNameJoin[{$resDir, name <> ".csv"}], "CSV"]}, AssociationThread[First[d], #] & /@ Rest[d]];
t06eq = readCSV["T06_M2_equilibria"]; t07eq = readCSV["T07_M3_equilibria"];
t08c = readCSV["T08_control_scan"]; t08k = readCSV["T08_K_scan"];
t09b = readCSV["T09_baseline_metrics"]; t09u = readCSV["T09_u_scan_metrics"];
t10s = readCSV["T10_strategies"]; t10g = readCSV["T10_u_grid"];
near[x_, y_] := Abs[x - y] < 1.*^-9;

(* 1. N*_M3 *)
Scan[add["M3 coexistence N* (head)", nStar3, "T07_M3_equilibria", "c = " <> ToString[#["c"]], #["N_star_boar"], 1.*^-9] &,
  Select[t07eq, MemberQ[{0., 0.3}, N[#["c"]]] &]];
Scan[add["M3 coexistence N* (head)", nStar3, "T09_u_scan_metrics", "M3, u = " <> ToString[#["u_per_yr"]], #["long_run_Nstar"], 1.*^-9] &,
  Select[t09u, #["arm"] === "M3" && MemberQ[{"stable coexistence", "limit cycle"}, #["long_run_class"]] &]];
Scan[add["M3 coexistence N* (head)", nStar3, "T10_strategies", "M3, u = " <> ToString[#["u_per_yr"]], #["long_run_Nstar"], 1.*^-9] &,
  Select[t10s, StringStartsQ[#["arm"], "M3"] && MemberQ[{"stable coexistence", "limit cycle"}, #["long_run_state"]] &]];
(* T08 长时间积分末段的 N。只比较 T08 判为 "converged" 的行：第一版把全部稳定行都比了，K = 11 000（离 K_H 1%，Re λ = -0.0007 /yr，
   T08 标为 "decaying"）末段 N_min = 2222.21，相对差 4.8e-6 > 1e-6，判为不一致。那一行还没收敛，不是同一个量，现单列为"排除"。 *)
With[{st = Select[t08k, #["M3_theory"] === "coex-stable" && #["M3_measured"] === "converged" &]},
  add["M3 coexistence N* (head), from long integration", nStar3, "T08_K_scan", "largest deviation over " <> ToString[Length[st]] <> " stable K values marked converged",
    First[MaximalBy[Join[st[[All, "N_min"]], st[[All, "N_max"]]], Abs[# - nStar3] &]], 1.*^-6]];
Scan[AppendTo[rows, {"M3 coexistence N* (head), from long integration", nStar3, "T08_K_scan", "K = " <> ToString[#["K"]] <> " (Re lambda = " <> sci[#["M3_ReLambda_per_yr"]] <>
      " /yr; T08: " <> #["M3_measured"] <> ")", "N in [" <> ToString[#["N_min"]] <> ", " <> ToString[#["N_max"]] <> "]", "not converged",
     "excluded: still decaying at the end of the T08 run"}] &,
  Select[t08k, #["M3_theory"] === "coex-stable" && #["M3_measured"] =!= "converged" &]];
(* 2. P*_M3(u = 0.15) *)
add["M3 coexistence P* at u = 0.15 (leopards)", pStar3[u0], "T07_M3_equilibria", "c = 0.3", SelectFirst[t07eq, near[#["c"], 0.3] &]["P_star_leopard"], 1.*^-9];
(* 3. N*_M2 *)
add["M2 coexistence N* (head)", nStar2, "T06_M2_equilibria", "stable focus row", SelectFirst[t06eq, #["type"] === "stable focus" &]["N_boar"], 1.*^-9];
Scan[add["M2 coexistence N* (head)", nStar2, "T09_u_scan_metrics", "M2, u = " <> ToString[#["u_per_yr"]], #["long_run_Nstar"], 1.*^-9] &,
  Select[t09u, #["arm"] === "M2" && #["long_run_class"] === "stable coexistence" &]];
With[{st = Select[t08c, #["M2_theory"] === "coex-stable" &]},
  add["M2 coexistence N* (head), from long integration", nStar2, "T08_control_scan", "largest deviation over " <> ToString[Length[st]] <> " values of c",
    First[MaximalBy[st[[All, "M2_N_end"]], Abs[# - nStar2] &]], 1.*^-6]];
(* 4. 分界值：网格中分类改变的位置 *)
bracketOf[tab_, key_, colName_, from_, to_] := Module[{s = SortBy[tab, #[key] &], i},
  i = SelectFirst[Range[Length[s] - 1], s[[#, colName]] === from && s[[# + 1, colName]] === to &];
  If[MissingQ[i], {Missing[], Missing[]}, {s[[i, key]], s[[i + 1, key]]}]];
addBracket["Hopf point c_H = 2/9 (u_H = 0.111 /yr)", cH, "T08_control_scan", "M3_theory: cycle -> coex-stable", bracketOf[t08c, "c", "M3_theory", "cycle", "coex-stable"]];
addBracket["M3 predator loss c_T3 = 1 - N*/K (u = 0.389 /yr)", cT3, "T08_control_scan", "M3_theory: coex-stable -> predator-free", bracketOf[t08c, "c", "M3_theory", "coex-stable", "predator-free"]];
addBracket["M2 predator loss c_T2 = 1 - N*_M2/K (u = 0.433 /yr)", cT2, "T08_control_scan", "M2_theory: coex-stable -> predator-free", bracketOf[t08c, "c", "M2_theory", "coex-stable", "predator-free"]];
addBracket["Hopf in K at u = 0.15: K_H = 11 111", kH, "T08_K_scan", "M3_theory: coex-stable -> cycle", bracketOf[t08k, "K", "M3_theory", "coex-stable", "cycle"]];
addBracket["M3 predator loss in u (T10 grid), u_T3 = 0.389 /yr", cT3 r, "T10_u_grid", "M3 long_run_state: stable coexistence -> predator lost",
  bracketOf[Select[t10g, StringStartsQ[#["arm"], "M3"] &], "u_per_yr", "long_run_state", "stable coexistence", "predator lost"]];
(* 5. 基线（u = 0.15，P0 = 2）的积分指标：T09、T10 两处 *)
baseT09 = SelectFirst[t09b, #["model"] === "M3" &];
Do[With[{row = src[[2]]},
   add["baseline M3 years above 3500, T_exc (yr)", baseT09["Texc"], src[[1]], "M3, u = 0.15", row["Texc"], 1.*^-6];
   add["baseline M3 removal H (head)", baseT09["H"], src[[1]], "M3, u = 0.15", row["H"], 1.*^-6];
   add["baseline M3 N(30) (head)", baseT09["NT"], src[[1]], "M3, u = 0.15", row["NT"], 1.*^-6]],
  {src, {{"T09_u_scan_metrics", SelectFirst[t09u, #["arm"] === "M3" && near[#["u_per_yr"], 0.15] &]},
    {"T10_strategies", SelectFirst[t10s, StringStartsQ[#["arm"], "M3"] && near[#["u_per_yr"], 0.15] &]},
    {"T10_u_grid", SelectFirst[t10g, StringStartsQ[#["arm"], "M3"] && near[#["u_per_yr"], 0.15] &]}}}];
(* 6. 入侵率与无天敌捕杀量（解析） *)
add["M3 predator invasion rate at u = 0.15 (1/yr)", inv3, "T09_baseline_metrics", "M3 row", baseT09["invasion_rate_per_yr"], 1.*^-9];
add["M2 predator invasion rate at u = 0.15 (1/yr)", inv2, "T09_baseline_metrics", "M2 row", SelectFirst[t09b, #["model"] === "M2" &]["invasion_rate_per_yr"], 1.*^-9];
add["no-predator removal H in 30 yr at u = 0.15 (head)", hM1, "T09_baseline_metrics", "M1 row", SelectFirst[t09b, #["model"] === "M1" &]["H"], 1.*^-9];
add["no-predator removal H in 30 yr at u = 0.15 (head)", hM1, "T10_strategies", "no predator, u = 0.15",
  SelectFirst[t10s, StringStartsQ[#["arm"], "no predator"] && near[#["u_per_yr"], 0.15] &]["H"], 1.*^-9];

nDiffer = Count[rows, {___, "DIFFER"}];
Print["cross-check: ", Length[rows], " comparisons, ", nDiffer, " differ"];
Scan[Print[#[[7]], "  ", #[[1]], " | ", #[[3]], " (", #[[4]], "): ", #[[5]], " vs ", #[[2]], "  rel. diff ", If[NumericQ[#[[6]]], sci[#[[6]]], #[[6]]]] &, rows];
exportCSV["T12_cross_check", {"quantity", "analytic_or_reference", "file", "where", "value_in_file", "relative_difference", "verdict"}, rows];
