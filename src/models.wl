(* ::Package:: *)
(* src/models.wl — M0–M3 与 M1b 的右端函数（有量纲 + 无量纲），design.md §1、§3
   约定：
   - 有量纲版本  rhsXXDim[state, u, p]：p 是含 "r","K","a","h","e","m" 的 Association
     （可放数值，也可放符号，T04 的符号推导直接复用这些函数）。
   - 无量纲版本  rhsXXNondim[state, c, ...]：变量 x=N/K, y=aP/r, tau=r t。
   - Mathematica 中 N 是内置函数，所以野猪数量写作 nn，天敌数量写作 pp。
   - M5（离散年繁殖）尚未写入 docs/design.md（v1.2），待文档升级到 v1.3 后再加入。
*)

(* ---------- M0：logistic 自然增长 ---------- *)
rhsM0Dim[nn_, p_] := p["r"] nn (1 - nn/p["K"]);
rhsM0Nondim[x_] := x (1 - x);
(* 解析解（N0>0） *)
solM0Exact[t_, n0_, p_] := p["K"]/(1 + (p["K"]/n0 - 1) Exp[-p["r"] t]);

(* ---------- M1：加入恒定人为控制 u（连续移除率，1/yr） ---------- *)
rhsM1Dim[nn_, u_, p_] := p["r"] nn (1 - nn/p["K"]) - u nn;
rhsM1Nondim[x_, c_] := x (1 - x) - c x;

(* ---------- M1b：天敌数量固定为 P0（Holling II），支线：突变与迟滞 ----------
   CLAUDE.md §7 的 M1b；尚未写入 docs/design.md v1.2。
   生态含义：天敌密度由外部（保护/放归管理、或其他猎物）维持，变化远慢于野猪，可视为常数。 *)
rhsM1bDim[nn_, u_, p0_, p_] :=
  p["r"] nn (1 - nn/p["K"]) - u nn - p["a"] nn p0/(1 + p["a"] p["h"] nn);
rhsM1bNondim[x_, c_, q_, y0_] := x (1 - x) - c x - x y0/(1 + q x);

(* ---------- M2：线性捕食（Lotka–Volterra 型，猎物 logistic） ---------- *)
rhsM2Dim[{nn_, pp_}, u_, p_] := {
  p["r"] nn (1 - nn/p["K"]) - u nn - p["a"] nn pp,
  p["e"] p["a"] nn pp - p["m"] pp};
rhsM2Nondim[{x_, y_}, c_, alpha_, delta_] := {
  x (1 - x) - c x - x y,
  (alpha x - delta) y};

(* ---------- M3：Holling II 饱和捕食（Rosenzweig–MacArthur 型） ---------- *)
holling2[nn_, p_] := p["a"] nn/(1 + p["a"] p["h"] nn);
rhsM3Dim[{nn_, pp_}, u_, p_] := {
  p["r"] nn (1 - nn/p["K"]) - u nn - holling2[nn, p] pp,
  p["e"] holling2[nn, p] pp - p["m"] pp};
rhsM3Nondim[{x_, y_}, c_, q_, alpha_, delta_] := {
  x (1 - x) - c x - x y/(1 + q x),
  (alpha x/(1 + q x) - delta) y};

(* ---------- 变量换算（design.md §3.5） ---------- *)
toNondim[{nn_, pp_}, p_] := {nn/p["K"], p["a"] pp/p["r"]};
toDim[{x_, y_}, p_] := {p["K"] x, p["r"] y/p["a"]};
tauOf[t_, p_] := p["r"] t;
tOf[tau_, p_] := tau/p["r"];
