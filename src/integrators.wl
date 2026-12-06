(* ::Package:: *)
(* src/integrators.wl — 自写定步长 Euler 与经典 RK4（T05，experiments.md §3）
   - 用于自治系统 x' = f[x]；x 可以是标量，也可以是列表（向量）。f 是纯函数。
   - 两种方法按标准公式直接写出，没有复制课程 notebook 的代码。
   - 生产性仿真仍用 NDSolve（experiments.md §3）；这里的方法用于收敛阶、稳定性、成本比较，
     以及说明"大步长造成的振荡/乱跳是数值伪影"。
*)

(* ---------- 单步 ---------- *)
eulerStep[f_, x_, dt_] := x + dt f[x];

rk4Step[f_, x_, dt_] := Module[{k1, k2, k3, k4},
  k1 = f[x];
  k2 = f[x + dt/2 k1];
  k3 = f[x + dt/2 k2];
  k4 = f[x + dt k3];
  x + dt/6 (k1 + 2 k2 + 2 k3 + k4)];

stepFunction["Euler"] = eulerStep;
stepFunction["RK4"] = rk4Step;

(* 每步右端计算次数（理论值；T05 用计数器实测核对） *)
rhsPerStep["Euler"] = 1;
rhsPerStep["RK4"] = 4;

(* ---------- 定步长积分到 T ----------
   要求 T/dt 为整数（相对容差 1e-9），保证最后一步与其他步等长，否则测得的阶数会被最后一步污染。
   返回 {tGrid, states}，states[[k]] 对应 tGrid[[k]]。 *)
integrateFixed[method_String, f_, x0_, T_?NumericQ, dt_?NumericQ] := Module[{n, step},
  n = Round[T/dt];
  If[Abs[n dt - T] > 1.*^-9 T, Return[$Failed]];
  step = stepFunction[method];
  {dt Range[0, n], NestList[step[f, #, dt] &, N[x0], n]}];

(* ---------- 长时间迭代（稳定性 / 轨道图用） ----------
   先迭代 nTrans 步丢弃暂态，再记录 nKeep 步。|x| 超过 bound 时停止并返回 "diverged"
   （不裁剪、不改值，只是停止迭代并如实标记）。 *)
longRunIterates[method_String, f_, x0_, dt_?NumericQ, nTrans_Integer, nKeep_Integer, bound_: 1.*^3] :=
  Module[{x = N[x0], step = stepFunction[method], out, ok = True},
    Do[x = step[f, x, dt]; If[! (Max[Abs[x]] < bound), ok = False; Break[]], {nTrans}];
    If[! ok, Return["diverged"]];
    out = Table[x = step[f, x, dt]; If[! (Max[Abs[x]] < bound), ok = False; Break[]]; x, {nKeep}];
    If[ok, out, "diverged"]];

(* ---------- 线性稳定性（试验方程 z' = lambda z） ----------
   单步放大因子：Euler R(z) = 1 + z；RK4 R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24，z = lambda dt。
   稳定 ⇔ |R(z)| < 1。这只是平衡点附近的局部判据，不是整条非线性轨迹的全局保证。 *)
ampFactor["Euler", z_] := 1 + z;
ampFactor["RK4", z_] := 1 + z + z^2/2 + z^3/6 + z^4/24;

(* 给定特征值 lambda（Re < 0），求最大稳定步长 dtMax：|R(lambda dt)| = 1 的最小正根 *)
maxStableStep["Euler", lambda_?NumericQ] := -2 Re[lambda]/Abs[lambda]^2;
(* |R|^2 - 1 是 dt 的实系数多项式（dt = 0 是平凡根），取最小正根 *)
maxStableStep["RK4", lambda_?NumericQ] := Module[{dt, lr, li, poly, roots},
  {lr, li} = SetPrecision[ReIm[lambda], 30];
  poly = ComplexExpand[Abs[ampFactor["RK4", (lr + I li) dt]]^2 - 1, TargetFunctions -> {Re, Im}];
  roots = Select[dt /. NSolve[poly == 0, dt, Reals, WorkingPrecision -> 30], # > 10^-10 &];
  N[Min[roots]]];
