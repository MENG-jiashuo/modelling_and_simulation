(* ::Package:: *)
(* src/experiments/T12_system_diagram.wl — T12：系统边界及增长、捕食、控制关系图（experiments.md §4 核心图 1）
   运行：在仓库根目录
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/experiments/T12_system_diagram.wl
   边界与"不建模"清单取自 spec.md §2.1–2.2；通量与 models.wl 做符号核对。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];

checksT12d = {};
recordT12[name_, ok_, detail_] := (AppendTo[checksT12d, {name, If[TrueQ[ok], "PASS", "FAIL"], detail}];
  Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);
Clear[rS, kS, aS, hS, eS, mS];

(* 通量与 models.wl 一致性：增长 - 控制 - 捕食 = dN/dt；转化 - 死亡 = dP/dt *)
Clear[nD, pD, uD]; symP = <|"r" -> rS, "K" -> kS, "a" -> aS, "h" -> hS, "e" -> eS, "m" -> mS|>;
fluxes = <|"growth" -> rS nD (1 - nD/kS), "control" -> uD nD, "predation" -> aS nD/(1 + aS hS nD) pD,
   "conversion" -> eS aS nD/(1 + aS hS nD) pD, "mortality" -> mS pD|>;
diffM3 = Simplify[{fluxes["growth"] - fluxes["control"] - fluxes["predation"], fluxes["conversion"] - fluxes["mortality"]} - rhsM3Dim[{nD, pD}, uD, symP]];
diffM2 = Simplify[({fluxes["growth"] - fluxes["control"] - fluxes["predation"], fluxes["conversion"] - fluxes["mortality"]} /. hS -> 0) - rhsM2Dim[{nD, pD}, uD, symP]];
diffM1 = Simplify[(fluxes["growth"] - fluxes["control"] - fluxes["predation"] /. pD -> 0) - rhsM1Dim[nD, uD, symP]];
recordT12["system diagram fluxes: growth - control - predation = dN/dt and conversion - mortality = dP/dt (models.wl); h -> 0 gives M2; P = 0 gives M1",
  diffM3 === {0, 0} && diffM2 === {0, 0} && diffM1 === 0, "differences: M3 " <> ToString[diffM3] <> ", M2 " <> ToString[diffM2] <> ", M1 " <> ToString[diffM1]];

boxT[c_, w_, hgt_, col_, lines_List] := {FaceForm[Lighter[col, 0.8]], EdgeForm[{col, AbsoluteThickness[2]}],
  Rectangle[c - {w, hgt}/2, c + {w, hgt}/2, RoundingRadius -> 1.5],
  Text[Column[lines, Alignment -> Center, Spacings -> 0.2], c]};
arrT[pts_, col_: GrayLevel[0.25], dash_: None] := {col, AbsoluteThickness[2], If[dash === None, {}, Dashed], Arrowheads[0.025], Arrow[pts]};
lab[s_, pos_, off_: {0, 0}, size_: 11] := Text[Style[s, size, FontFamily -> "Helvetica"], pos, off];
figSystem = Graphics[{
   (* 系统边界 *)
   {FaceForm[None], EdgeForm[{GrayLevel[0.4], AbsoluteThickness[1.5], Dashing[{0.012, 0.008}]}], Rectangle[{0, 0}, {78, 56}, RoundingRadius -> 2]},
   lab[Style["System boundary: a hypothetical mountain\[Dash]farmland management area in Henan", Bold], {2, 53.5}, {-1, 0}, 12],
   lab["well-mixed area totals; time in years; resources summarised by the carrying capacity K", {2, 50.5}, {-1, 0}, 10],
   (* 状态变量 *)
   boxT[{18, 30}, 24, 10, RGBColor[0.85, 0.35, 0.1], {Style["Wild boar  N", Bold, 14, FontFamily -> "Helvetica"], Style["(head)", 11, FontFamily -> "Helvetica"]}],
   boxT[{60, 30}, 24, 10, RGBColor[0.2, 0.45, 0.7], {Style["Leopard  P", Bold, 14, FontFamily -> "Helvetica"], Style["(individuals; one representative predator)", 10, FontFamily -> "Helvetica"]}],
   (* 增长 *)
   arrT[{{18, 46}, {18, 35.2}}, RGBColor[0.3, 0.6, 0.35]],
   lab["net growth (births \[Minus] natural deaths)", {19.5, 44}, {-1, 0}, 10],
   lab[Row[{"r N (1 \[Minus] N/K)"}], {19.5, 40.5}, {-1, 0}, 12],
   (* 捕食与转化 *)
   arrT[{{30.2, 31.5}, {47.8, 31.5}}],
   lab["boar killed:  F(N) P", {39, 34}, {0, 0}, 11],
   lab["leopard gain:  e F(N) P", {39, 28.2}, {0, 0}, 11],
   lab[Row[{"F(N) = a N / (1 + a h N)   (M3)"}], {39, 24.5}, {0, 0}, 10],
   lab["F(N) = a N   (M2, h = 0)", {39, 21.8}, {0, 0}, 10],
   (* 控制 *)
   arrT[{{18, 24.8}, {18, 14.2}}],
   lab["removal  u N", {19.5, 19.5}, {-1, 0}, 12],
   boxT[{18, 9}, 28, 10, GrayLevel[0.45], {Style["Human control", Bold, 12, FontFamily -> "Helvetica"],
     Style["constant rate u (1/yr), adjustable", 10, FontFamily -> "Helvetica"], Style["effort: H = \[Integral] u N dt (head)", 10, FontFamily -> "Helvetica"]}],
   (* 豹死亡 *)
   arrT[{{60, 24.8}, {60, 12}}],
   lab["mortality  m P", {61.5, 18.5}, {-1, 0}, 12],
   (* 情景：豹到达 *)
   arrT[{{92, 41}, {68, 35.3}}, RGBColor[0.2, 0.45, 0.7], True],
   lab[Column[{"scenario: P(0) = P0 leopards arrive", "(conditional recovery; no return", "year predicted, no release plan)"}, Alignment -> Left, Spacings -> 0.1], {81, 46.5}, {-1, 0}, 10],
   (* 边界之外 *)
   {FaceForm[GrayLevel[0.96]], EdgeForm[{GrayLevel[0.6], AbsoluteThickness[1]}], Rectangle[{81, 16}, {119, 37}, RoundingRadius -> 1.5]},
   lab[Style["Outside the boundary (not modelled)", Bold], {83, 34.5}, {-1, 0}, 11],
   lab[Column[{"\[Bullet] space: positions, terrain, migration", "\[Bullet] age, sex, disease, seasons", "\[Bullet] other prey of the leopard", "\[Bullet] vegetation dynamics (only K)",
      "\[Bullet] crop damage, monetary loss", "\[Bullet] climate (background only)", "\[Bullet] human population", "\[Bullet] demographic randomness, extinction", "   of small numbers (deterministic ODE)"}, Alignment -> Left, Spacings -> 0.25],
    {83, 32.5}, {-1, 1}, 10]},
  PlotRange -> {{-1, 120}, {-6, 57}}, ImageSize -> 1000,
  Epilog -> {lab["Model ladder:  M0 growth only  \[Rule]  M1 + control u  \[Rule]  M2 + predation F = aN  \[Rule]  M3 saturating F = aN/(1 + ahN)  \[Rule]  M4 control strategies compared in M3   (side branches: M1b, M5)", {59, -3.5}, {0, 0}, 10]},
  PlotLabel -> Style["T12 \[CenterDot] system boundary and the growth, predation and control relations (M3; dN/dt = growth \[Minus] predation \[Minus] removal, dP/dt = gain \[Minus] mortality)", 13, FontFamily -> "Helvetica"]];


exportFig["T12_system_diagram", figSystem];
exportCSV["T12_system_diagram_checks", {"check", "result", "detail"}, checksT12d];
