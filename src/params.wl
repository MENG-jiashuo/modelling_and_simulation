(* ::Package:: *)
(* src/params.wl — 项目唯一的参数配置（T01）
   规则（CLAUDE.md §8–9）：
   - 所有数值只写在这里；其他文件通过 pv["name"] 读取。
   - 每个参数记录 value / unit / source / range / note。
   - source = "scenario" 表示没有直接文献数值、由情景假设或量级推理给出；不能当作实测值引用。
   - 管理区情景：河南洛阳栾川县（伏牛山区）山地—农田相邻区，县域总量模型（design.md §2、spec.md §2.1）。
*)

refs = <|
  "Xinhua2024" -> "新华社, 2024-12-10, 野猪“撒野”怎么办？（河南栾川野猪致害与种群调控报道）. https://www.xinhuanet.com/politics/20241210/a2a08c2ebcd742b09e0bff684fbae104/c.html",
  "Servanty2011" -> "Servanty, S., Gaillard, J.-M., Ronchi, F., Focardi, S., Baubet, E. & Gimenez, O. (2011). Influence of harvesting pressure on demographic tactics: implications for wildlife management. Journal of Applied Ecology 48, 835-843. doi:10.1111/j.1365-2664.2011.02017.x",
  "Frontiers2024" -> "Human activities reshape the spatial overlap between North Chinese leopard and its wild ungulate prey. Frontiers in Zoology (2024). doi:10.1186/s12983-024-00545-z",
  "BieberRuf2005" -> "Bieber, C. & Ruf, T. (2005). Population dynamics in wild boar Sus scrofa: ecology, elasticity of growth rate and implications for the management of pulsed resource consumers. Journal of Applied Ecology 42(6), 1203-1213. doi:10.1111/j.1365-2664.2005.01094.x"
|>;

params = <|
  (* ---------------- 野猪 ---------------- *)
  "r" -> <|"value" -> 0.5, "unit" -> "1/yr", "source" -> "BieberRuf2005",
    "range" -> {0.2, 0.5},
    "note" -> "野猪有效净增长率（低密度、无人为控制）。基线与上限：BieberRuf2005 Table 3 好年景（橡子/山毛榉大丰收 + 暖冬）渐近 lambda=1.63，r=ln 1.63=0.49/yr，取 0.5；它是增长最快的情形（同文：中等 1.09、差 0.85、好坏随机交替的长期平均 lambda_s=1.05）。该文模型无密度依赖、存活率主要来自有狩猎的种群，所以无狩猎时 r 可能略高，文中未给数值。下限：Servanty2011 渐近 lambda=1.242/1.115（已含狩猎死亡，ln=0.217/0.109），取 0.2；且 r 必须大于 u0=0.15，否则 K=N0/(1-u0/r) 的校准不成立。2026-12-07 由 {0.2,1.0} 改为 {0.2,0.5}（经组内确认）。"|>,
  "N0" -> <|"value" -> 7000., "unit" -> "boar", "source" -> "Xinhua2024",
    "range" -> {5000., 10000.},
    "note" -> "栾川县全县野猪种群估算“7000头以上”（下限估计；估算方法与年份报道未说明）。作为初始条件，不作为 2026 年现状。"|>,
  "u0" -> <|"value" -> 0.15, "unit" -> "1/yr", "source" -> "scenario",
    "range" -> {0., 0.6},
    "note" -> "现行人为控制率（连续移除率，不是每年固定头数）。c0=u0/r=0.3。无直接数据。"|>,
  "K" -> <|"value" -> 10000., "unit" -> "boar", "source" -> "scenario",
    "range" -> {7000., 20000.},
    "note" -> "环境容量。由假设“N0 约为现行控制 u0 下的 M1 平衡”反推：K=N0/(1-u0/r)=10000。这是校准假设，不是调查值。"|>,
  "Ntarget" -> <|"value" -> 3500., "unit" -> "boar", "source" -> "scenario",
    "range" -> {2000., 5000.},
    "note" -> "管理目标：降至 2024 估算值的一半。纯情景目标，无致害—密度关系数据支持。x_target=0.35。"|>,
  "T" -> <|"value" -> 30., "unit" -> "yr", "source" -> "scenario",
    "range" -> {10., 50.},
    "note" -> "管理评价窗口（E4/E5 用）。约为 15 个野猪增长时间尺度 1/r。"|>,

  (* ---------------- 天敌（华北豹，恢复情景） ---------------- *)
  "h" -> <|"value" -> 0.02, "unit" -> "leopard*yr/boar", "source" -> "scenario",
    "range" -> {0.01, 0.05},
    "note" -> "每只豹处理一头野猪的有效时间；1/h=50 头/豹/年 为饱和捕食上限（若野猪是唯一猎物）。量级推理：大型猫科约每 1 周捕获 1 头大型猎物。待文献核实。"|>,
  "a" -> <|"value" -> 0.015, "unit" -> "1/(leopard*yr)", "source" -> "scenario",
    "range" -> {0.005, 0.03},
    "note" -> "基础捕食系数。取值使天敌数量尺度 P_s=r/a≈33 只（县域尺度上可想象的恢复种群量级），并给出 q=ahK=3。"|>,
  "e" -> <|"value" -> 0.01, "unit" -> "leopard/boar", "source" -> "scenario",
    "range" -> {0.005, 0.02},
    "note" -> "有效转换系数：约每捕食 100 头野猪支持 1 只新增豹。须满足 e>m*h=0.004（M3 共存条件）。"|>,
  "m" -> <|"value" -> 0.2, "unit" -> "1/yr", "source" -> "scenario",
    "range" -> {0.1, 0.3},
    "note" -> "豹死亡率（平均寿命约 5 年的量级）。待文献核实。"|>,
  "P0" -> <|"value" -> 2., "unit" -> "leopard", "source" -> "scenario",
    "range" -> {1., 10.},
    "note" -> "已到达的少量天敌（M2/M3 核心实验用小但正的 P0；design.md M2 节）。"|>,

  (* ---------------- M5 支线（离散年繁殖，思想实验；design.md v1.3 M5 节） ---------------- *)
  "cd" -> <|"value" -> 0., "unit" -> "1 (fraction removed per year)", "source" -> "scenario",
    "range" -> {0., 0.5},
    "note" -> "M5 每年移除比例（按繁殖前数量）。取 0（无控制）是离混沌最近的情形；控制只会降低 mu=1+rho-cd。"|>,
  "lambdaLight" -> <|"value" -> 1.242, "unit" -> "1 (annual multiplier)", "source" -> "Servanty2011",
    "range" -> {1.242, 1.242},
    "note" -> "轻度狩猎野猪种群的渐近 lambda（已含狩猎死亡）。M5 图中作为现实参照线。"|>,
  "lambdaHeavy" -> <|"value" -> 1.115, "unit" -> "1 (annual multiplier)", "source" -> "Servanty2011",
    "range" -> {1.115, 1.115},
    "note" -> "重度狩猎野猪种群的渐近 lambda（已含狩猎死亡）。M5 图中作为现实参照线。"|>,
  "lambdaGood" -> <|"value" -> 1.63, "unit" -> "1 (annual multiplier)", "source" -> "BieberRuf2005",
    "range" -> {1.63, 1.63},
    "note" -> "好年景（大丰收 + 暖冬）渐近 lambda，Table 3。M5 图中作为现实参照线。"|>,
  "lambdaLongRun" -> <|"value" -> 1.05, "unit" -> "1 (annual multiplier)", "source" -> "BieberRuf2005",
    "range" -> {1.046, 1.058},
    "note" -> "丰歉年随机交替（平均每 7 年一次大丰收、34% 年份歉收）下的随机增长率 lambda_s，Table 4（95% CI 1.046-1.058）。"|>,
  "lambdaYearMax" -> <|"value" -> 3.0, "unit" -> "1 (annual multiplier)", "source" -> "BieberRuf2005",
    "range" -> {0.3, 3.0},
    "note" -> "BieberRuf2005 讨论部分引用 Feichtner (1998) 30 年狩猎记录算出的逐年 lambda 范围 0.3-3.0，作者认为含抽样误差。是单年波动，不是持续增长率；M5 中只作对照。"|>
|>;

(* ---------------- 纯数学扫描参数（不对应具体生态情景，design.md §3.6） ---------------- *)
scanParams = <|
  "cRange" -> {0., 1.5}, "cStep" -> 0.01,
  "M1b_qHyst" -> 3., "M1b_qNoHyst" -> 0.5,
  "M1b_y0Range" -> {0.5, 1.6}, "M1b_y0Step" -> 0.001,
  "M1b_cMain" -> 0., "M1b_cBaseline" -> 0.3,
  "M1b_Tsettle" -> 4000., "M1b_kick" -> 1.*^-6,
  (* M5：只在 mu∈[1,4] 内扫描（mu>4 时轨道变负，模型失效） *)
  "M5_muRange" -> {1., 4.}, "M5_muStep" -> 0.001,
  "M5_fineRange" -> {2.95, 3.58}, "M5_fineStep" -> 1.*^-4,
  "M5_muBreak" -> 4.05
|>;

(* ---------------- 数值设置 ---------------- *)
numerics = <|
  "seed" -> 2026,
  "refPrecisionGoal" -> 12, "refAccuracyGoal" -> 14,
  "M1_tauEnd" -> 2000.,
  "convergeTol" -> 0.01,
  (* M5 迭代设置 *)
  "M5_nTrans" -> 5000, "M5_nLyap" -> 100000, "M5_nTransFine" -> 100000,
  "M5_nPlot" -> 150, "M5_periodTol" -> 1.*^-6, "M5_nFixedTest" -> 20000
|>;

(* ---------------- 访问与派生量 ---------------- *)
pv[name_String] := params[name, "value"];
physValues[] := AssociationMap[pv, Keys[params]];

(* 无量纲组合（design.md §3） *)
nondimGroups[p_Association] := <|
  "c" -> p["u0"]/p["r"],
  "q" -> p["a"] p["h"] p["K"],
  "alpha" -> p["e"] p["a"] p["K"]/p["r"],
  "delta" -> p["m"]/p["r"],
  "x0" -> p["N0"]/p["K"],
  "y0" -> p["a"] p["P0"]/p["r"],
  "xTarget" -> p["Ntarget"]/p["K"],
  "tauT" -> p["r"] p["T"],
  "ts" -> 1/p["r"],
  "Ps" -> p["r"]/p["a"]
|>;
nondimGroups[] := nondimGroups[physValues[]];

(* M5：连续 r 换算为年繁殖增量 rho。匹配一年内的低密度指数增长：1 + rho = e^r（design.md M5 节）。
   另一种换算 rho = r*dt 对应 Euler 法，只在讨论数值伪影时使用。 *)
rhoFromR[r_] := Exp[r] - 1;
muM5[rho_, cd_] := 1 + rho - cd;

(* 参数表打印（给 notebook / 报告用） *)
paramTable[] := Dataset[KeyValueMap[
  <|"symbol" -> #1, "value" -> #2["value"], "unit" -> #2["unit"],
    "source" -> #2["source"], "range" -> #2["range"]|> &, params]];
