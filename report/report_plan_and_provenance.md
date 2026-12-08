# 最终报告：格式、结构与数据出处

> 用途：给写报告的组员用（T13）。本文件**不包含报告的分析和结论段落**（CLAUDE.md §9）。
> 它只整理三件事：报告的格式建议、各节要覆盖的内容、每张图和每个数字是怎么算出来的。
> 所有数字都来自 `results/` 下的 CSV 或 `docs/progress.md` 的记录；括号里给出文件名，方便核对。
> 整理日期：2026-12-07（T12 完成后，提交 226d991 之后）。

---

## 0. 课程要求原文要点（Assessment/README.md）

- **篇幅**：No word limit，Anchor to 3000 words。
- **提交**：Blackboard。**截止 10/12/2026 16:00**（英国时间）。我们的目标是 12/9 晚上提交。
- **附件**：GitHub 仓库链接，仓库里放结构清晰的 Wolfram notebook。
- **主题**：Circle of Life in the Animal Kingdom（Danby 第 6 章）。
- **评分标准**：由 5 条学习目标展开，见下表第 1 列。第 3 列是我们能拿出的证据。

| 学习目标（原文加粗部分） | 细项 | 我们的证据（报告章节 → 图 / 文件） |
|---|---|---|
| Construct numerical and mathematical models | 界定范围与情境 | §1–2 → 图 1 系统图 |
| | 变量、参数、假设 | §2 → 表 1 参数表（`src/params.wl`） |
| | 从最小模型逐步加复杂度 | §3 → M0 → M1 → M2 → M3（主线），M1b、M5（支线） |
| Apply a range of numerical and computational methods | 数值实现 | §5 → 自写 Euler/RK4、NDSolve、FindRoot、Eigenvalues、参数扫描 |
| | 特征时间与无量纲化 | §4 → 尺度 K、1/r、r/a；无量纲组 c、q、α、δ |
| Analyse algorithms for stability, accuracy, complexity | 不动点、相空间、混沌 | §6 → 相图、M5 的 Feigenbaum 图 + Lyapunov 指数 |
| | 分岔及驱动参数 | §6 → 跨临界（c = 1）、鞍结 + 迟滞（M1b）、Hopf（c_H、K_H）、倍周期（M5） |
| | 参数与初值 ensemble | §8 → T11（1000 个样本 × 5 个控制率） |
| Interpret simulation results | 解释数值结果 | §6–8 |
| | 用预测论证干预 | §7 → E2、E4 干预比较 |
| Represent results graphically | 系统图、时间演化、相图、分岔图 | 图 1–13 |
| | 动画或交互 | notebook 04 第 4 节 Manipulate；报告放快照图 |
| | notebook 清晰并给出仓库链接 | 附录 A |
| | 正确引用 | 参考文献 |

---

## 1. 报告格式建议

| 项目 | 建议 | 说明 |
|---|---|---|
| 语言 | 英文 | 课程材料是英文 |
| 文件 | 一个 PDF，A4，单栏，正文 11 pt，页边距约 2.5 cm | |
| 字数 | 正文约 3000–3500 词 | 课程写的是 anchor，不是上限；以 3000 为目标，宁可精简文字、靠图表承载信息 |
| 字数不计入 | 图注、表格、公式、参考文献、附录 | 这是常见约定，课程没写明，**请向老师或 Blackboard 说明确认** |
| 封面 / 首页 | 题目、两位作者姓名与学号、模块代号 DESE71019、日期、**GitHub 链接**、字数 | 链接放首页，老师一眼能看到 |
| 章节 | 编号（1、1.1…） | 与 notebook 章节一一对应，便于老师对照 |
| 公式 | 编号 (1)、(2)…；正文引用编号 | 有量纲方程和无量纲方程都要编号 |
| 图 | 编号 + 图注 | 图注写清：模型、参数（与基线不同的那几个）、数据文件或 notebook 章节 |
| 单位 | 野猪 head，豹 leopards，时间 yr，速率 /yr；无量纲时间 τ = rt | 全文统一 |
| 引用格式 | 推荐 Harvard（作者-年份） | 全文只用一种格式 |
| 必须引用 | Danby (1997) 第 6 章、课程仓库 | CLAUDE.md §11 |
| AI 使用声明 | 按课程规定写 | 仓库里的 CLAUDE.md 和 progress.md 能看出用了 Claude，**提交前要确认规定** |
| 可复现说明 | 一句话写明 Mathematica 15.0.1、随机种子 2026、notebook 运行顺序 | 细节放附录 A 和仓库 README |

---

## 2. 报告结构（建议字数合计约 3400 词）

每一节列出：要回答什么、用哪张图、可以引用的数字。**分析和结论的文字由组员自己写。**

### 摘要 Abstract（约 150 词）
- 写：问题、模型路线、方法、两三个最重要的定量结果。
- 摘要里出现的数字只从下面第 4 节"关键数字索引"里取。

### 1 引言与背景 Introduction（约 300 词）
- **要回答**：
  - 为什么研究河南野猪：栾川约 7000 头以上（新华社 2024）、致害、防控成本；
  - 为什么考虑天敌恢复：华北豹与有蹄类的关系（Frontiers in Zoology 2024）；
  - 核心问题与 5 个子问题（`docs/spec.md` §1）。
- **图**：图 1 系统图 `T12_system_diagram`。
- **注意**：天敌恢复是条件情景，不是预测（spec.md §2.1）。

### 2 系统范围、变量与假设 Scope, variables, assumptions（约 300 词）
- **要回答**：
  - 系统边界：县域总量、均匀混合、不分年龄和性别、天敌只吃野猪；
  - 哪些参数有文献，哪些是 scenario；
  - 主要简化（spec.md §2.2）。
- **表 1**：参数表。从 notebook 01 第 2 节或 `src/params.wl` 导出，列：符号、数值、单位、来源、范围。
  - 有文献的：N₀ = 7000（Xinhua2024）；r = 0.5 /yr（Bieber & Ruf 2005：好年景 λ = 1.63，r = ln 1.63 = 0.49）；r 的下限 0.2（Servanty et al. 2011：λ = 1.242 / 1.115）。
  - scenario：u₀ = 0.15 /yr，K = 10 000（由 K = N₀/(1 − u₀/r) 反推），N_target = 3500，T = 30 yr，a = 0.015，h = 0.02，e = 0.01，m = 0.2，P₀ = 2。

### 3 模型层级 Model hierarchy（约 500 词）
- **要回答**：每一步加了什么机制、为什么加、退化时能不能回到上一个模型。
- **公式**（design.md §1）：
  - M0：dN/dt = rN(1 − N/K)
  - M1：再减去 uN
  - M1b（支线）：天敌数量固定为 P₀ 的 Holling II 捕食
  - M2：线性捕食 aNP，天敌方程 dP/dt = eaNP − mP
  - M3：饱和捕食 F(N) = aN/(1 + ahN)
  - M5（支线，思想实验）：年度差分方程 N_{n+1} = N_n + ρN_n(1 − N_n/K) − c_d N_n
- **退化关系**（T04 已用符号检查）：
  - h = 0 时 M3 → M2；
  - P = 0 时 M2 → M1；
  - u = 0 时 M1 → M0。
- **注意**：
  - Logistic 捕食和饱和捕食在课程材料里已经有，要写"引用并应用"，不能当成首创（design.md §6）；
  - M5 要在这一节就说明它是思想实验。

### 4 无量纲化与特征时间 Non-dimensionalisation（约 250 词）
- **要回答**：尺度怎么选、链式法则怎么代入、得到哪几个无量纲组、各自的物理意义。
- **推导**：至少展示一次 M1 和一次 M3 的完整推导（design.md §3.2–3.3）。
- **数字**（T01、T04）：
  - 尺度：N_s = K = 10 000 头，t_s = 1/r = 2 年，P_s = r/a = 33.3 只；
  - 无量纲组：c₀ = u/r = 0.3，q = ahK = 3，α = eaK/r = 3，δ = m/r = 0.4；
  - 初值与目标：x₀ = 0.7，y₀ = 0.06，x_target = 0.35，τ_T = 15。
- **时间尺度对比**：
  - M3 基线衰减时间 128.6 年（T07），M2 是 30.0 年（T08）；
  - 评价窗口是 30 年。
- **验证**（T04）：31/31 项通过；有量纲和无量纲的数值解，反变换后最大差 1.6e-15 K（M1）；M3 的差为 2.1e-12（T07）。

### 5 数值方法与验证 Numerical methods（约 350 词）
- **要回答**：方法的精度、稳定性、计算成本，以及生产计算为什么用 NDSolve。
- **图**：图 4 `T05_convergence`；可选图 5 `T05_M3_annual_step_phase` 或 `T05_cost`。
- **数字**（T05）：
  - 收敛斜率：Euler 0.999 / 1.005 / 1.000，RK4 3.983 / 3.994 / 4.002（M0 / M1 在 c = 1 / M3）；
  - 计算成本（达到误差 1e-3）：Euler 约 1252 次右端计算，RK4 约 80 次；
  - 运行时间：RK4 每步耗时约为 Euler 的 **8 倍**（progress.md 原写 7 倍，按数据应为 7.8–8.0）；
  - Euler 稳定界：在 M0 上 Δτ < 2；在 M3 共存点上 Δτ < 0.2713（= 0.543 年）；
  - 年步长 Euler（Δτ = 0.5）用在 M3 上会产生假持续振荡，x 在 [0.100, 0.415]；同步长的 RK4 与 NDSolve 一致到 1e-6；
  - RK4 大步长会收敛到假不动点：Δτ ≥ 2.746 时停在 x = 0.9498 附近（线性界是 2.785）。
- **生产计算设置**：NDSolve，PrecisionGoal 12，AccuracyGoal 14，MaxSteps ∞，InterpolationOrder → All（`refOpts[]`，`src/analysis.wl`）。
- **注意**：Euler 的倍周期和混沌是数值伪影，要和 §6 的 M5 分开写（CLAUDE.md §9）。

### 6 平衡点、相空间与分岔 Equilibria and bifurcations（约 550 词）
- **要回答**：
  - 各模型的平衡点和稳定性；
  - 分岔类型和驱动参数；
  - 混沌只出现在哪里、离现实参数有多远。
- **图**（选 4–5 张）：
  - `T03_M1_bifurcation_c`（跨临界）
  - `T08b_hysteresis_loop`（鞍结 + 迟滞）
  - `T07_M3_phase_c0_limit_cycle`（极限环）
  - `T08_control_scan_M1_M2_M3` 或 `T08_stability_maps`
  - `T11b_M5_feigenbaum_lyapunov`
- **数字**：见第 4 节索引的 B、C、D 组。
- **注意**：
  - 二维连续模型没有混沌（Poincaré–Bendixson）；
  - 称为混沌必须有 λ_L > 0；
  - 称为分岔必须有特征值验证。

### 7 干预比较 Interventions（约 450 词）
- **要回答**（spec.md 子问题 2、4）：
  - 同样的控制率下，天敌带来多少增量（E2）；
  - 不同恒定控制率的效果和投入（E4）；
  - 停止控制后多久反弹。
- **图**：`T09_E2_timeseries_baseline`、`T10_E4_tradeoff`；可选 `T10_E4_timeseries_stop`。
- **数字**：见第 4 节索引的 E 组。
- **注意**：
  - 30 年终点仍是暂态，不能当平衡写；
  - "相同投入"要用匹配累计移除 H 的比较（`T10_matched_budget.csv`），不能用"控制率相同"代替；
  - u = 0.45 时 P 最低 0.78 只：连续模型里"不到 1 只豹"没有直接的现实含义。

### 8 敏感性与 ensemble（约 350 词）
- **要回答**（spec.md 子问题 5）：结论对参数和初值稳不稳健。
- **图**：`T11_E5_target_share`、`T11_E5_classes_and_gain`；可选 `T11_E5_initial_conditions`。
- **数字**：见第 4 节索引的 F 组。
- **注意**：
  - 抽样是情景范围上的均匀分布，"达标比例"不能写成现实成功概率；
  - 5000 次 M3 运行中有 922 次在 30 年内 N < 1 头，确定性模型不能表示灭绝（atto-fox 问题），要写进局限。

### 9 讨论与局限 Discussion（约 300 词）——组员自己写
- 可以参考的素材：
  - spec.md §2.2 的简化；
  - 天敌参数全是 scenario；
  - 均匀抽样；
  - 确定性模型；
  - 第 5 节"与预测不一致的结果"。

### 10 结论 Conclusion（约 150 词）——组员自己写

### 附录（不计字数）
- **A. 仓库与 notebook 导航**：链接、5 个 notebook 的顺序和各节标题（见本文件第 3.1 节）、运行环境。现成的 LaTeX 见 `report/latex_snippets.tex`。
- **B. 交互图**：`T12_manipulate_snapshots` 加一句说明"交互版在 notebook 04 第 4 节"。
- **C. 跨实验核对表**：`T12_cross_check.csv`，44 一致、0 不一致、1 排除。
- **D. 次要图**：正文没放的图（第 3.3 节列出）。
- **E. AI 使用声明**。

---

## 3. 每张图是怎么来的

### 3.1 共用设置（所有实验通用）

| 项目 | 内容 | 位置 |
|---|---|---|
| 参数 | 只在 `src/params.wl`；读取方法 `pv["r"]`、`physValues[]` | notebook 01 第 2 节 |
| 模型方程 | `src/models.wl`：`rhsM1Dim`、`rhsM2Dim`、`rhsM3Dim` 及对应的无量纲版本、`mapM5Dim` 等 | |
| 生产积分 | NDSolve + `refOpts[]` = PrecisionGoal 12、AccuracyGoal 14、MaxSteps ∞、InterpolationOrder → All | `src/analysis.wl` |
| 自写积分器 | `eulerStep`、`rk4Step`、`integrateFixed`；放大因子 1 + z 与 RK4 的四次多项式 | `src/integrators.wl` |
| 稳定性 | 解析 Jacobian（`jacobian2D`）+ `Eigenvalues`；分岔点用 FindRoot 求 Re λ = 0 | `src/analysis.wl` |
| 管理仿真 | `simulateMgmt`：把 N、P 和累计移除 H 一起积分，H′ = u(t)N | `src/analysis.wl` |
| 评价指标 | `mgmtMetrics`，定义见下 | `src/analysis.wl` |
| 随机种子 | `SeedRandom[2026]` | `params.wl` 中的 `numerics` |
| 软件 | Mathematica 15.0.1，wolframscript 1.14.0 | progress.md 开头 |

**评价指标的计算方法**（experiments.md §2）：
- **T_exc**（超过目标 3500 的总时长）：
  1. 在 0.01 年的网格上找 N − 3500 的变号点；
  2. 在每个区间用 Brent 法求精确穿越时刻；
  3. 把 N > 3500 的各段时长相加。
- **H**（累计移除）：直接取增广变量 H(30)，H′ = uN。
- **N_peak、N_min**：在 0.005 年的网格上取最大值、最小值。
- **尾段**：20–30 年 N 的最小值、最大值；均值用 NIntegrate 算。
- **达标**（T11）：尾段最大值 ≤ N_target。
- **停控反弹**（T10）：第 30 年起令 u = 0，再积分 60 年，记录 N 第一次超过 3500 的时间；60 年内没超过的记为"观察窗口内未达到"。
- **长期状态**：由 T08 的解析条件判断（天敌入侵率、Hopf 条件），并用 Jacobian 特征值复核。

**notebook 与脚本的对应**：

| notebook | 章节 | 脚本 |
|---|---|---|
| 01_M0_M1_M1b | 1 系统图（T12）；2 参数（T01）；3 M0/M1（T03）；4 无量纲化（T04）；5 M1b（T08b） | `T12_system_diagram`、`T03_M0_M1`、`T04_nondim`、`T08b_M1b_hysteresis` |
| 02_numerics | 1 积分器；2 收敛阶；3 成本；4 大步长稳定性；5 M3 共存点与年步长 | `T05_numerics` |
| 03_M2_M3 | 1 M2（T06）；2 M3（T07）；3 扫描与分岔（T08） | `T06_M2`、`T07_M3`、`T08_scans` |
| 04_interventions_ensemble | 1 E2（T09）；2 E4（T10）；3 E5（T11）；4 Manipulate（T12）；5 交叉核对（T12） | `T09…`、`T10…`、`T11…`、`T12_interactive`、`T12_cross_check` |
| 05_M5_chaos | 1 不动点、倍周期、Lyapunov、离混沌的距离；2 混沌与数值伪影 | `T11b_M5` |

### 3.2 建议放进正文的图（13 张）

每行写：用的模型、怎么算的、图上看什么、数据文件、通过的检查。

**图 1 `T12_system_diagram`：系统边界与模型关系**（核心图 1）
- 来源：`src/experiments/T12_system_diagram.wl`；notebook 01 §1。
- 内容：
  - 三个方框：野猪 N、豹 P、人为控制 u；
  - 箭头标出各通量：增长 rN(1 − N/K)、捕食 F(N)P、转化 eF(N)P、死亡 mP、移除 uN；
  - 虚线箭头表示"P(0) = P₀ 只豹到达"的情景；
  - 右侧框列出边界外的因素；
  - 底部是模型阶梯 M0 → M3 和两条支线。
- 检查：
  - 把图中各通量写成符号式，与 `rhsM3Dim` 相减，化简后差为 {0, 0}；
  - h → 0 时与 M2 差 {0, 0}，P = 0 时与 M1 差 0（`results/T12_system_diagram_checks.csv`）。

**图 2 `T03_M1_bifurcation_c`：M1 的跨临界分岔**
- 来源：`T03_M0_M1.wl`；notebook 01 §3。
- 计算：
  - 对 c = u/r ∈ [0, 1.5]（步长 0.01）用 NDSolve 积分到 τ = 2000，取终值；
  - 与理论分支 x* = max(1 − c, 0) 对比；
  - 稳定性来自一维特征值 f′(x*)。
- 结果：|c − 1| ≥ 0.05 时最大误差 1.4e-16；c = 1 时为代数衰减 x₀/(1 + x₀τ)，误差 1.5e-14（`T03_M1_scan_c.csv`）。
- 配套图：
  - `T03_M1_relaxation_rate`：测得的弛豫率与 |1 − c| 对比，最大相对误差 0.21%；
  - `T03_M1_time_series`：有量纲的 N(t)，u = 0.15 / 0.3 / 0.45 / 0.5（`T03_M1_physical_u.csv`）。

**图 3 `T08b_hysteresis_loop`：M1b 的鞍结分岔与迟滞**（核心图 8，支线）
- 来源：`T08b_M1b_hysteresis.wl`；notebook 01 §5。
- 计算（准静态扫描）：
  - y₀ 按 0.001 的步长先上行、再下行；
  - 每一步积分 τ = 4000，从上一步的终值加 1e-6 出发；
  - 理论跳变点：y_SN = [1 + q(1 − c)]²/(4q)，y_TC = 1 − c。
- 结果（`T08b_summary.csv`）：
  - q = 3、c = 0：上行在 1.334 跳变（理论 1.33333），下行在 0.998 跳变（理论 1）；
  - q = 3、c = 0.3：0.801 / 0.698（理论 0.80083 / 0.7）；
  - q = 0.5：没有迟滞。
- 物理换算：c = 0 时双稳窗口为 P₀ ≈ 33.3–44.4 只豹。
- 配套图：`T08b_hysteresis_controls`（q = 0.5 对照、c = 0.3）、`T08b_bistability_timeseries`（y₀ = 1.15 时的双稳轨迹，阈值 N = 861 头）。

**图 4 `T05_convergence`：Euler 与 RK4 的收敛阶**（核心图 5）
- 来源：`T05_numerics.wl`；notebook 02 §2。
- 计算：
  - 三个测试案例：M0（x₀ = 0.1，τ ≤ 10，对比解析解）、M1 在 c = 1（对比解析解）、M3 基线（τ ≤ 15，参考解用 NDSolve WorkingPrecision 32）；
  - Δτ 从 2⁻¹ 减半到 2⁻¹⁴；误差取 τ = 0, 0.5, … 网格上的最大误差；
  - 拟合区间事先固定为 Δτ ≤ 1/8 且误差 ≥ 1e-12。
- 结果：斜率 Euler ≈ 1.00，RK4 ≈ 3.98–4.00；RK4 在 Δτ < 1e-3 后进入舍入平台（约 1e-15）（`T05_convergence.csv`）。

**图 5（可选）`T05_cost`：达到同一精度的成本**
- 计算：
  - 左图横轴是右端计算次数（计数器实测：Euler 每步 1 次，RK4 每步 4 次）；
  - 右图横轴是 RepeatedTiming 测得的运行时间。
- 结果：达到误差 1e-3，Euler 约 1252 次、RK4 约 80 次（`T05_cost_to_tolerance.csv`）。
- **注意**：runtime 列每次重跑都有约 10% 的计时噪声，报告里只引用量级。

**图 5′（可选，替代图 5）`T05_M3_annual_step_phase`：年步长 Euler 在 M3 上产生假振荡**
- 计算：Δτ = 0.5（1 年）的 Euler 与 RK4 迭代 2000 τ；与 NDSolve 对比（`T05_M3_annual_step.csv`）。
- 结果：Euler 尾段 x 在 [0.100, 0.415] 振荡，且振幅不衰减；真解在 [0.2208, 0.2236] 内缓慢收敛。

**图 6 `T07_M3_phase_c0_limit_cycle`：停止控制时 M3 的极限环**（核心图 3）
- 来源：`T07_M3.wl`；notebook 03 §2。
- 计算：
  - c = 0 时，从内侧（平衡点 + 1e-6）和外侧（基线初值）两个起点积分到 τ = 3000；
  - 用 WhenEvent 记录 x 的每个极大值，比较尾段的周期和振幅；
  - 再用 WorkingPrecision 24 重算一次。
- 结果：
  - 两个起点的差 9.0e-12，相邻周期差 2e-10，高精度重算差 2.2e-11；
  - 周期 17.44 τ = 34.9 年；N 在 334–7010 头之间，P 在 13.3–78.8 只之间（`T07_M3_limit_cycle_c0.csv`）。
- 配套图：
  - `T07_M3_phase_c03`：c = 0.3 时为稳定焦点，特征值 −0.015556 ± 0.338267i；
  - `T07_M3_timeseries_physical`：有量纲的时间序列（`T07_M3_equilibria.csv`）。

**图 7 `T08_control_scan_M1_M2_M3`：同一控制轴上的 M1、M2、M3**（核心图 4）
- 来源：`T08_scans.wl`；notebook 03 §3。
- 计算：
  - c ∈ [0, 1.2] 共 121 个点；
  - 每个点用解析平衡和 Jacobian 特征值判断类型，再用 τ = 6000 的长积分核对；
  - Hopf 点用 FindRoot 求 Re λ(c) = 0；
  - 极限环振幅用内外两个起点确认。
- 结果（`T08_control_scan.csv`）：
  - 离转变点 > 0.005 的 117 个点，0 处不一致；
  - c_H = 0.222222222222，误差 2.9e-16；
  - c_T3 = 0.7778，c_T2 = 0.8667；
  - 振幅 ∝ (c_H − c)^½，测得斜率 0.5025，说明是 supercritical Hopf。
- 配套图：`T08_hopf_amplitude`（log-log 振幅图，`T08_hopf_amplitude.csv`）。

**图 8 `T08_stability_maps`（或 `T08_M3_K_scan_hopf`）：两参数稳定性图**
- 计算：
  - (u, K) 格点 10 101 个、(h, K) 格点 8827 个；每个格点算特征值并分类；
  - 叠加解析曲线：Hopf K_H(u) = (1 + 2ahN*)/[ah(1 − u/r)]，跨临界 K_T(u) = N*/(1 − u/r)；
  - 在曲线两侧抽查 6 个点做长积分。
- 结果：曲线以外 0 处不一致（`T08_map_uK.csv`、`T08_map_hK.csv`）。
- `T08_M3_K_scan_hopf`：
  - u = 0.15 时扫描 K 共 69 个点，K_H = 11 111.11；
  - 离 K_H、K_T 超过 2% 的 67 个点，0 处不一致（`T08_K_scan.csv`）。

**图 9 `T09_E2_timeseries_baseline`：同样控制率下天敌的增量**（核心图 2 / 6）
- 来源：`T09_E2_predator_effect.wl`；notebook 04 §1。
- 计算：
  - 三组只差 P₀：无天敌（P₀ = 0）、M2（P₀ = 2）、M3（P₀ = 2）；
  - u = 0.15，N₀ = 7000，T = 30 年；
  - 用 `simulateMgmt` + `mgmtMetrics` 算指标。
- 结果：见索引 E 组（`T09_baseline_metrics.csv`）。
- 检查：
  - 无天敌组与 logistic 解析解差 1.3e-11；
  - 复现了 T06 和 T07 的数字；
  - 改用 WorkingPrecision 24 后，指标相对变化 ≤ 1.2e-11（`T09_checks.csv`）。
- 配套图：
  - `T09_E2_P0_sensitivity`：P₀ = 1 / 2 / 5 / 10（`T09_P0_sensitivity.csv`）；
  - `T09_E2_increment_vs_u`：u = 0–0.30（`T09_u_scan_metrics.csv`）。

**图 10 `T10_E4_tradeoff`：效果与投入的权衡**（核心图 6）
- 来源：`T10_E4_strategies.wl`；notebook 04 §2。
- 计算：
  - u 从 0 到 0.48，步长 0.01；M3（P₀ = 2）与无天敌组各算一遍；
  - 横轴为 30 年累计移除 H，纵轴为指标（T_exc 等）；
  - 匹配预算：对 u 插值，找出给定 H* 对应的 u，可能有两个解，全部列出。
- 结果：见索引 E 组（`T10_u_grid.csv`、`T10_strategies.csv`、`T10_matched_budget.csv`）。
- 检查：
  - 无天敌组与解析式差 7.2e-11；
  - 改用 WorkingPrecision 24 后，策略排序不变（`T10_checks.csv`）。
- 配套图：`T10_E4_indicators_vs_u`、`T10_E4_timeseries_stop`（停控反弹）。

**图 11 `T11_E5_target_share`（加 `T11_E5_classes_and_gain`）：ensemble**（核心图 7）
- 来源：`T11_E5_ensemble.wl`；notebook 04 §3。
- 抽样：
  - r、K、a、h、e、m 在参数表范围内均匀抽样；剔除 e ≤ mh 的样本；
  - 抽 1131 次，得到 1000 个可行样本（`T11_samples.csv`）。
- 运行：
  - 每个样本 × u ∈ {0, 0.10, 0.15, 0.20, 0.30} × {M3, 无天敌}，共 10 000 次 NDSolve，耗时约 65 s；
  - 结果在 `T11_runs.csv`。
- 统计：
  - 达标比例，附 Wilson 95% 置信区间（`T11_target_share.csv`）；
  - 配对增益 ΔT_exc（`T11_paired_gain.csv`）；
  - 按长期状态分组（`T11_by_class_u015.csv`）。
- 检查（`T11_checks.csv`）：
  - 解析分类与特征值分类在 5000 个 (样本, u) 上 0 处不一致；
  - 40 个样本的 3000 年长积分全部与分类一致；
  - 无天敌组与解析式差 5.2e-9；
  - 比较定理 N_M3 ≤ N_M1 在 5000 对上全部成立。
- 配套图：
  - `T11_E5_indicators_by_strategy`（分位数）；
  - `T11_E5_initial_conditions`（N₀ × P₀ 网格，`T11_initial_conditions.csv`）；
  - `T11_E5_sample_size`（样本量稳定性）。

**图 11′ `T11_E5_prcc`：参数敏感性（偏秩相关，报告草稿中的图 13）**
- 来源：`src/experiments/T11_E5_prcc.wl`；notebook 04 §3b。只读 T11 的 CSV，不重新积分。
- 计算：
  - 数据：1000 个样本，M3 组，u = 0.15；输出量是是否达标（第 20–30 年 N ≤ 3500，0/1）；
  - 秩变换（并列取平均秩），每个参数和输出量分别对其余 5 个参数的秩做线性回归，两组残差的相关系数即 PRCC（Marino et al. 2008）；
  - bootstrap 2000 次给出 95% 区间；t 检验，自由度 n − 7。
- 结果（`results/T11_prcc.csv`）：h −0.650，e +0.591，m −0.371，a +0.338，r −0.188，K −0.186；所有 p < 1e-8。
- 检查：与队友草稿图、Python 独立实现一致到两位小数（`T11_prcc_predictions.csv`）。

**图 12 `T11b_M5_feigenbaum_lyapunov`：M5 的倍周期、混沌与现实参数范围**（核心图 9，支线）
- 来源：`T11b_M5.wl`；notebook 05。
- 计算：
  - 轨道图：μ ∈ [1, 4]，步长 0.001；每个 μ 先丢掉 5000 步暂态，再画 150 步；
  - Lyapunov 指数：λ_L = (1/n) Σ ln|f′(x_k)|，n = 100 000；
  - 倍周期点：用 FindRoot（WorkingPrecision 30）求 f^(2^k) 的乘子 = −1；
  - 顶轴标等效 r = ln μ，并标出参数表范围和文献 λ。
- 结果：见索引 D 组（`T11b_M5_lyapunov.csv`、`T11b_M5_bifurcations.csv`、`T11b_M5_distance_to_chaos.csv`）。
- 配套图：`T11b_M5_timeseries_sensitivity`（N₀ = 7000 与 7001 两条轨道的分离）。

**图 13 `T12_manipulate_snapshots`：交互图的静态快照**（核心图 3，交互的替代）
- 来源：`T12_interactive.wl`；notebook 04 §4。
- 内容：
  - 三列：u = 0.05 / 0.15 / 0.40；
  - 每列三行：N(t)、P(t)、相图（含零增长线和平衡点）；
  - 时间窗口 60 年。
- 检查（`T12_predictions.csv`）：
  - 滑块网格 21 114 个点上，面板显示的长期状态与特征值分类 0 处不一致；
  - 基线设置复现了 T09。

### 3.3 放附录或只在 notebook 里的图
- `T03_M0_analytic_vs_numeric`：M0 数值解与解析解的误差，最大 7.3e-12 K（`T03_M0_error.csv`）。
- `T05_large_step_timeseries`、`T05_orbit_diagram_step`：大步长 Euler 的倍周期与混沌（数值伪影），RK4 的假不动点（`T05_stability_M0.csv`、`T05_rk4_spurious.csv`）。
- `T05_M3_euler_stability`：在 M3 共存点附近，实测增长率与 ln|R(λΔτ)|/Δτ 对比，相对差 ≤ 7e-5（`T05_stability_M3.csv`）。
- `T06_M2_phase_portrait`、`T06_M2_timeseries_physical`、`T06_M2_invasion_rate`：M2 的稳定焦点和入侵率（`T06_M2_*.csv`）。
- 上文"配套图"里列出的其余各图。

---

## 4. 关键数字索引（报告里每个数字的出处）

格式：数字 —— 怎么算的 —— 文件。基线是 r = 0.5，K = 10 000，a = 0.015，h = 0.02，e = 0.01，m = 0.2，u = 0.15，N₀ = 7000，P₀ = 2，T = 30 年，N_target = 3500。

### A. 参数与尺度
- K = 10 000 —— 由 K = N₀/(1 − u₀/r) 反推，是校准假设 —— `params.wl`
- c₀ = 0.3，q = 3，α = 3，δ = 0.4，t_s = 2 年，P_s = 33.3 只 —— 按 design.md §3 的公式 —— `params.wl` 中的 `nondimGroups`
- 1/h = 50 头/豹/年 —— 饱和捕食上限 —— `params.wl`

### B. 平衡点与稳定性（解析值 + 特征值，T06 / T07）
- M1：N* = K(1 − u/r) = 7000 头；野猪存续阈值 u = r = 0.5 /yr（c = 1，跨临界）—— T03
- M2：N* = m/(ea) = 1333 头，P* = 18.9 只；特征值 −0.0667 ± 0.4714i（每 τ）；周期 26.7 年，衰减时间 30 年；Dulac 函数说明没有极限环 —— `T06_M2_equilibria.csv`、`T06_M2_checks.csv`
- M3：N* = m/[a(e − mh)] = 2222 头，与 u 无关；u = 0.15 时 P* = 26.54 只 —— `T07_M3_equilibria.csv`
- M3 基线特征值 −0.015556 ± 0.338267i：稳定焦点，衰减时间 128.6 年，振荡周期 37.1 年 —— `T07_M3_checks.csv`
- M3 在 c = 0：特征值 0.0444 ± 0.4298i，极限环周期 34.9 年，N 在 334–7010 头，P 在 13.3–78.8 只 —— `T07_M3_limit_cycle_c0.csv`
- 天敌入侵率（基线）：M3 0.1387 /yr，M2 0.85 /yr —— 用 eF(N_b) − m 算，N_b = K(1 − u/r) —— `T09_baseline_metrics.csv`

### C. 分岔点（FindRoot + 特征值，T08 / T08b）
- Hopf：c_H = 2/9，即 u_H = 0.111 /yr；横截条件 d(tr)/dc = −0.4；类型为 supercritical（振幅斜率 0.5025）—— `T08_checks.csv`
- Hopf 处周期 2π/ω_H = 17.21 τ = 34.41 年 —— T08 预测与结果
- K_H = 11 111 头（u = 0.15）；7778 头（u = 0）；8642 头（u = 0.05）—— 公式 K_H = (1 + 2ahN*)/[ah(1 − u/r)] —— `T08_K_scan.csv`、`T12_predictions.csv`
- u_H 随 K 变化：K = 10 000 / 15 000 / 20 000 时为 0.111 / 0.241 / 0.306 /yr —— `T08_map_uK.csv`
- 天敌消失（跨临界）：M3 c_T3 = 0.7778（u = 0.389），M2 c_T2 = 0.8667（u = 0.433）—— `T08_control_scan.csv`
- 处理时间的影响：h_loss = 0.040476（超过它天敌无法维持）；h 扫描里没有 Hopf —— `T08_h_scan.csv`
- M1b：y_SN = 1.33333，y_TC = 1（q = 3，c = 0）；双稳窗口 P₀ ≈ 33.3–44.4 只 —— `T08b_summary.csv`

### D. M5 与混沌（T11b）
- 倍周期点：μ₁ = 3，μ₂ = 1 + √6 = 3.449490，μ₃ = 3.5440904，μ₄ = 3.5644073；μ_∞ = 3.5699459 —— `T11b_M5_bifurcations.csv`
  - μ₃ 之后的对照表值请引用 Strogatz《Nonlinear Dynamics and Chaos》第 10 章。
- Feigenbaum 比值：4.751、4.656、4.668（趋向 4.6692）
- λ_L(4) = 0.693129（理论 ln 2 = 0.693147）；μ_∞ 到 4 之间 89.8% 的格点 λ_L > 0；周期 3 窗口在 μ = 3.835，λ_L = −0.31 —— `T11b_M5_lyapunov.csv`
- 现实范围：r ∈ [0.2, 0.5] 对应 μ ∈ [1.221, 1.649]，只有单调收敛的不动点；基线 μ = 1.649，λ_L = −1.05 /yr
- 混沌需要 r ≥ ln 3.5699 = 1.273 /yr，是参数上限 0.5 的 2.55 倍；年增长倍数 3.57 是好年景 λ = 1.63 的 2.19 倍 —— `T11b_M5_distance_to_chaos.csv`

### E. 干预（T09 / T10，30 年窗口，u = 0.15）
| 组 | T_exc（年） | H（头） | N(30) | P(30) | 长期状态 |
|---|---|---|---|---|---|
| 无天敌 | 30 | 31 500 | 7000 | 0 | N = 7000 |
| M2，P₀ = 2 | 4.41 | 7930 | 2650 | 13.8 | 稳定共存 |
| M3，P₀ = 2 | 24.93 | 24 070 | 1875 | 41.1 | 稳定共存（衰减时间 129 年） |
（`T09_baseline_metrics.csv`；三处一致性见 `T12_cross_check.csv`）

- M3 中 P₀ 的影响：首次低于目标的时间，P₀ = 10 / 5 / 2 / 1 时为 12.6 / 18.1 / 24.9 / 30.02 年 —— `T09_P0_sensitivity.csv`
- M3 的 N(30) 随 u 变化：u = 0 / 0.05 / 0.1 / 0.15 / 0.2 / 0.3 时为 466 / 824 / 1325 / 1875 / 2326 / 2492 头（这是暂态值）—— `T09_u_scan_metrics.csv`
- 命名策略表（u = 0–0.45）：见 progress.md 中 T10 的结果，或 `T10_strategies.csv`
- 30 年累计移除 H 的最大值：M3 32 897 头（u = 0.30）；无天敌 39 557 头（u = 0.28）—— `T10_u_grid.csv`
- 匹配预算（H* = 10 000 / 20 000 / 30 000）—— `T10_matched_budget.csv`
- 停控反弹：
  - M3 在 u = 0.15 时，60 年内没有回到 3500 以上（400 年诊断积分：68.6 年，`results/T10_rebound_extended.csv`）；
  - 无天敌时，u = 0.35 / 0.40 / 0.45 分别需要 0.44 / 1.44 / 2.68 年 —— `T10_strategies.csv`
- 长期每年移除量 uN*：M3 共存区内为 111–778 头/年；无天敌时最大 1250 头/年（u = 0.25）—— 解析值，见 progress.md T10

### F. ensemble（T11，1000 个样本）
- 剔除比例 11.6%（预测 11.44%）—— `T11_info.csv`
- u = 0.15 时 M3 长期状态：稳定共存 33.1%，极限环 52.6%，天敌无法维持 14.3% —— `T11_predictions.csv`（第 2 条）；u = 0.15 的分组样本数 331 / 526 / 143 见 `T11_by_class_u015.csv`
- N* 的 5 / 50 / 95% 分位：410 / 1683 / 14 756 头 —— `T11_info.csv`
- 达标比例（目标 3500，无天敌 / M3）—— `T11_target_share.csv`（含 Wilson 95% 区间）：

  | u | 0 | 0.10 | 0.15 | 0.20 | 0.30 |
  |---|---|---|---|---|---|
  | 无天敌 | 0 | 0 | 3.8% | 24.6% | 71.3% |
  | M3 | 40.5% | 42.3% | 48.4% | 64.4% | 89.4% |

- M3 的 T_exc 中位数：25.4 / 24.2 / 20.7 / 14.1 / 5.6 年；配对 ΔT_exc 中位数：4.6 / 5.6 / 7.6 / 5.7 / 0.8 年 —— `T11_paired_gain.csv`
- u = 0.15 按状态分组的 ΔT_exc 中位数：极限环 13.9 年，稳定共存 1.9 年，天敌无法维持 0 年 —— `T11_by_class_u015.csv`
- 5000 次 M3 运行中，922 次 N < 1 头；119 次 P < 0.1 只 —— `T11_low_values.csv`
- 样本量稳定性：前 500 个与全部 1000 个相比，比例最大差 2.2 个百分点 —— `T11_predictions.csv`

---

## 5. 与预测不一致的结果（报告里应如实写，建议放进 §5–8 或 §9 局限）

每个任务都是先写预测再计算（progress.md）。不一致的有下面 5 条，都没有改参数去凑：

| 任务 | 预测 | 结果 | 原因（已核实） |
|---|---|---|---|
| T05 | RK4 在 Δτ < 2.785 时收敛 | Δτ ≥ 2.746 时收敛到假不动点 | 线性界只保证局部稳定；RK4 一步映射在 2.7457 处出现鞍结（spurious steady state） |
| T09 | M3 的 T_exc 约 15–20 年 | 24.9 年 | 只估计了天敌长起来的时间，漏了之后野猪下降所需的时间 |
| T10 | 停控后反弹不超过一个环周期（约 35 年） | u = 0.15、0.16 在 60 年内未反弹（68.6 年） | 第 30 年的状态贴近不稳定焦点，向外螺旋的增长率只有 0.022 /yr |
| T11 | M3 的 T_exc 随 N₀ 增大而增大 | 实际随 N₀ 增大而减小 | 野猪越多，豹的人均增长率越高，豹长得越快 |
| T12 | 面板每次更新 < 0.1 s | 中位数 54 ms，最慢 199 ms | 预测只算了一次求解，没算作图（与模型无关） |

另外，几处检查方法改过，原因和改法都记录在 progress.md：
- T03：插值阶数；
- T06：AccuracyGoal 的设置；
- T11：尾段最大值的容差由绝对改为相对；
- T12：积分时长和比较范围。

---

## 6. 写作时容易出错的地方（对照 CLAUDE.md §9）

- 不说"野猪会混沌"：混沌只在 M5 思想实验里出现，有 λ_L > 0 支持，而且需要的增长率是现实值的 2.2–2.6 倍。
- 不把第 30 年的数值当成平衡：M3 基线的衰减时间是 128.6 年。
- 不把 Euler 大步长的振荡写成动力学：那是 T05 验证过的数值伪影，和 M5 分开讨论。
- 不把 ensemble 的比例写成概率：它们是情景范围上均匀抽样得到的比例。
- 不把"控制率相同"写成"投入相同"：比较投入要用 H 匹配。
- N < 1 头、P < 1 只是连续模型的数值，不等于灭绝；要在局限里说明。
- 天敌参数（a、h、e、m、P₀）全是 scenario；只有 N₀、r 有文献依据。
- 课程材料里已有 logistic 和饱和捕食模型，要写"引用并应用"。

---

## 7. 提交前核对（摘自 CLAUDE.md §11，与报告有关的部分）

- [ ] 报告中每个数字都能在本文件第 4 节或 `results/` 中找到
- [ ] 每张图的文件名能在 `figures/` 中找到，图注写明参数
- [ ] 参考文献包含 Danby (1997) 第 6 章和课程仓库
- [ ] 首页有仓库链接，链接能打开
- [ ] AI 使用声明符合课程规定
- [ ] 在 Mathematica 前端重启 kernel，按顺序运行 notebook 01–05，没有报错（T14）
- [ ] 提交到 Blackboard，截止 10/12/2026 16:00
