# CLAUDE.md — 河南野猪种群管理（DESE71019 Modelling & Simulation 课程作业）

> 本文件给 Claude Code 读取。每次开新会话先读本文件，再读 `docs/tasks.md` 找到当前进度。

## 0. 沟通规则

- 用**中文**回复；专业名词保留英文（例如 bifurcation、Jacobian、Lyapunov exponent）。
- 解释要简单直白，先说结论，再说细节。
- 每完成一个任务，用 3–5 行告诉我：做了什么、结果是否符合预测、下一步是什么。

## 1. 项目概况

- **题目**：Modelling Wild Boar Population Management under Predator Recovery Scenarios in Henan
- **截止**：2026-12-10（周四）16:00 英国时间。目标 12/9 晚提交，12/10 只作备用。
- **交付**：报告（约 3000 词，无硬性上限）+ 结构清晰的 Wolfram notebook + GitHub 仓库链接。
- **两人一组**：A = 模型与数学分析；B = 数值方法与实验组织。
- **课程资料**：https://github.com/fourier-space/Modelling-and-Simulation （Assessment 文件夹是评分标准原文）

## 2. 必读文档（唯一依据）

所有设计以 `docs/` 下五份文件为准（v1.3），不要另起一套：

| 文件 | 内容 |
|---|---|
| `docs/README.md` | 项目导航、主线与支线 |
| `docs/spec.md` | 目标、边界、假设、评分对照、验收条件 |
| `docs/design.md` | 方程、参数单位、无量纲化、M0–M5 |
| `docs/experiments.md` | E0–E6、评价指标、数值验证、图表清单 |
| `docs/tasks.md` | 任务 ID、依赖、负责人、进度（**任务板**） |

模型路线：主线 M0 → M1 → M2 → M3 → M4；支线 M1b（突变与迟滞，插在 M1 后）和 M5（离散年繁殖与混沌，放最后）。

如果实现中发现文档有错误或需要修改：**先停下来告诉我**，说明原因，得到同意后再改文档，并在文档顶部的版本说明里记录。

## 3. 仓库结构

```
/
├── CLAUDE.md
├── README.md                  # 面向老师的仓库说明（T14 完成）
├── docs/                      # 五份设计文档 + progress.md
├── src/                       # .wl 源文件，可用 wolframscript 运行
│   ├── params.wl              # 唯一的参数配置
│   ├── models.wl              # M0–M5 的方程（有量纲 + 无量纲）
│   ├── integrators.wl         # 自写 Euler、RK4
│   └── analysis.wl            # 平衡点、Jacobian、扫描工具
├── notebooks/                 # 最终提交的 .nb，按章节分
│   ├── 01_M0_M1_M1b.nb
│   ├── 02_numerics.nb
│   ├── 03_M2_M3.nb
│   ├── 04_interventions_ensemble.nb
│   └── 05_M5_chaos.nb
├── figures/                   # 导出 PNG（报告用）和 PDF
└── results/                   # 扫描与 ensemble 的数值结果（CSV/WL）
```

## 4. 运行环境

1. 先运行 `wolframscript -version` 检查环境。
   - **能用**：在 `src/` 写 `.wl` 文件，用 `wolframscript -file` 运行并检查输出，再整理进 `.nb`。
   - **不能用**：照样写代码，但要告诉我"请在 Mathematica 里运行 X，把结果发给我"，不要假装已经运行。
2. 数学推导可以先用 Python + sympy 交叉验证，但最终结果必须来自 Mathematica。
3. 记录 Mathematica 版本号到 `docs/progress.md`。

## 5. 每个任务的工作流程（必须遵守）

1. **读**：在 `docs/tasks.md` 找到任务 ID，读 design.md 和 experiments.md 的对应章节。
2. **预测**：写代码之前，先在 `docs/progress.md` 写下理论预测（例如"M1b 应在 y₀ = 1 和 y₀ = (1+q)²/(4q) 处跳变"）。
3. **实现**：写代码。
4. **运行并比较**：把模拟结果和预测对比，给出具体数字与误差。
5. **记录**：在 `docs/progress.md` 追加一条：日期、任务 ID、预测、结果、误差、图文件名、遗留问题。
6. **打勾**：在 `docs/tasks.md` 把 `[ ]` 改成 `[x]`。
7. **提交**：`git commit`，提交信息写明任务 ID，例如 `T03: implement M0/M1, verify c=1 threshold`。

预测和结果不一致时：**不要调参数去"凑"结果**。先排查代码、步长、暂态，然后如实报告给我。

## 6. 任务顺序与每日目标

| 日期 | 任务 | 当天必须达成 |
|---|---|---|
| 12/5（周六） | T01、T02、T03、T04、T08b | 参数表完成；M0/M1/M1b 跑通；迟滞回路图 |
| 12/6（周日） | T05、T06、T07、T11b | 收敛图；M2/M3 相图；Feigenbaum 图 |
| 12/7（周一） | T08、T09、T10 | 分岔图（含 M3 扫描 K 找 Hopf）；干预比较 |
| 12/8（周二） | T11、T12 | ensemble；所有图定稿；一个 Manipulate |
| 12/9（周三） | T13、T14 | 干净 kernel 全量重跑；提交 |

**T01 是关键路径。** 找不到可靠文献的参数，直接在无量纲空间取值（c、q、α、δ、ρ），在 `params.wl` 标为 `"scenario"`，不要卡住。

## 7. 各模型的验收目标（用来对照模拟结果）

| 模型 | 理论预测 | 验收方式 |
|---|---|---|
| M0 | 解析解 N(t) = K / (1 + (K/N₀ − 1)e^(−rt)) | 数值解与解析解的最大误差 |
| M1 | x* = 1 − c（c < 1）；c = 1 为跨临界分岔 | 扫描 c，平衡分支与理论线重合 |
| M1b | x = 0 在 y₀ > 1 时稳定；q > 1 时鞍结分岔在 y₀ = (1+q)²/(4q)，峰值位置 x = (q−1)/(2q) | 上行与下行扫描的跳变位置；q < 1 时无迟滞 |
| M2 | N* = m/(ea)，P* = [r(1 − N*/K) − u]/a；入侵条件 eaN_b > m | 特征值与轨迹一致；P = 0 时退化为 M1 |
| M3 | N* = m/[a(e − mh)]，要求 e > mh；h = 0 时退化为 M2 | 扫描 K，用特征值实部变号确认 Hopf 点，再用长时间积分确认极限环 |
| M5 | 不动点稳定条件 \|1 − ρ + c_d\| < 1；μ = 1 + ρ − c_d；μ = 3 起倍周期；μ ≈ 3.57 起混沌 | Feigenbaum 图；**Lyapunov 指数 λ > 0 才称混沌** |
| Euler / RK4 | 全局误差阶数分别为 1 和 4 | log-log 误差图斜率约为 1 和 4 |

## 8. 代码规范

- **参数只写在 `src/params.wl`**。每个参数记录：数值、单位、来源（链接或 "scenario"）、合理范围、说明。例如：
  ```wolfram
  params = <|
    "r" -> <|"value" -> 0.8, "unit" -> "1/yr", "source" -> "scenario",
             "range" -> {0.4, 1.2}, "note" -> "待 T01 文献核实"|>
  |>;
  ```
- 模型函数同时提供有量纲和无量纲两个版本，名字统一，例如 `rhsM3Dim`、`rhsM3Nondim`。
- 随机实验统一使用 `SeedRandom[2026]`。
- 图表：坐标轴写明变量与单位，加图例和标题；用 `Export` 输出到 `figures/`，文件名带任务 ID，例如 `T08b_hysteresis_loop.png`。
- 不使用绝对路径；用 `NotebookDirectory[]` 或 `DirectoryName[$InputFileName]` 定位。
- 引用或改写课程 notebook 的代码时，在代码上方注释原文件路径和修改内容。
- `.nb` 每节开头加一段文字说明：这一节做什么、预测是什么、结论是什么。

## 9. 不能做的事

- **不编造参数或文献。** 没有来源的数值一律标为 scenario。
- **不把数值伪影说成动力学现象。** 振荡要区分暂态、极限环和步长造成的伪影；M5 的乱跳与连续模型大步长下的乱跳要分开讨论（见 design.md M5 节）。
- **不在没有 λ > 0 时宣称混沌，不在没有特征值验证时宣称分岔。**
- **不裁剪负值来掩盖求解错误**；出现负值时检查方法和步长。
- **不替我们写报告的分析和结论段落。** 报告由组员自己写。你可以：生成图表、整理数值结果、解释结果含义、审阅我们写的草稿并提修改意见。提交前我们会确认课程关于 AI 使用的规定。
- 不同时维护 Spec Kit 和 OpenSpec 两套规格；以 `docs/` 为准。

## 10. 交接与恢复

- 每次会话结束前，在 `docs/progress.md` 末尾写"下次从这里开始"：当前任务、卡在哪里、下一步。
- 新会话开始时：读本文件 → 读 `docs/progress.md` 最后一段 → 读 `docs/tasks.md` → 告诉我你打算做什么，等我确认后开始。

## 11. 提交前检查（T14）

- [ ] 重启 kernel，按顺序运行全部 notebook，无报错
- [ ] `docs/spec.md` 第 4 节验收条件逐项通过；不足之处如实记录
- [ ] 报告中的每个数字和图都能在 `results/` 或 `figures/` 找到出处
- [ ] 参数表中每个值都有来源或标为 scenario
- [ ] 参考文献包含 Danby (1997) 第 6 章和课程仓库
- [ ] 仓库 README 写清：问题、运行顺序、文件导航、局限
- [ ] 报告里有仓库链接，链接可以打开
- [ ] 确认提交平台（Blackboard 还是 Canvas）
