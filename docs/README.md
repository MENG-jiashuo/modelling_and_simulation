# 河南野猪种群管理：项目导航

[项目导航](README.md) · [研究规格](spec.md) · [模型设计](design.md) · [实验计划](experiments.md) · [任务清单](tasks.md)

版本：v1.3｜日期：2026-12-07｜状态：实施中（进度见 tasks.md 与 progress.md）。

> v1.3 变更（2026-12-07，经组内确认）：加入支线 M1b 与 M5（思想实验）、实验 E6、任务 T08b/T11b；更新运行状态与仓库地址；12/7 起不再分 A/B。

## 1. 项目概述

**Modelling Wild Boar Population Management under Predator Recovery Scenarios in Henan**

研究人为控制如何调节河南背景下的野猪种群，以及假设天敌恢复后，达到同一管理目标所需的控制强度如何变化。

发展路线（主线）：M0 自然增长 → M1 人为控制 → M2 加入天敌 → M3 捕食饱和 → M4 重新评价干预。

支线：M1b 固定天敌密度下的突变与迟滞（接在 M1 后）；M5 离散年繁殖与混沌（放最后，**定位为思想实验**：所需年增长倍数超出参数表范围、约为文献值的 3 倍，不用于管理结论）。

## 2. 文档职责与阅读顺序

| 文件 | 唯一维护的主要内容 |
|---|---|
| [spec.md](spec.md) | 目标、边界、假设、评分对应、验收条件 |
| [design.md](design.md) | 方程、参数单位、完整无量纲化、数学分析、参考资料 |
| [experiments.md](experiments.md) | E0–E6、评价指标、数值验证、输出图表 |
| [tasks.md](tasks.md) | 执行步骤、依赖、负责人和进度 |

先阅读 spec，再阅读 design 和 experiments，随后按 tasks 执行。原 Henan_Wild_Boar_SDD_v1.md 作为历史快照保留；后续优先更新这五份文件，避免双份维护。

## 3. 运行环境与当前状态

最终计算平台：Wolfram Mathematica 15.0.1。代码在 `src/`（可用 wolframscript 运行），notebook 在 `notebooks/`，图在 `figures/`，数值结果在 `results/`。已完成的任务以 tasks.md 打勾和 progress.md 记录为准；不要把待办实验写成已经完成的结果。

notebook 建成后：记录 Mathematica 版本；从干净 kernel 按“参数与来源 → 模型 → 无量纲化 → 平衡点 → 数值验证 → 实验 → 图形”顺序完整运行；设置固定随机种子，集中保存参数、容差及输出路径。

GitHub 仓库：https://github.com/MENG-jiashuo/modelling_and_simulation 。运行顺序与文件导航在仓库根目录 README（T14 完成）。

## 4. 提交与协作

截止：2026-12-10 16:00（英国时间）。报告按课程要求以约 3000 words 为篇幅参考，无硬性字数上限，附结构清晰的 Wolfram notebook 与 GitHub 链接。

12/7 起不再分 A/B，所有任务由组内统一完成（见 tasks.md）。Spec Kit 和 OpenSpec 均已初始化，但这些文档为工具中立的项目依据；后续选一个流程生成任务或变更，不同时维护两套竞争的规格。

课程入口：https://github.com/fourier-space/Modelling-and-Simulation/

背景参考与课程方法对应统一见 design.md。所有实际参数值仍须补充来源或明确标记为情景假设。
