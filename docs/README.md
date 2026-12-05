# 河南野猪种群管理：项目导航

[项目导航](README.md) · [研究规格](spec.md) · [模型设计](design.md) · [实验计划](experiments.md) · [任务清单](tasks.md)

版本：v1.2（拆分版）｜日期：2026-12-04｜状态：设计阶段，仿真实验尚待实施。

## 1. 项目概述

**Modelling Wild Boar Population Management under Predator Recovery Scenarios in Henan**

研究人为控制如何调节河南背景下的野猪种群，以及假设天敌恢复后，达到同一管理目标所需的控制强度如何变化。

发展路线：M0 自然增长 → M1 人为控制 → M2 加入天敌 → M3 捕食饱和 → M4 重新评价干预。

## 2. 文档职责与阅读顺序

| 文件 | 唯一维护的主要内容 |
|---|---|
| [spec.md](spec.md) | 目标、边界、假设、评分对应、验收条件 |
| [design.md](design.md) | 方程、参数单位、完整无量纲化、数学分析、参考资料 |
| [experiments.md](experiments.md) | E0–E5、评价指标、数值验证、输出图表 |
| [tasks.md](tasks.md) | 执行步骤、依赖、负责人和进度 |

先阅读 spec，再阅读 design 和 experiments，随后按 tasks 执行。原 Henan_Wild_Boar_SDD_v1.md 作为历史快照保留；后续优先更新这五份文件，避免双份维护。

## 3. 运行环境与当前状态

最终计算平台：Wolfram Mathematica。当前交付是设计文档，尚无已实现或已运行验证的 notebook。不要把待办实验或公式检查写成已经完成的结果。

notebook 建成后：记录 Mathematica 版本；从干净 kernel 按“参数与来源 → 模型 → 无量纲化 → 平衡点 → 数值验证 → 实验 → 图形”顺序完整运行；设置固定随机种子，集中保存参数、容差及输出路径。

建议后续新增 notebooks/、figures/、results/ 目录。暂不提供不存在文件的运行命令。GitHub 仓库地址：待创建并填写。

## 4. 提交与协作

截止：2026-12-10 16:00（英国时间）。报告按课程要求以约 3000 words 为篇幅参考，无硬性字数上限，附结构清晰的 Wolfram notebook 与 GitHub 链接。

两人分工以 tasks.md 为准，负责人尚未指定。Spec Kit 和 OpenSpec 均已初始化，但这些文档为工具中立的项目依据；后续选一个流程生成任务或变更，不同时维护两套竞争的规格。

课程入口：https://github.com/fourier-space/Modelling-and-Simulation/

背景参考与课程方法对应统一见 design.md。所有实际参数值仍须补充来源或明确标记为情景假设。
