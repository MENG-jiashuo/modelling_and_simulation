# 数学模型与系统设计

[项目导航](README.md) · [研究规格](spec.md) · [模型设计](design.md) · [实验计划](experiments.md) · [任务清单](tasks.md)

版本：v1.2（拆分版）｜日期：2026-12-04｜状态：设计阶段，仿真实验尚待实施。

## 1. 模型迭代与方程

### M0：野猪自然增长

\[
\dot N=rN(1-N/K).
\]

分析平衡点、稳定性、增长时间尺度及解析解，建立后续模型的参照。N(0)>0 时可使用：

\[
N(t)=\frac{K}{1+(K/N(0)-1)e^{-rt}}.
\]

### M1：加入人为控制

\[
\dot N=rN(1-N/K)-u(t)N.
\]

先用恒定 u≥0。u 的单位是年⁻¹，是连续移除率，不是每年固定头数；不直接解释为年度百分比。

恒定控制下：
- 灭绝平衡 N*=0；
- u<r 时，正平衡 N*=K(1-u/r)；
- u=r 为该模型的存续临界条件；
- u>r 时正初值解趋近零，通常不是有限时间精确达到零。

u=r 是简化模型阈值，不是建议实际采用的控制配额。首先分析正域中的稳定性，再准确命名分岔；不得把所有达标边界都称为 tipping point。

### M2：加入天敌，采用基础线性捕食

\[
\dot N=rN(1-N/K)-uN-aNP,
\]
\[
\dot P=eaNP-mP.
\]

N 为野猪数量，P 为天敌数量。捕食所得支持天敌增长，m 为天敌死亡率。首次与 M1 比较时保持 r、K、u、N(0) 和仿真窗口一致，仅加入正的 P(0)。

P(0)=0 时，这些方程不会产生天敌。因此：
- 核心实验使用小但正的 P(0)，代表已有或已到达的少量天敌；
- 不加入未经说明的“自发出现”；
- 如以后模拟迁入，须显式增加迁入项，并重新分析平衡点。

共存候选平衡：
\[
N^*=\frac{m}{ea},\qquad
P^*=\frac{r(1-N^*/K)-u}{a}.
\]
只有两者为正时才是生物学可行共存状态。无天敌平衡附近的天敌入侵增长率为 eaN_b-m，其中 N_b=K(1-u/r)，限 u<r。

### M3：细化捕食上限

将 aN 替换为每只天敌的饱和捕食率：
\[
F(N)=\frac{aN}{1+ahN},
\]
\[
\dot N=rN(1-N/K)-uN-F(N)P,
\]
\[
\dot P=eF(N)P-mP.
\]

h 为有效处理时间，使 F(N) 在高猎物数量下趋近 1/h。h=0 时严格回到 M2。

改进动机：M2 假设每只天敌的捕食量随野猪数量无限增加；M3 检验有限捕食能力是否改变稳定性与管理结论。不是为了复杂化而增加参数。

共存分析的检查式：
\[
N^*=\frac{m}{a(e-mh)},\quad e>mh,
\]
\[
P^*=\frac{N^*[r(1-N^*/K)-u]}{F(N^*)}.
\]
继续检查正性与 Jacobian 特征值。数值扫描中的振荡须区别暂态、极限环和数值伪影。

### M4：在最终模型中重新评价人为控制

在已验证的 M3 上比较：
1. 无人为控制；
2. 保持原控制强度；
3. 降低为基线强度的若干比例；
4. 阈值触发控制（扩展项）。

核心结果优先来自恒定控制，便于平衡点与分岔分析。阈值控制可设置 N_on>N_off 的滞回：超过 N_on 开启、低于 N_off 关闭，减少频繁切换。使用事件定位实现；这是混合系统，不能直接套用恒定参数自治系统的全部结论。

## 2. 变量、参数、单位与来源规范

| 符号 | 含义 | 单位（以总数量表示） | 获取方式 |
|---|---|---|---|
| N | 野猪数量 | 头野猪 | 初始情景或同区域调查 |
| P | 天敌数量 | 头天敌 | 恢复情景；连续数量为群体近似 |
| t | 时间 | 年 | 统一使用 |
| r | 野猪有效净增长率 | 年⁻¹ | 文献范围与敏感性分析 |
| K | 野猪环境容量 | 头野猪 | 场景参数，不等同于一次调查数量 |
| u | 人为控制率 | 年⁻¹ | 决策变量 |
| a | 基础捕食系数 | 头天敌⁻¹·年⁻¹ | 与选定区域尺度一致 |
| h | 每只天敌处理单位猎物的时间 | 头天敌·年／头野猪 | 捕食能力情景或文献 |
| e | 猎物到天敌的有效增长转换 | 头天敌／头野猪 | 有效参数，非即时生育机制 |
| m | 天敌死亡率 | 年⁻¹ | 文献范围与敏感性分析 |
| N_target | 管理数量阈值 | 头野猪 | 情景目标；有数据后才校准 |

所有采用值在 notebook 中集中配置，记录：数值、单位、来源、合理范围、为何适用、不确定性。没有证据的数值标为 illustrative/scenario，不伪装成实测。

## 3. 特征时间与无量纲化

本节是必须完成的分析过程，不只列出最终方程。报告至少展示一次基础模型及一次完整捕食模型的推导；notebook 保存符号替换与等价性检查。无量纲化用于提炼相对速率、减少独立参数组合，并不自动解决参数缺失。

### 3.1 选择尺度与检查单位

假设 r>0、K>0；加入天敌后另需 a>0。选择：
\[
N_s=K,\qquad t_s=1/r,\qquad P_s=r/a.
\]

K 是野猪数量尺度；1/r 是低密度时的自然增长时间尺度；r/a 是使基础捕食损失率 aP 与自然增长率 r 同阶的天敌数量尺度，不是天敌环境容量。

因此定义：
\[
x=N/K,\quad y=aP/r,\quad \tau=rt,
\]

这些变量均无量纲。注意 x 可以大于 1，y 也不是 0–1 的比例。无量纲化不是将数据做 min–max 归一化。

### 3.2 从 M1 展示基础推导

由 N=Kx、τ=rt，链式法则给出：
\[
\frac{dN}{dt}=rK\frac{dx}{d\tau}.
\]

代入原式：
\[
rK\frac{dx}{d\tau}=rKx(1-x)-uKx.
\]

除以 rK 并定义 c=u/r：
\[
\frac{dx}{d\tau}=x(1-x)-cx.
\]

M0 对应 c=0。M1 的正平衡为 x*=1-c（c<1），所以 u=r 对应 c=1。c 比较人为移除与自然增长的相对速度；这使阈值的解释不依赖选择“年”还是“月”作单位。

### 3.3 完整 M3 的逐项代入

除上述关系外，由 P=(r/a)y：
\[
\frac{dP}{dt}=\frac{r^2}{a}\frac{dy}{d\tau},\qquad
F(N)=\frac{aKx}{1+ahKx}.
\]

野猪方程变为：
\[
rKx'=rKx(1-x)-uKx-\frac{aKx}{1+ahKx}\frac{r}{a}y.
\]

天敌方程变为：
\[
\frac{r^2}{a}y'=
\left(\frac{eaKx}{1+ahKx}-m\right)\frac{r}{a}y.
\]

分别除以 rK 和 r²/a。定义四个无量纲参数组合：
\[
c=u/r,\quad q=ahK,\quad \alpha=eaK/r,\quad \delta=m/r.
\]

M3 化为：
\[
x'=x(1-x)-cx-\frac{xy}{1+qx},
\]
\[
y'=\left(\frac{\alpha x}{1+qx}-\delta\right)y.
\]

撇号表示对 τ 求导。M2 对应 q=0；无天敌时 y=0，回到 M1。

### 3.4 解释参数与时间尺度

| 参数 | 物理解释 |
|---|---|
| c=u/r | 人为控制相对于野猪增长的速度 |
| q=ahK | 在野猪数量尺度 K 下，捕食饱和的程度 |
| α=eaK/r | 未计饱和时，食物支持的天敌增长相对于野猪增长的速度 |
| δ=m/r | 天敌死亡相对于野猪增长的速度 |

α/(1+q) 才是 x=1 时计及饱和的天敌增长系数。比较时间尺度 1/r、1/m，以及 u>0 时的 1/u。零控制时不存在有限的控制时间尺度。

### 3.5 初始条件、控制与结果换算

\[
x_0=N_0/K,\quad y_0=aP_0/r,\quad \tau_T=rT.
\]

时变控制写为 c(τ)=u(τ/r)/r；管理阈值变为 x_target=N_target/K。反变换：
\[
N=Kx,\quad P=(r/a)y,\quad t=\tau/r.
\]

累计移除与超阈时长：
\[
H=K\int_0^{rT}c(\tau)x(\tau)\,d\tau,\qquad
T_{\rm exc}=\frac1r\int_0^{rT}{\bf1}[x(\tau)>x_{\rm target}]\,d\tau.
\]

相图和理论分析优先使用无量纲变量，面向管理的结果换算成数量与年份。不同物理情景必须比较同一个实际时间窗口 T；改变 r 后，相同 τ_T 并不代表相同实际时长。

### 3.6 扫描与等价性验收

- 改变物理 K 时，α 与 q 同时改变；若实际 N₀ 固定，x₀ 也改变。改变 r 会影响 c、α、δ、y₀ 与 τ_T。物理参数扫描不能无说明地将其他无量纲组合全部固定。
- 纯数学参数扫描可独立改变 c、q、α、δ，但必须与具体生态情景扫描区分。
- 用同一组物理参数和初值分别求解有量纲与无量纲系统，反变换后在相同 t 网格比较误差；结果应在数值误差范围内重合。
- 在 notebook 中以符号代入验证上述两条方程，并检查 q=0、y=0、c=0 的退化关系。
- r=0 或 a=0 时对应尺度失效；无捕食场景使用 P=0 或独立基础模型，不强行使用奇异缩放。

## 4. 数学分析与临界点

每个自治版本执行：
1. 求所有平衡点，筛选非负可行解；
2. 求 Jacobian、特征值及稳定性；
3. 绘制零增长线、方向场和代表性轨迹；
4. 沿参数网格追踪平衡分支，标记稳定与不稳定；
5. 用较长积分验证选定参数两侧的行为，排除尚未衰减的暂态。

区分：
- 生态分岔：平衡点出现、消失或稳定性变化；
- 管理阈值：N 是否超过 N_target；
- 数值不稳定：由步长或容差造成的错误。

混沌范围：M2/M3 在恒定控制下是光滑二维自治系统，通常条件下不产生混沌吸引子。报告解释这一结构限制，而不是把不规则暂态或数值噪声当混沌。不为追求混沌新增第三变量。若课程明确要求实际混沌示例，应向老师确认此范围是否足够。

## 5. 起始参考资料

以下支持背景与生态关系；不代表已获得所有数值参数。

[1] 新华社，2024-12-10，河南野猪致害与种群调控实地报道。  
https://www.xinhuanet.com/politics/20241210/a2a08c2ebcd742b09e0bff684fbae104/c.html

[2] Human activities reshape the spatial overlap between North Chinese leopard and its wild ungulate prey. Frontiers in Zoology (2024). DOI: 10.1186/s12983-024-00545-z.  
https://link.springer.com/article/10.1186/s12983-024-00545-z

[3] IPCC AR6 WGI, Chapter 12: Climate Change Information for Regional Impact and for Risk Assessment.  
https://www.ipcc.ch/report/ar6/wg1/chapter/chapter-12/

[4] 课程 Assessment 与教学资源。评分要求以课程发布文本为准。  
https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Assessment

待补文献：野猪增长与区域容量依据、豹捕食与存活参数、Holling II 捕食模型及数值方法来源。正式报告逐项区分直接数据、跨区域借用和假设范围。

## 6. 课程资料参考与项目对应

核对日期：2026-12-04。本次已读取仓库总说明与下列目录的 README，并核对文件清单；尚未逐个执行或完整审查 .nb 文件。课程材料提供方法参考，模型推导与代码仍需独立检查。

| 课程目录 | 已核对的学习内容 | 本项目对应 |
|---|---|---|
| [Love, Predators, and Dynamic Systems](https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Love_predators_dynamic_systems) | 平衡点、局部线性化、特征值、参数区域、Mathematica 交互 | M2/M3 的 Jacobian、相图、共存区域与交互图 |
| [Logistic Growth / Limit Cycles](https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Logistic_growth) | 明确要求捕食系统量纲分析；logistic 增长、饱和捕食、Hopf、Euler 与 logistic map 的关系 | 第 3 节完整无量纲化；M0/M3；区分持续振荡与数值离散伪影 |
| [Bifurcations](https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Bifurcations) | 不同分岔与 catastrophe/hysteresis 示例 | 追踪平衡分支和稳定性；不预设本模型一定有灾变或滞回 |
| [Pendula and Runge–Kutta](https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Pendula_and_Runge_Kutta) | 数值积分与不稳定平衡的数值表现；目录含 RKF45.nb | 数值方法比较、初值扰动与误差控制 |
| [Numeric Error](https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Numeric_error) | 浮点表示、舍入误差、差分误差与步长 | 精度设置、误差收敛、误差平台及可靠性讨论 |
| [Extra Items](https://github.com/fourier-space/Modelling-and-Simulation/tree/main/Extra_items) | Newton 求根与迭代吸引域；Poincaré maps | 必要时用数值求根补充解析平衡；不强制增加 Poincaré 分析 |

课程示例已经包含 logistic 捕食模型和饱和捕食，所以它们是引用并应用的数学基础，不应声称为本项目首创。项目的独立工作体现在：河南背景下的系统边界、控制项的定义、天敌恢复实验、控制策略重新评价、参数不确定性与数值验证。

注意两类滞回：人为设定 N_on>N_off 是控制规则中的滞回，不自动构成生态系统自身的分岔滞回。Newton 迭代的收敛吸引域也不是生态 ODE 的吸引域，报告需区分。

建议报告方法部分采用“有量纲建模 → 无量纲化 → 平衡点与线性化 → 数值求解与验证 → 参数/分岔分析 → 干预与 ensemble”的顺序。引用或改写课程代码时注明原 notebook、路径及修改内容。

