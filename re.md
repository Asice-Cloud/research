高能量密度物理调研

### 1.Coulomb Explosion Imaging

具体阅读了120门口海报上面的  ***Coulomb Explosion Imaging of Complex Molecules Using Highly Charged Ions***

> Yuan H, Gao Y, Yang B, Gu S, Lin H, Guo D, Liu J, Zhang S, Ma X, Xu S.  Coulomb Explosion Imaging of Complex Molecules Using Highly Charged  Ions. Phys Rev Lett. 2024 Nov 8;133(19):193002. doi:  10.1103/PhysRevLett.133.193002. PMID: 39576915.

 以及其附录supplement material, 辅以如下文献作为参考

```
1. X-ray multiphoton-induced Coulomb explosion images complex single molecules. Rebecca Boll, Julia M. Schäfer, Benoît Richard, ... DOI:10.1038/s41567-022-01507-0

2. Differentiating Three-Dimensional Molecular Structures using Laser-induced Coulomb Explosion Imaging.  Huynh Van Sa Lam, Anbu Selvam Venkatachalam,... DOI:10.1103/PhysRevLett.132.123201

3. On the nonunique correspondence between initial molecular structure and measured Coulomb-explosion momentum maps. A. M. Sayler, E. Eckner, J. McKenna, B. D. Esry, K. D. Carnes, I. Ben-Itzhak, G. G. Paulus, DOI: 10.1103/PhysRevA.97.033412

4. Time-dependent theoretical description of X-ray induced Coulomb explosion imaging. B. Richard, J. M. Schäfer, Z. Jurek, R. Santra, L. Inhester
```



论文展示了一种基于加速器高电荷态离子束的方法，可以对多原子复杂分子（10 个原子的$C_4H_4N_2$）进行原子精度的三维结构成像，并且能清晰地区分同分异构体。这种方法的精度非常高,传统方法中成像效果最差的氢原子，也能和碳、氮等重原子达到同等的高精度。



#### CEI原理：

**1.快速触发：** 用一个强烈的外部作用（离子碰撞、强激光、X 射线等），在极短的时间内把分子中各个原子的外层电子全部剥离，让分子变成一个由多个带正电的原子核组成的不稳定体系。

**2.分子爆炸：** 所有原子都带正电,发生库仑爆炸

**3.反推原始结构：** 用探测器测量每个飞出来的离子的动量大小和方向，然后用经典力学模型反推它们在爆炸前的初始位置。由于爆炸过程是静电排斥驱动，知道末态动量就能算出初始距离和角度,也就是分子在爆炸前的构型。



现有的 CEI 触发方式:

1986 年 Vager 等人,他们先用薄膜剥离分子离子的电子，再让分子在静电场中爆炸。此后，发展出了多种方式触发电离：

1. 离子碰撞电离：用一束高能离子轰击目标分子——但此前研究仅限于 2-5 个原子的小分子
2. 电子碰撞电离：电离效率有限
3. 强激光场电离：使用飞秒/阿秒强激光脉冲——优势是可以做泵浦-探测（pump-probe）时间分辨实验，目前主流的 CEI 方法之一
4. X 射线电离：使用自由电子激光或同步辐射的 X 射线



2022 年，Boll 等人在 Nature Physics 上取得突破——他们用 X 射线诱发的 CEI 对复杂的平面环状分子成像，并且证明了一个关键结论：不需要探测全部原子，只需探测 3-4 个碎片就足以提取整个分子的结构信息.这一部分也是上面参考的文献之一，会在之后展开说明.

本文提到：如果能用亚飞秒级别的速度将电子全部剥离，质子就不会先跑掉，氢成像的精度就能和重原子一样高，通过使用高电荷态离子碰撞达到这个目的。



#### 数值+实验流程

核心探测设备是reaction microscope，or **COLTRIMS**（cold target recoil ion momentum spectroscopy）。

基本原理：

- 碰撞发生在一个均匀静电场中（本实验装置给出：180 V/cm）
- 产生的电子和带正电离子的碎片被电场拉向两个方向
- 经过加速区（56 mm）和漂移区（112 mm）后，电子和离子分别到达两端的微通道板（MCP）探测器
- MCP 探测器直径为 100 mm，配备延迟线位置读出，可记录每个粒子到达的位置和时间
- 到达时间中第一个被探测到的电子作为触发信号，用于确定离子的绝对飞行时间（TOF）

结合粒子到达的位置和时间，可以重建每个离子的三维动量矢量。



##### 重离子选择

目标分子： **C₄H₄N₂**的三种同分异构体：



| 名称     |            | N 原子位置 | 加热温度 | 分子形状                  |
| -------- | ---------- | ---------- | -------- | ------------------------- |
| **哒嗪** | pyridazine | 邻位       | 210 °C   | 平面六元环，两 N 相邻     |
| **嘧啶** | pyrimidine | 间位       | 90 °C    | 平面六元环，两 N 隔一个 C |
| **吡嗪** | pyrazine   | 对位       | 120 °C   | 平面六元环，两 N 正对     |

这三个分子都是**平面六元环**结构，10 个原子在同一平面内。

样品是分子气相形式：样品加热气化后，由 1 bar 的氦气作为载气，通过 30 μm 喷嘴和两级 skimmer（300 μm 和 500 μm）形成束，与离子束碰撞。使用的是 C⁵⁺ 离子束，能量为 112.5 keV/u（per nucleon），对应的速度为2.13 原子单位（a.u.）。选择这个的原因为：

.相互作用时间极短（< 1 飞秒）:在supplement里面，用经典碰撞模型估算了多电离过程的持续时间：

```
- 电离截面 σ 定义为：只有当碰撞参数 b 小于半径 r 时（πr² = σ），电离事件才发生
- 多电离过程发生在弹丸穿过目标的距离 2r 内
- 该能量下的单电离截面取 σ = 1.0 × 10⁻¹⁴ cm²（原文参考文献 [51]）
- 弹丸速度 v = 2.13 a.u.
- 计算得到的多电离持续时间 ≈ 0.24 fs
```



这意味着整个电离过程在 0.24 飞秒 内完成。与此对比，分子内部的特征核运动时间尺度（振动、转动、分子内氢迁移）约为几到几十飞秒——电离速度是核运动速度的 10 倍以上。

[Supplement II, Fig. S2] 进一步展示了假设所有原子在作用开始时即被电荷化的情况下，C-H 距离随时间的演化曲线。在 0.24 fs 内，C-H 距离的变化 < 1%。只有当时间超过几飞秒后，C-H 距离才出现显著扩大。

结论：库仑爆炸可被视为在中性分子初始结构未发生任何重排的条件下发生——这是精确测定分子绝对结构的核心前提。

![image-20260723231412893](/home/asice-cloud/projects/air/p1/image-20260723231412893.png)

2.仅剥离外壳层电子，避免激发和二次过程. HCI 在这个中间能量范围主要剥离外壳层电子，产生的多电离分子离子具有有限的内部激发。这意味着：电离后分子直接触发库仑爆炸，无需等待 Auger 衰变或电荷重排 ; 避免了 X 射线 CEI 中 Auger 级联过程带来的额外时间延迟



3.布拉格峰能区——电离截面最高

该能量位于所谓的布拉格峰区域（Bragg peak region），即电离截面几乎最大的能量窗口。截面大意味着电离概率高，有利于高效地收集多个离子碎片的符合事件。



##### 库仑爆炸，点电荷模型

在点电荷（point-charge, PC）库仑爆炸模型中，多电离过程被假定为突然发生，所有组成原子被假定为瞬间被电荷化。所产生的原子离子被视为具有质量和电荷的点粒子，位于原子核的中心。它们的运动由彼此之间的库仑排斥力驱动，即：

![image-20260723234259258](/home/asice-cloud/.config/Typora/typora-user-images/image-20260723234259258.png)

通过求解这些方程可以得到不同的物理量，例如正文图 3 所示的末态动量矢量、正文图 2 所示的碎片间互角、以及supplement图 S2 所示的位置演化。模拟一个如图（定性的pyrimidine)

<img src="sim/fig2_simulation.png">



测量：

实验中选择了 **H⁺, C²⁺, C⁺, N⁺** 四重符合检测。具体含义是：每次碰撞事件中，只记录这些特定离子种类中的各一个，记录它们的动量矢量。

1. 避免检测盲区：C⁺ 和 C²⁺ 的质荷比不同（12 和 6），N⁺ 的质荷比为 14。如果检测两个相同质荷比的离子（比如两个 C⁺），它们的 TOF 过于接近，会产生死时间问题（dead time），导致无法区分
2. 仅取样 10 个原子中的 4 个：对于 10 个原子的复杂分子，检测所有碎片在技术上极其困难。但 Boll 等人（2022）和 Lam 等人（2024）已经证明：仅检测 3-4 个碎片就足以获取整个分子的全部结构信息,因为每次随机样本通过大量事件累积，覆盖了所有可能的原子组合

实际上，C²⁺ 可以来自 4 个 C 原子中的任何一个，C⁺ 来自其余 3 个 C 中的一个，H⁺ 来自 4 个 H 中的一个，N⁺ 来自 2 个 N 中的一个。通过收集大量事件，所有 10 个原子的信息都被随机采样覆盖了。

测量时间：哒嗪和嘧啶各 24 小时，吡嗪 12 小时。



##### 数据处理

A：

**第一步：TOF 滤波器**

在 COLTRIMS 的一次碰撞事件中，四个离子（如果都探测到了）按到达时间的早晚排序为 TOF₁、TOF₂、TOF₃、TOF₄。

Filter 1 — 在图 S5(a) 的 TOF₁ vs. TOF₂ 谱中设置筛选框：

- 要求第一个离子是 H⁺（质量最轻、飞得最快、TOF 最短）
- 要求第二个离子是 C²⁺（m/q = 6，TOF 次短）
- 这两个离子在 TOF 谱中分离得很好，识别准确率高

Filter 2 — 在图 S5(b) 的 TOF₁ vs. TOF_{2+3+4} 谱中设置筛选框：

这是真正有技巧的一步。问题出在第三和第四个离子上：

C⁺（m/q = 12）和 N⁺（m/q = 14）的质荷比非常接近（只差 2），加上每种离子因为初始动量的不同有 TOF 展宽——两台"钟"敲得差不多快，还各有自己的误差范围，导致信号重叠。

错误的可能： 一次事件中碎出来的是 C⁺+C⁺（总 m/q 效果和 C⁺+N⁺ 不同），但因展宽而被误判为 C⁺+N⁺。Filter 2 利用 TOF{2+3+4} = TOF₂ + TOF₃ + TOF₄ 的总和：C⁺+C⁺ 的总 TOF 比 C⁺+N⁺ 短（因为 N⁺ 质量大飞得慢），所以在 TOF₁ vs. TOF{2+3+4} 的二维谱中，它们出现在不同的垂直坐标位置。

    Filter 2 的原理（以 TOF 数值为例）：
      C⁺  约 100 ns，N⁺ 约 108 ns
      C⁺+C⁺    → TOF_{2+3+4} ≈ TOF₂ + 100 + 100 = TOF₂ + 200 ns
      C⁺+N⁺    → TOF_{2+3+4} ≈ TOF₂ + 100 + 108 = TOF₂ + 208 ns
      → 在 TOF_{2+3+4} 轴上差了 ~8 ns，可以被区分开来

结果： 经过 Filter 1 + Filter 2 后的事件集，就是 Fig. S5(c)、S5(d) 中显示的那些——它们是"干净"的 H⁺+C²⁺+C⁺+N⁺ 四重符合事件，也就是正文 Fig. 2 角关联谱的数据来源。Figs. S6 和 S7 分别是嘧啶和吡嗪的对应 TOF 滤波器图。



**第二步：角关联滤波器**

到了这一步，事件集已经是真正的四重符合事件了。但 Fig. 2 的角关联谱里出现了 14-21 个孤立的 unit（斑点）。不是每个 unit 都能直接用来画分子结构图像的。

原因：每个 unit 里的 C²⁺ 和 N⁺ 排列组合可能不同。如果 C²⁺ 这次是 C₂、那次是 C₃，那分子坐标系定义就变了——画出来的 Newton 图就是不同分子朝向的叠加。

角关联滤波器就是在 Fig. 2 中只选特定的 unit，用它里面的事件来画 Newton 图。具体选哪些 unit？答案在 C 节（Table S3）里。



B,C：所有unit的绘图并进行筛选

测到一个 C²⁺，但不知道它是分子环上哪个位置的 C——C₁、C₂、C₃、C₄ 都有可能(同时处于不等价位置，排除）。不同位置的 C²⁺ 意味着分子坐标系的"锚点"不同，画出来的图就不一样。如果不能区分这些情况，所有事件混在一起画，图就是糊的。

这就是采用角关联谱的妙处,互角的离散性自然地把不同 C²⁺ 来源的事件分开了。在角关联空间中，C²⁺ 是 C₂ 的事件落在一个 unit 里，C²⁺ 是 C₃ 的落在另一个 unit 里。角关联谱实现了一种天然的"分类"。



先要定义分子坐标系，以免歧义。原文定义如下：

```
The frame of reference is defined as follows. We define the direction of the C2+ momentum
vector as the x axis, as marked by the red arrows. For the panels with green background, the plane containing the momentum vectors of both C2+ and N+ is defined as the x-y plane. For the panels with gray background, the momentum vector of N+ distributes along the opposite direction of the C2+ momentum vector (-x direction). In this case, we define the x-y plane as the plane containing the momentum vectors of both C2+ and C+ .
```

![image-20260724022846222](/home/asice-cloud/.config/Typora/typora-user-images/image-20260724022846222.png)

以 Fig. 2(e) 中的 unit 9 为例，C²⁺ 和 N⁺ 可以同时对应 C₂+N₁ 和 C₃+N₁（及其等价排列）。这些情况下的动量图像是两种排列的叠加。此类单元被排除在动量成像之外。B 节检查哪些 unit 满足"一个 unit = 一个分子取向"，C则是选出最好的unit.

举例说明：

```
unit 9 内的两种排列：

排列 A: C²⁺=C₂, N⁺=N₁      排列 B: C²⁺=C₃, N⁺=N₁

在分子坐标系中：
  排列 A: C₂ 在 x 轴正方向 → 分子以"A 取向"对齐
  排列 B: C₃ 在 x 轴正方向 → 分子以"B 取向"对齐（旋转了约 60°）

如果你把 A 和 B 全部混在一起画 Newton 图：
  C₄⁺ 的动量在 A 取向中落在一个位置，在 B 取向中落在另一个位置
  → 两个位置都会出现信号 → 图上看起来 C₄ 占据了两个不同的角度
  → 你不知道哪个才是 C₄ 的真实位置
  → 图像模糊，无法用来确定结构
```

**排除逻辑：** 每个 unit 必须只对应一种 C²⁺+N⁺ 排列才能用于成像。如果一个 unit 里混入了两种排列，就算它们在角关联空间中重叠在同一个 unit 里（因为互角碰巧相同），在动量空间中它们产生的是两种不同分子取向的 Newton 图——叠加后没有意义。如图:

![image-20260724024539018](/home/asice-cloud/.config/Typora/typora-user-images/image-20260724024539018.png)



筛选标准

**条件一：** C²⁺ 和 N⁺ 的排列必须唯一（无叠加）。在 Fig. S8-S10 中，满足此条件的面板用**红色边框**标出。

**条件二：** 在满足唯一排列条件的所有 unit 中，选角关联谱中**强度最高**的那个。强度高 = 统计量大 = 信噪比好。

![image-20260724024357000](/home/asice-cloud/.config/Typora/typora-user-images/image-20260724024357000.png)

C:

##### Table S3 — 最终选择

|            | 哒嗪        | 嘧啶    | 吡嗪        |
| ---------- | ----------- | ------- | ----------- |
| **C 骨架** | unit 10     | unit 6  | unit 10     |
| **N 原子** | unit 8 + 12 | unit 6  | unit 6 + 10 |
| **H 原子** | unit 19     | unit 16 | unit 19     |

所有被选中的 unit 中，C²⁺ 都来自 C₁ 或其等价位置——保证分子在坐标系中有统一的取向。



D: 评估



```
A. 双层滤波器
  ├─ TOF 滤波器 → 剔除"离子种类认错"的假事件
  │   ├─ Filter 1: TOF₁vsTOF₂ → 锁定 H⁺, C²⁺
  │   └─ Filter 2: TOF₁vsTOF∑ → 排除 C⁺+C⁺ / N⁺+N⁺
  └─ 角关联滤波器 → 剔除"分子取向不一致"的事件

B. 全部 unit 逐一画 Newton 图
  ├─ 相同 C²⁺/N⁺ 排列的 unit → 合并到同一面板
  ├─ 绿色背景 → C²⁺+N⁺ 不共线，用 N⁺ 定 xy 平面
  ├─ 灰色背景 → C²⁺+N⁺ 共线（对位），改用 C⁺ 定 xy 平面
  └─ 含两种 C²⁺/N⁺ 排列的 unit → 叠加模糊 → 排除

C. 最终选取 unit（附录Table S3）
  ├─ 条件 1: C²⁺/N⁺ 排列唯一（B 节中红色边框的面板）
  ├─ 条件 2: 选强度最高的那个（统计量最好）
  └─ 所有选中 unit 的 C²⁺ 都来自 C₁ 或等价位置

D. 验证效果
  └─ 最差情形 SNR = 6.4 → 筛选流程有效
```



### 2.related articles

[1]

X-ray multiphoton-induced Coulomb explosion images complex single molecules:

首次证明：用 XFEL 的超强飞秒 X 射线脉冲触发库仑爆炸，可以对含 10-11 个原子的复杂分子进行全原子结构成像（包括所有氢原子），且不需要探测所有碎片,仅部分符合即足以获取全局结构信息。此前 CEI 一直被认为只能用于 3-5 个原子的小分子。



实验证据如下：

| 符合数 | 探测到的离子种类      | Newton 图 |
| ------ | --------------------- | --------- |
| 3 重   | I⁺ + N⁺ + C⁺          | A         |
| 4 重   | I⁺ + N⁺ + C⁺ + H⁺     | B         |
| 6 重   | I⁺ + N⁺ + 3×C⁺ + H⁺   | C         |
| 8 重   | I⁺ + N⁺ + 3×C⁺ + 3×H⁺ | D         |

原文结论：

> "If only a fraction of the generated ion fragments is detected... this usually implies a reduction of information. Due to the high repetition rate of the European XFEL, we could also record up to **eightfold ion coincidences**, which produce **identical-looking images** in this case (Extended Data Fig. 1). This reveals that for the studied planar molecules, **the reduced set of information from partial coincidences captures the essence of the asymptotic momentum density distribution of the fully fragmented molecule**."

换句话说：3 重符合（极少量信息）和 8 重符合（近乎全信息）给出的 Newton 图**一模一样**。这就直接证明了：不需要全部碎片，部分就够了。

extended fig:

![image-20260724034546830](/home/asice-cloud/.config/Typora/typora-user-images/image-20260724034546830.png)



[2] On the nonunique correspondence between initial molecular structure and measured Coulomb-explosion momentum maps

明确指出并系统分析了 CEI 中的一个原理性问题：非唯一性映射（nonunique mapping）。 即某一末态动量构型不一定能反推到唯一确定的初始分子结构,两种不同的初始结构可能产生完全相同的观测结果。CEI 的逆问题在某些情况下是不适定的(下图c就是无法分辨， 选择d,e的情形，在底角放置+2电荷，就可以避免这种情况）



![image-20260724113200353](/home/asice-cloud/.config/Typora/typora-user-images/image-20260724113200353.png)

论文中，通过选择合适的unit,避免非唯一映射。

### 3.Direct Evidence of Breakdown of Spin Statistics in Ion-Atom Charge Exchange Collisions

(略读)

论文实验在于验证或推翻这个假设：某一电子组态的各个自旋态的产生截面，按其自旋简并度来分配。比如电子组态 `1s² 2s2p` 对应的三重态 `³P` 有 3 个磁子能级（S=1, m_S = -1,0,1），单重态 `¹P` 只有 1 个（S=0），所以它们的产生截面比应当正好是 3:1。



论文实验使用反应显微镜（ReMi）在宽能域（1.25–70 keV/u）精确测量了 C³⁺ 离子碰撞 He 原子的单电子捕获过程，配合三电子渐近态密耦理论（3e-ASCC）外推至 400 keV/u，证明：

- 低能（<1 keV/u）：R = σ(³P) / σ(¹P) **< 1**，单重态占优，与统计预言的 3 截然相反
- 高能（>10 keV/u）：R 超过 3，稳定在约 3.6，也比统计预言高约 20%
- 自旋统计假设从头到尾都不成立





反应方程式:

$$C^{3+} (1s^2 2s\ ^{2}S) + He(1s^2) \rightarrow C^{2+} (1s^2 2s2l\ ^{1,3}L) + He^{+}(1s)$$

这就是一个单电子捕获（SEC，Single Electron Capture）过程：He 原子的一个 1s 电子被 C³⁺ 离子抢走，捕获到 C³⁺ 的 2l（l=0 或 1）轨道上。

为什么这个体系:

- 捕获后 C²⁺ 的组态是 `1s² 2s2l`——一个开壳层体系，有两个价电子（2s 和 2l）
- 2s 电子和捕获来的 2l 电子的自旋要么平行→**三重态 ³P**，要么反平行→**单重态 ¹P**
- **仅有两个末态通道**，不涉及复杂的级联路径
- 若自旋统计成立，截面比应当正好是 3



核心观测量：截面比 R

$$R = \frac{\sigma(^{3}P)}{\sigma(^{1}P)}$$

如果自旋统计成立，R = 3。凡是偏离 3，就说明有其他物理机制在起作用。



实际测量：

Q 值 = 碰撞前后电子结合能的改变。
不同量子态的结合能不同，所以 Q 值也不同。具体数值：电子捕获到 ¹P（单重态）→ Q ≈ 15–28 eV ; 电子捕获到 ³P（三重态）→ Q ≈ 28–40 eV
这两个在谱图上就是两个分开的峰。

Q通过测反冲离子 He⁺ 的纵向动量 P_long 和弹丸速度 v_p：
$$Q = -P_{long} \cdot v_p + \frac{1}{2} v_p^2$$

测几百万次碰撞事件，把每次的 Q 值填进直方图。得到两个峰，分别做高斯拟合：

- ¹P 峰的积分面积 ∝ σ(¹P)
- ³P 峰的积分面积 ∝ σ(³P)

$$R = \frac{³P峰面积}{¹P峰面积}$$

不同碰撞能量各做一次，得到 13 个 R 值，画成图 3 那条随能量上升的曲线。



![image-20260724111932453](/home/asice-cloud/.config/Typora/typora-user-images/image-20260724111932453.png)
