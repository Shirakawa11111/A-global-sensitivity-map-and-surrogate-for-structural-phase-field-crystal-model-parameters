# Route B · 设计方案 (Design Dossier)

> **产出方式**：`academic-paper` skill 的 plan 模式（intake → structure → argument 流水线）+ 领域分析。
> **状态**：设计阶段 **v0.2 定稿**（2026-06-02 锁定：参数空间=路径 B；期刊=npj Comput. Mater.；其余见 §12 与 `../DECISIONS.md`）。下一步：Phase B-0。
> **前置**：Paper 1（APSUSC，已投）、Route A（协议稳健性，已完成，PRB 草稿）。
> **本文件用途**：作为 Route B 全程（B-0…B-V）的研究 + 论文设计基准。所有"锁定决策"进 `../DECISIONS.md`。

---

## 0. 一句话定位 (TL;DR)

固定 Route A 推荐的 MD→ψ 转换协议（**K3/R2/P3**），**系统扫描 PFC/XPFC 模型参数**，用 Saltelli 采样 + Sobol 全局敏感性，量化每个参数对一组**无量纲**力学/缺陷/晶界响应的敏感度，产出一张**参数 × 响应敏感性矩阵** + 一个开源 GP 代理模型，作为后续标定（Route C）的前置地图。

与 `route_B_sensitivity_matrix.md` v1.0 的两处关键修正：**(1) 响应量改为无量纲**（模型实为介观 SC-CH，~90× 尺度偏移，见 §3）；**(2) 参数空间按真实模型重定义**（无 Gaussian 宽度 α，见 §4）。

---

## 1. Paper Configuration Record（intake 输出，待确认）

| 项 | 取值 | 说明 / 备选 |
|---|---|---|
| Paper type | **IMRaD（方法/计算类）** | 原创计算数据；结构见 §8 |
| Discipline | Computational materials science / multiscale modeling + materials informatics | |
| 目标期刊（推荐） | **npj Computational Materials**（主投） | 方法 + 开源代理 + informatics 卖点最契合；影响力高 |
| 目标期刊（备选） | **Modelling Simul. Mater. Sci. Eng. (MSMSE, IOP)** | PFC 方法论的天然主场，审稿人对口，命中率高 |
| 目标期刊（备选） | **Phys. Rev. Materials** | 与 Route A（PRB）程序一致；REVTeX |
| Citation 格式 | 数字制（Vancouver/IEEE 风格） | 三个候选都用数字制；定稿随期刊锁定 |
| Output format | **LaTeX + .bib**（npj 模板 / 或 REVTeX 4.2 复用 Route A） | |
| 语言 | 正文英文 + 双语摘要（zh-TW + EN） | skill 标配 |
| 目标字数 | 正文 ~7,000 词（方法论文区间） | |
| 既有材料 | Paper 1、Route A 代码与草稿、本 md 思路 | 无需跑 deep-research 文献阶段，但建议做一次 novelty 核验（§7 注） |

> **IRON RULE**：进入正式 literature/drafting 前，用户须确认本表（尤其期刊与引用格式）。

---

## 2. 从 Route A 锁定的输入（不可再议的地基）

**2.1 固定协议**（Route B 的"控制变量"）：
- 后处理 **P3（rescale，不 clip）** —— Route A 黄金法则；P1/P2 发散或收敛差，P4 可用但 P3 更优。
- 参考 **R2（完美晶体）**。
- 核函数 **K3（Voronoi-modulated Gaussian）** —— 论文 1 血统；K2/K3 差异在网格/势噪声内，取 K3 保持与 Paper 1 一致。
- 场重标目标：`mean_target=0.18, peak_target=0.98, vacuum_cutoff=0.01`。

**2.2 冻结模型事实**（来自 `Route_A/src/route_a/config.py` + `sc_ch_model.py`，逐字核对）：
```
F = ∫[½n² − (η/6)n³ + (χ/12)n⁴]dA           (ideal)
    − ½∫ n·IFFT(Ĉ₂ n̂)dA                      (two-point)
    − Σ_j ⅓∫ n·s_j²dA, s_j=IFFT(Ĉ₃ⱼ n̂)       (three-point)
    + ½λ∫ mask·(n−n0)²dA                      (morphological constraint, 仅缺陷用)
Ĉ₂(k) = −2R·J₁(r₀k)/(r₀k)                     ← Bessel 形，无 Gaussian 宽度！
Ĉ₃ⱼ(k) = X·iᵐ·Jₘ(r₀k)·{cos,sin}(mθ)
```
参考值：`a0=1.0, R=4π/√3≈7.255, X=2.5, m=3, η=0.25, χ=0.5, r0_a0_ratio=1.22604, λ=0.01, dt=1e-7, M=1.0, nx=512, max_steps=20000, tol=1e-5`。动力学：`∂n/∂t = M∇²μ`，semi-implicit。

**2.3 可复用资产**（直接 import，不重写）：
- `SCCHModel`（求解器，含 `relax()`/`free_energy()`/`chemical_potential()`）。
- T0–T5 生成器 `cases.py::make_T0…make_T5`（含空位 T1、SW T2、位错偶极 T3、5° GB T4、15° GB T5），已参数化（`nx_cells, ny_cells, a_cc, GB 角度`），**直接复用**。
- 协议栈 `kernels.py/reference_density.py/postprocess.py/pipeline.py::Protocol`，命名约定 K#/R#/P#/T# 沿用。
- 运行/存储模式：`scripts/run_matrix_parallel.py`（multiprocessing），输出 `metrics.csv + summary.json`；HPC 128 核（`ssh hpc`，无 Slurm，用 `nohup`/`mpirun`）。

---

## 3. 关键科学决策 ①：无量纲化 (locked)

Route A 已确证：模型是 **约束 Cahn–Hilliard 介观模型（SC-CH, λ=0.01）**，`a0_nd=1.0` 对应介观波长，与原子间距存在 **~90× 尺度偏移**；缺陷拓扑（5-7 环）在弛豫后被抹平。

**后果与对策**：
- 所有响应量用**模型无量纲单位**（能量/面积、无量纲弹性常数等）。跨参数比较仍有效，跨绝对尺度不声称。
- 绝对单位（GPa/eV）= Route C 标定的事，**Route B 明确不碰**。
- 报告时用**无量纲比值/标度律**讲故事（如 C₁₂/C₁₁、γ(15°)/γ(5°)、E_f∝R^β），避开绝对尺度陷阱。

这把 Route B 的卖点从"预测绝对性能"换成"**为标定提供参数→响应的无量纲灵敏度地图**"——这是诚实且对 Route C 有刚需的定位。

---

## 4. 关键科学决策 ②：参数空间重定义（待用户拍板，见 §12-Q1）

`route_B` md v1.0 假设的 XPFC 参数是 `{r₀, R, α(峰宽/有效温度), ψ̄, M}`——这是 Greenwood-Rottler-Provatas / Jaatinen 式 **Gaussian-peak XPFC** 的知识。但**冻结模型的 Ĉ₂ 是 Bessel 形，没有独立的峰宽 α**。真实可调旋钮是 `{r₀, R, X, η, χ, ψ̄}`。

并且：**M（迁移率）从平衡 Sobol 中剔除**——守恒梯度流里 M 只线性缩放时间、不改平衡态，对所有平衡响应 S_i≡0；动力学响应 μ_d ∝ M 解析给出。**λ 也固定**（数值/方法旋钮，非物理材料参数；其敏感性已由 Paper 1 局部审计 + Route A 的 λ-鲁棒性检查覆盖）。

### 两条路径（这是本设计最重要的分叉）

**路径 A — 模型忠实（最大延续性）**：扫现有 Bessel 模型的 `{r₀, R, X, ψ̄}`（4 参，主分析）+ 可选 `{η, χ}`（扩展到 6 参）。
- ✅ 与 Paper 1 / Route A 完全同一模型，零模型风险，最快。
- ❌ 没有"有效温度/峰宽"轴 → 无法与 Adland 2019（弹性常数的温度/密度依赖）对话；"XPFC 参数敏感性"实为"此特定 PFC 变体的参数敏感性"，普适性弱。

**路径 B — XPFC 升级（推荐，普适性强）**：把 Ĉ₂ 升级为**显式峰化核 + 宽度 α**（如 Gaussian 峰 `Ĉ₂(k)=R·exp[−(k−k₀)²/(2α²)]`，k₀ 由 r₀ 定，GRP/Jaatinen 标准式），扫规范 `{r₀(↔k₀), R, α, ψ̄}` + 三体 X。保留 Bessel 模型作为"Paper-1 锚点"用于验证/连续性。
- ✅ 命中你 md 的本意（α 在场）；解锁 Adland 2019 的有效温度-弹性对话（最有意思的物理在这条轴上）；让论文成为真正的"XPFC 参数敏感性"研究，更适合 npj/Acta 级别。
- ❌ 与 Route A 冻结模型分叉（但 Route B 本就是"变模型、固定协议"，模型不必冻结）；需少量新核代码 + 重做 B-0 可行域扫描。

> **关键洞察**：Route B 的任务**就是变模型参数**——"冻结模型"是 Route A 的职责。Route B 只需固定**协议**（Route A 给的 K3/R2/P3），模型参数化方式可自选。因此路径 B 在科学上完全正当。

> ✅ **DECISION（2026-06-02, locked = L9）：路径 B**。理由：普适性 + Adland 2019 有效温度对话 + 命中 md 本意；代价小。Bessel 模型保留为验证锚点。下文 §5–§11 以路径 B 的参数轴 {r₀,R,α,ψ̄}+X 为准。

### 参数表（以路径 B 规范命名；路径 A 把 α 换成 {η,χ}）

| 符号 | 物理含义 | 参考值 | 扫描范围（相对 ref） | 对数采样 |
|---|---|---|---|---|
| r₀ (k₀) | 关联峰位 / 点阵选择 | 1.22604 | [0.9, 1.1]× | 否 |
| R | 二点峰高 / C₂ 幅度 | 7.255 | [0.5, 2.0]× | 是 |
| α | 峰宽 / 有效温度（仅路径 B） | 待定（B-0 标定） | [0.5, 2.0]× | 是 |
| X | 三体幅度 / 六角对称强度 | 2.5 | [0.5, 2.0]× | 是 |
| ψ̄ | 平均场 / 相图位置 | 0.18 | 0.18 ± 0.05 | 否 |
| ~~M~~ | ~~迁移率~~ | 1.0 | **剔除**（μ_d∝M 解析） | — |
| ~~λ~~ | ~~形貌约束权重~~ | 0.01 | **固定**（方法旋钮） | — |

主分析维度 D：路径 B = 4 {r₀,R,α,ψ̄}（X 可并入→5）；路径 A = 4 {r₀,R,X,ψ̄}（+η,χ→6）。

---

## 5. 响应量清单（按模型可信度重新分层）

> ⚠️ 物理修正：**2D 六角面内弹性各向同性**，独立弹性常数只有 2 个（C₁₁, C₁₂）；**C₆₆=(C₁₁−C₁₂)/2 不独立**，作为测量代码的一致性校验，不作为独立响应。2D 杨氏模量 Y=(C₁₁²−C₁₂²)/C₁₁，泊松比 ν=C₁₂/C₁₁。

| 层级 | 响应量 | 模型支持 | 备注 |
|---|---|---|---|
| **Tier 1 主响应（solid，写正文 figure）** | C₁₁, C₁₂（→ Y, ν） | ✅ 完美晶体平衡态，标准 PFC 弹性 | Wang 2018 框架测量 |
| | a*（平衡点阵间距） | ✅ | 主要由 r₀ 决定（先验） |
| | A_s（密度调制幅度） | ✅ | 单模幅度 |
| | f₀（自由能密度） | ✅ | |
| | **γ_GB(θ), θ=5°,15°** | ✅✅ PFC 看家本领 | Read-Shockley 锚；含 GB 能 + 核能/斜率 |
| | C₆₆ 一致性比 = 2C₆₆/(C₁₁−C₁₂) | ✅ | 校验，≈1 即测量正确 |
| **Tier 2 次响应（可测但有保留）** | E_vac（空位超额能） | ⚠️ 守恒动力学下可能亚稳 | B-0 pilot 验证后决定是否纳入 |
| **Tier 3 重构（拓扑抹平）** | SW / 5-7 偶极"形成能" | ❌ 平衡态不可靠 | 改测"初始映射场超额能"或降为 supplementary/limitation |
| **解析（不采样）** | μ_d | — | μ_d ∝ M |

**测量方法**：
- **弹性常数（Wang-Huang-Liu 2018 框架）**：完美晶体弛豫到零应力参考态 → 施加有限（Green-Lagrange）应变 ε_xx/ε_xy 列阵 → 固定胞形内部再弛豫 → 用 **Gibbs 自由能**、**显式排除内应力**、二阶差分 `C_ij=(1/V)∂²F/∂ε_i∂ε_j`。完美晶体子空间用**纯 XPFC（λ=0）弛豫合成单模种子**（无 MD 映射场可约束）。
- **γ_GB(θ)**：双晶（两晶粒错向 θ，周期）→ 弛豫 → `γ=(F_bicrystal−F_perfect)/(2L_GB)`（周期胞 2 条 GB）。复用 T4/T5 生成器，并参数化 θ 做 Read-Shockley 拟合 `γ(θ)=E₀θ(A−lnθ)`。缺陷/GB 子空间用**映射场 + λ=0.01 约束**（防拓扑抹平）。
- **形成能**：`E_f=(F_defect−(N_def/N_perf)F_perfect)`，无量纲。

---

## 6. 实验设计（统计有效性）

**6.1 可行域预筛（Phase B-0）**：并非所有参数组合给出合理稳态。
```
对 (r₀, R[, α]) 网格 + ψ̄ 切片：
  1. 合成单模种子 → 纯 XPFC 弛豫到平衡
  2. 检查是否形成正确六角点阵（结构因子峰 / 环统计）
  3. 检查 ψ̄ 在固相区（相图）
  4. 标 valid / invalid → 定义 Ω_valid
验收：Ω_valid 内 ≥80% 采样点稳定成晶。
```
输出 **figure 1**（ψ̄–r₀ 或 R–r₀ 相图 + 可行域边界）。

**6.2 主采样（Saltelli + Sobol via SALib）**：
- 成本 = N·(2D+2) 次模型运行。**先 pilot 后放大**：
  - Pilot：D=4 → N=64 → 640 runs，算一阶 S_i + 总效应 ST_i，**bootstrap 置信区间**看收敛。
  - 放大：N=256–512 → 2,560–5,120 runs（若 pilot CI 太宽）。
- 输出一阶 S_i、总效应 ST_i、二阶交互 S_ij（每个响应独立分析）。
- **风险控制**：每个响应单独 Sobol；非物理点（落 Ω_valid 外）用 NaN 屏蔽并 log 丢弃比例（不静默截断）。

**6.3 高分辨切片**：选 ST_i 最大的 2 个参数做 11×11 网格 → PDP（partial dependence）图，展示标度律/非单调性。

**6.4 非维化**：所有响应除以参考态对应量（无量纲），跨响应同尺度入热图。

**6.5 代理模型 + 交叉验证**：
- GP（sklearn，Matérn/RBF + **ARD 各向异性长度尺度**）。**ARD 长度尺度本身就是参数重要性读数，与 Sobol 互为交叉验证**（一个优雅的内部一致性论据）。
- 报告每个响应的 CV R²；强非线性响应（CV R² 低）标注，必要时 NN 备选（md Q5）。
- 开源代理权重（npj 数据伦理加分）。

**6.6 反向标定演练（Phase B-IV，demo 级）**：
- 复用 Paper 1 的 GP/BO 基础设施。
- 目标设为**无量纲比值**（避开绝对尺度）：如同时匹配目标 ν=C₁₂/C₁₁ 与 γ(15°)/γ(5°)。
- 多目标 BO（带 Ω_valid 边界约束，防外推到不可行域）求 θ* → 全模型验证。
- 验收：标定误差 < 20%/目标。

**执行环境（locked, L11）**：所有计算密集扫描（B-0 相图、B-II/B-III Saltelli 主采样）在**远程 HPC 上经 `ssh hpc` 执行**（128 核，无 Slurm → `nohup` + `multiprocessing`/`mpirun` 并行；复用 Route A 的 `scripts/run_matrix_parallel.py` 模式）。本地（worktree）仅做开发、单元/smoke test 与结果可视化。流程：本地写代码 → `rsync`/`scp` 推到 HPC → `nohup` 后台跑 → 拉回 `metrics.csv`/场数据 → 本地分析出图。

> **已验证 2026-06-02**：host `nanolab2023`，128 核，LAMMPS `/usr/bin/lmp`，Anaconda Python `/home/rc/anaconda3/bin/python3` 已含 numpy/scipy/sklearn/pandas/matplotlib/h5py；**仅缺 `SALib`**（Sobol 核心库）。`nanolab2023` 是共享节点 → B-0 前为 Route B 建**独立 conda/venv 环境**（推荐）或 `pip install --user SALib`，勿污染 base env。

**计算量估算**：完美晶体可用小胞（几个点阵周期）→ 单次秒~分钟级，便宜；GB 双晶需大胞 + 长弛豫 → 主导成本。总量级 ~数千次 GB 运行 → **HPC 128 核约数天**（B-III 是关键路径，4 周合理）。

---

## 7. 新颖性与文献定位

**Gap 陈述**：PFC 参数↔性能关系目前仅有**分片/解析**结果（单模弹性）或**正向拟合**（给定材料标定参数），缺少 **(a)** 同时量化主效应 + 交互效应的**全局方差型敏感性分析**、**(b)** 跨"弹性 + 缺陷 + 晶界"响应电池的**统一**处理、**(c)** 可复用的**敏感性矩阵 + 代理模型**交付物以指导标定。Route B 填这个洞。

| 对照对象 | 它做了什么 | Route B 的差异/增量 |
|---|---|---|
| Elder & Grant, PRE 70, 051605 (2004) | 单模解析 PFC 弹性 | 全局数值 SA，多参数 + 缺陷/GB |
| Wang, Huang, Liu, PRB 97, 144112 (2018) | PFC 弹性常数的正确测量框架 | **采纳为测量方法**，并扩展到 SA |
| Adland et al., PRB 100, 104101 (2019) | 弹性常数的温度/密度依赖 | 系统 SA，含有效温度轴（路径 B） |
| Greenwood, Rottler, Provatas, PRE 83, 031601 (2011) | XPFC 结构核参数化（正向） | **逆向**：哪些参数控哪些响应 + 代理 |
| Jaatinen et al., PRE 80, 031602 (2009) | EOF-PFC 标定 bcc Fe（正向） | 同上 |
| Saltelli et al. 2010 (+ SALib) | Sobol/方差型 SA 方法 | 方法移植；首次用于 PFC/XPFC 参数空间 + 全响应电池 |

> **注（IRON RULE 合规）**：以上文献来自用户 md，进入正式参考文献前每条须 DOI 核验；不得新增未经核验的引用。建议 B-V 前跑一次 `deep-research`/`academic-pipeline` 的 novelty + 引用核验（确认"首个全局 SA"声明无人捷足先登）。

---

## 8. 论文大纲（IMRaD-方法变体）+ 实验→figure 映射

目标 ~7,000 词。**核心 figure = 敏感性矩阵热图（Fig. 4）**。

| § | 章节 | 词数 | 核心内容 | figure/来源实验 |
|---|---|---|---|---|
| 1 | Introduction | ~900 | PFC 标定的痛点；参数↔性能映射缺失；Route B 的问题与贡献（§7 gap） | — |
| 2 | Model & Methods | ~1,600 | 2.1 固定协议（Route A 锚定）；2.2 模型与参数空间（§4）；2.3 响应量与测量（§5，Wang 2018）；2.4 采样与 Sobol（§6）；2.5 非维化 | Fig. 1 可行域相图（B-0） |
| 3 | Results | ~2,000 | 3.1 完美晶体子空间敏感性（B-II）；3.2 缺陷/GB 子空间（B-III）；3.3 敏感性矩阵（核心）；3.4 代理 + ARD 交叉验证 | Fig. 2 弹性 PDP；Fig. 3 γ_GB(θ) 标度；**Fig. 4 敏感性矩阵热图**；Fig. 5 GP 校验 + ARD vs Sobol |
| 4 | Discussion | ~1,500 | 物理机制（反直觉趋势找解释）；"弹性主导" vs "能量势垒主导"响应类型；与 Elder-Grant/Adland 对话；无量纲定位与对 Route C 的意义 | — |
| 5 | Inverse-calibration case study | ~600 | B-IV demo（无量纲比值目标） | Fig. 6 BO 收敛 + θ* 验证 |
| 6 | Conclusion + Limitations | ~400 | 一句话贡献；SC-CH 介观/拓扑抹平/单材料/单势 等诚实局限；未来工作（含真原子尺度 XPFC、α 轴若走路径 A） | — |
| — | Data/Code availability | — | 开源代码 + 代理权重 | — |

**Title 候选**（EN）：
1. *A global sensitivity matrix for phase-field-crystal model parameters: from correlation-kernel knobs to elastic and grain-boundary response*
2. *Which phase-field-crystal parameters control mechanical response? A variance-based sensitivity analysis with an open surrogate*
3. *From parameters to properties: global sensitivity analysis of an XPFC model for graphene elasticity and grain-boundary energetics*

---

## 9. 论证蓝图 (Argument Blueprint)

**核心论点 (thesis)**：在固定的 MD→ψ 协议下，PFC/XPFC 模型的少数关联核参数以**可量化、可预测**的方式支配其无量纲力学/晶界响应；这种支配结构（敏感性矩阵）+ 代理模型，把此前依赖经验试错的参数标定转化为有方向的优化问题。

**Claim–Evidence 链**：
- C1：参数→响应存在系统映射 → E：Sobol S_i/ST_i 显著非零 + GP 高 CV R²（Tier 1 响应）。
- C2：不同响应类型有**不同**主导参数 → E：敏感性矩阵列间排序差异（弹性 vs γ_GB）；二阶交互 S_ij。
- C3：存在简洁标度律 → E：PDP 拟合（如 E_f∝R^β、γ(θ) Read-Shockley、a*∝r₀）。
- C4：矩阵可直接用于标定 → E：B-IV 反向标定 demo 命中无量纲目标。

**预判审稿攻击 & 防御**：
| 攻击 | 防御 |
|---|---|
| "这是介观 SC-CH，不是真 XPFC，结论有何意义？" | 明确无量纲定位（§3）；Route A 已确证；声称的是**相对灵敏度结构**而非绝对能学；对标定有刚需。 |
| "为什么不扫 λ（Paper 1 说它主导）？" | λ 是方法旋钮非物理参数；其敏感性已由 Paper 1 审计 + Route A λ-鲁棒性覆盖；固定以隔离物理参数效应。 |
| "100 点 Sobol 收敛吗？" | pilot→放大 + bootstrap CI（§6.2）；报告收敛诊断。 |
| "拓扑抹平使缺陷形成能不可信" | 主动披露（Tier 3）；GB 能（Tier 1，PFC 强项）承担缺陷叙事主线；SW/偶极降为 supplementary。 |
| "缺绝对验证" | 不声称绝对；Wang 2018 框架保证弹性测量自洽；C₆₆ 一致性校验。 |

---

## 10. 风险与缓解（在 md v1.0 基础上更新）

| 风险 | 后果 | 缓解 |
|---|---|---|
| 参数落 Ω_valid 外 | Sobol 含非物理点 | B-0 预筛 + NaN 屏蔽 + 记录丢弃率 |
| Sobol 不收敛 | 矩阵不可信 | pilot 64 + bootstrap CI → 放大 |
| 拓扑抹平 | 缺陷形成能失真 | GB 能挑大梁；SW/偶极改测初始场超额能或降级 |
| 量纲不一致 | 跨响应比较失真 | 全部无量纲化 |
| 代理外推 | BO 给出 Ω_valid 外 θ* | BO 加边界约束 |
| 弹性受内应力污染 | C_ij 不可信 | 严格 Wang 2018（零应力参考 + Gibbs + 有限应变） |
| GB 大胞算力 | B-III 超期 | HPC 128 核；GB 是关键路径，优先排程 |
| 路径 B 新核引入 bug | 结果错 | 保留 Bessel 锚点回归测试；新核单元测试 + 解析极限校验 |

---

## 11. 分阶段流程（B-0…B-V，refined）

| Phase | 周期 | 任务 | 验收 |
|---|---|---|---|
| **B-0** 可行域 + 相图 | 2 周 | 锁协议 K3/R2/P3；（路径 B）实现峰化核 + 标定 α 参考值；扫相图定 Ω_valid | Ω_valid 内 ≥80% 成晶；Fig.1 |
| **B-I** 基础设施 | 2 周 | `XPFCRunner(θ)`；弹性(Wang2018)/γ_GB/E_f/相统计 响应模块；SALib/Saltelli；结果库（CSV+JSON，沿用 Route A，必要时 HDF5） | ref 参数下复现 Route A baseline，误差<1% |
| **B-II** 完美晶体子空间 | 2 周 | Saltelli×完美晶体 → C₁₁,C₁₂,a*,A_s,f₀；逐响应 Sobol；PDP | ≥2 参数 S_i>0.3；趋势合单模理论；C₆₆ 校验≈1 |
| **B-III** 缺陷/GB 子空间 | 4 周 | Saltelli×{T1,T4,T5(+θ 扫)} → γ_GB,E_vac；分缺陷 Sobol；对比响应类型 | 不同缺陷给出不同参数排序；γ(θ) Read-Shockley 可拟合 |
| **B-IV** 反向标定 demo | 2 周 | GP 代理 Y(θ)；多目标 BO 命中无量纲比值；全模型验证 | 标定误差<20%/目标 |
| **B-V** 论文撰写 | 3–4 周 | 用 `academic-paper` full/outline 模式 + `academic-paper-reviewer`；novelty+DOI 核验；开源 | 完整草稿过内审 |

---

## 12. 决策状态（2026-06-02 已解决）

- **Q1 参数空间** → **路径 B**（升级峰化核 + α，扫 {r₀,R,α,ψ̄}+X）。✅
- **Q2 主分析维度** → **{r₀,R,α,ψ̄}=4 起步**，X 视 pilot 并入；bootstrap CI 定是否放大。✅
- **Q3 目标期刊** → **npj Comput. Mater.**（Nature 系数字引用）。✅
- **Q4 项目落位** → 确认 `/Users/bojingkai/Desktop/Route_B/` 镜像 Route A 结构。✅
- **Q5 反向标定 demo** → demo 级（1 figure / 1 section），不滑向 Route C。✅

**仍待 B-0 实验定**（见 DECISIONS P6–P8）：峰化核具体形式与 α 参考值；Saltelli N 是否放大；E_vac 是否进 Tier 1。

---

*文档结束 · v0.1*
