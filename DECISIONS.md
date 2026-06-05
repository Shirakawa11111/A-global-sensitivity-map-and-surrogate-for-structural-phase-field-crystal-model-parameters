# Route B · 决策日志 (Decisions Log)

镜像 Route A 的 `DECISIONS.md`。只记**已锁定**与**待定**的关键决策；推理见 `docs/DESIGN_DOSSIER.md`。

---

## 已锁定 (Locked)

| # | 日期 | 决策 | 依据 |
|---|---|---|---|
| L1 | 2026-06-02 | **固定协议 = K3 / R2 / P3**（Voronoi-Gaussian + 完美晶体参考 + rescale 不 clip） | Route A 黄金法则；K2/K3 差异在噪声内，取 K3 续 Paper 1 |
| L2 | 2026-06-02 | **响应量全部无量纲**；不声称绝对单位（GPa/eV） | 模型为 SC-CH 介观，~90× 尺度偏移（Route A 确证）；绝对标定属 Route C |
| L3 | 2026-06-02 | **M 剔出平衡 Sobol**；μ_d ∝ M 解析给出 | 守恒梯度流中 M 只缩放时间、不改平衡态 → S_i≡0 |
| L4 | 2026-06-02 | **λ 固定 = 0.01**（不作敏感参数） | 方法旋钮非物理参数；其敏感性已由 Paper 1 审计 + Route A λ-鲁棒性覆盖 |
| L5 | 2026-06-02 | **C₆₆ 不作独立响应**（2D 六角弹性各向同性）；用 C₆₆=(C₁₁−C₁₂)/2 作测量校验 | 弹性各向同性，独立常数仅 C₁₁,C₁₂ |
| L6 | 2026-06-02 | **直接复用** Route A 的 `SCCHModel`、T0–T5 生成器、协议栈、运行/存储模式 | 避免重写；保程序一致性 |
| L7 | 2026-06-02 | **GB 能 γ_GB(θ) 为缺陷叙事主线**（Tier 1）；SW/偶极形成能降级 | PFC 强项 + Read-Shockley 锚；拓扑抹平使 SW/偶极平衡态不可靠 |
| L8 | 2026-06-02 | 弹性常数用 **Wang-Huang-Liu 2018** 框架（零应力参考 + Gibbs + 有限应变 + 排除内应力） | 唯一自洽的 PFC 弹性测量法 |
| L9 | 2026-06-02 | **参数空间 = 路径 B**：升级 Ĉ₂ 为显式峰化核 + 宽度 α，扫 **{r₀, R, α, ψ̄} + X**；保留 Bessel 模型作 Paper-1 验证锚点 | 命中 md 本意 + 解锁 Adland 2019 有效温度轴 + 真正的 XPFC 普适性；Route B 本就"变模型固定协议" |
| L10 | 2026-06-02 | **目标期刊 = npj Computational Materials**（主投）；模板 Nature 系数字引用 | 方法 + 开源代理 + informatics 卖点最契合 + 影响力 |
| L11 | 2026-06-02 | **执行环境 = 远程 HPC，经 `ssh hpc`**（128 核，无 Slurm，nohup + multiprocessing/mpirun）。本地仅开发/smoke test/可视化；代码 rsync 推送、结果拉回本地分析 | 重型扫描（B-II/B-III）算力需求；复用 Route A 的 HPC 工作流 |
| L12 | 2026-06-03 | **HPC env = `~/routeb_env`**（venv --system-site-packages + `pip install --no-deps 'SALib<1.5'` → SALib 1.4.8 on numpy 1.26.4）。本地用 `/opt/homebrew/anaconda3/bin/python3`（同 numpy 1.26.4）。[解决 P9] | SALib≥1.5 要 numpy≥2，与 base numpy-1.x 编译的 scipy/sklearn/pyarrow 冲突 |
| L13 | 2026-06-03 | **修正 C3 化学势符号** —— `PeakedXPFCModel.chemical_potential` 重写（−mu3），μ=δF/δn 验证至 ~1e-10。vendored 锚点文件保持不动 | vendored SCCHModel 三体项 μ 号反（F₃=−⅓∫n s²，μ_C3 应为负），破坏纯-XPFC 弛豫。见 B0_FINDINGS F2 |
| L14 | 2026-06-03 | **弛豫用线性稳定积分器** `relax_stabilized`（convexity-split 半隐式），dt 可大（1e-1）；runner 已切换 | 冻结半隐式方案对正定高斯峰核欠阻尼、不下降。见 B0_FINDINGS F3 |
| L15 | 2026-06-03 | **Ω_valid（B-0）= 整个 Sobol (r₀,R) box 在 ref α/ψ̄ 下 100% 可行**（HPC 全分辨率 225/225 成六角晶，hex6∈[0.96,0.99]，A_s∈[3.75,5.40]，0 unhealthy）。Fig.1=`outputs/fig1_phase_diagram_full.png` | Sobol 范围无浪费样本。pilot 的高-R 'invalid' 是分辨率假象（14→20 pts/cell 后消失）→ 高-R 需足够分辨率（B-II 注意）|
| L16 | 2026-06-03 | **#9 零应力晶格（连续法 warm-start）稳健可用**：ref/R×1.5/r0×1.05/α×1.5 全部凸、min 被 bracket，C₁₁+C₁₂>0 且随 R 增大变硬（271→458）。**必须 warm-start 连续法**（同种子各点独立弛豫会落不同亚稳态 → F/A 非抛物、模量出负值）。注：高斯峰平衡 a* 比 x*/r₀ 大 ~8–12%（系统偏移，已 bracket）| Wang-2018 零应力参考；见 docs/B2_FINDINGS.md |
| L17 | 2026-06-03 | **收紧 Sobol 的 R/α 上界**：R ×[0.6,1.4]、α ×[0.6,1.3]（原 ×[0.5,2.0]）；r₀/ψ̄ 不变 | B-II Sobol pilot：高 R+高 α 角落 23.5% 不可行 + affine C₁₂ 差分不稳 → 收紧使 box 更可行、矩阵更干净 |
| L18 | 2026-06-03 | **完美晶体敏感性矩阵（生产级）交付**：N=128 Sobol，93.3% valid，全 S_T∈[0,1]；R→刚度(0.80–0.87)、α→泊松/C₁₂(0.68–0.74)、r₀→a*(0.58)、ψ̄→弱。`outputs/sobol_pilot_matrix.png` | Route B 核心结果；N=256 收紧 CI 为可选精化 |
| L19 | 2026-06-03 | **B-III 缺陷能学受模型限制**（诚实结论）：空位近简并(E_vac≈0)、SW/偶极拓扑抹平、GB 非-CSL 被消解 → 唯一稳健缺陷响应 γ_GB 需专门 CSL 构造 | 与 Route A 介观/拓扑抹平一致；论文 framing：完美晶体敏感性稳健，缺陷/晶界受限=可靠域边界 |

---

## 已解决 (Resolved 2026-06-02)

| # | 决策 | 结论 |
|---|---|---|
| P1 | 参数空间路径 | **路径 B**（见 L9） |
| P2 | 主分析维度 D | **{r₀,R,α,ψ̄}=4 起步**，X 视 pilot 并入（→5）；bootstrap CI 定是否放大 |
| P3 | 目标期刊 | **npj Comput. Mater.**（见 L10） |
| P4 | 项目落位 | **确认**：`/Users/bojingkai/Desktop/Route_B/` 镜像 Route A 结构（src/route_b、cases、docs、paper、scripts、experiments、outputs、tests） |
| P5 | 反向标定 demo 范围 | **demo 级**（1 figure，1 section）；不滑向 Route C |

## 待定 (Pending)

| # | 决策 | 何时定 |
|---|---|---|
| P6 | ✅ 已解决 | 高斯峰核；**R_ref = 2.0×curvature-matched peak height ≈ 1.92**（复现锚点 a*≈1.865 + 6-fold），**α_ref = curvature-matched ≈ 0.816**（calib_anchor.py）。a* 受箱体量化 → 零应力晶格精化留 B-II |
| P7 | Saltelli N 是否从 64 放大到 256–512 | B-II pilot 后按 bootstrap CI 宽度定 |
| P8 | E_vac 是否纳入 Tier 1 | B-0 pilot 验证空位在守恒动力学下是否亚稳 |
| P9 | HPC 上 `SALib` 安装方式 | 独立 conda/venv 环境（推荐，共享节点不污染 base）vs `pip install --user`；B-0 前定 |
