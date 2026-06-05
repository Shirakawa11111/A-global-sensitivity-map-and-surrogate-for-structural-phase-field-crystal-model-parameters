# Phase B-0 · 技术发现 (Findings)

> 2026-06-03。B-0 基础设施搭建中发现并解决的关键问题。脚本见 `scripts/diag_*.py`、`scripts/smoke_b0.py`。

## F1 · 锚点核一致性 ✅
`PeakedXPFCModel(kernel_form='bessel')` 与 vendored `SCCHModel` 的 Ĉ₂、Ĉ₃ 核及 `free_energy` **逐位相同**（`smoke_b0.py`）。路径 B 的高斯峰核 `Ĉ₂(k)=R·exp[−(k−k₀)²/(2α²)]`，k₀=x⋆/r₀（x⋆=5.1356）。

## F2 · 🔴 冻结模型的 C3 化学势符号错误（已修，影响 Route A）
**现象**：`diag_grad.py` 比较 μ 与 δF/δn 的有限差分——**X=0（无三体）时 μ=δF/δn 精确（~1e-10）；X≠0 时不一致（~1e-2），bessel 与 gaussian 误差完全相同**。
**根因**：vendored `SCCHModel.chemical_potential` 的三体项 `mu_pfc = ... + mu_3_contrib`，但 F₃=−⅓Σⱼ∫n·sⱼ² 的泛函导数应为 **负**：δF₃/δn = −⅓Σⱼ[sⱼ² + 2·IFFT(conj(Ĉ₃ⱼ)·FFT(n sⱼ))]。即号反了。
**修复**：`route_b/model.py::PeakedXPFCModel.chemical_potential` 重写，用 `− mu3`（vendored 锚点文件不动）。修后 μ=δF/δn 全部 ~1e-10。
**为何 Route A 没暴露**：Route A 动力学被形貌约束 λ-pin（拉向映射场 n0）主导，且核心指标在 ψ_init（初始映射场）上测；自由弛豫的 C3 梯度错误被掩盖。
**✅ Route A 影响（已审计 2026-06-03，见 `ROUTE_A_C3_AUDIT.md`）**：Route A **结果实质不受影响**。初始场指标（`ring_l1_init` 主保真度、`roughness_init`、所有 `*_init`）逐位相同（数学免疫）；受影响的弛豫后指标（`l2_change`、`Ef_rel`、`F_final`）buggy-vs-fixed 变化 **≤0.2%**（λ-pin + 小 dt 主导，C3 贡献小）；可采性、协议排序、决策树（K3/R2/P3）不变。建议 Route A 修正符号 + SI 加一句说明，无需修订结果。

## F3 · 冻结时间积分器不适配正定高斯峰核（已建稳定积分器）✅
**现象**：`diag_dt.py`——冻结 semi-implicit/explicit 方案对高斯峰核（处处为正）欠阻尼，任何 dt 都不下降（dF>0，dt 越大越发散）。半隐式的隐式稳定项对正核不足（denom≈1，退化为显式）。
**修复**：`relax_stabilized` / `evolve_stabilized` —— 线性稳定（convexity-split）半隐式：
`n̂⁺ = n̂ − M·dt·k²·N̂(n)/(1 + M·dt·k²·A)`，A 取界定线性化算子 f''(n)−Ĉ₂(k) 的常数。
**验证**：`diag_stab.py`——修复 C3 后，能量**单调下降**（dF<0），dt=1e-2 与 1e-1 结果一致（能量稳定），收敛成六角晶（hex6≈0.97）。runner 已切到 `relax_stabilized`。

## F4 · 平衡晶振幅远大于单模估计（待标定）
单模 landscape `F(A)` 预测平衡 A*≈0.1–0.6（`diag_landscape.py`），但全场弛豫得 A_s≈3.8——真实平衡晶含显著高次谐波/尖峰，单模低估。即使 R=R_ref 也形成稳健六角晶（非 landscape 暗示的浅晶）。
**✅ 已标定（任务 #6, calib_anchor.py）**：高斯峰 R_ref = 2.0×curvature-matched peak height ≈ 1.92 复现锚点平衡晶格 a*=1.865 + 6-fold（α_ref=0.816）。零应力晶格精化（箱体量化）留 B-II（#9）。

## F5 · 可行域/相图扫描 ✅（B-0 收尾）
HPC 全分辨率扫 (r₀,R) 15×15=225 点（ref α/ψ̄）：**100% 可行**（225/225 成六角晶，hex6∈[0.96,0.99]，A_s∈[3.75,5.40]，0 unhealthy）→ Ω_valid = 整个 Sobol box，Saltelli 无浪费样本。Fig.1=`outputs/fig1_phase_diagram_full.png`。
**分辨率发现**：本地 pilot（14 pts/cell）高-R 行 'invalid' 是**分辨率假象**——尖峰欠解析触发 `|n|<10` 健康门；全分辨率（20 pts/cell）后全部可行。→ 高-R 子区在 B-II 测弹性时需做分辨率收敛（与 #9 零应力晶格一起）。
**注**：当前 (r₀,R)@ref-α/ψ̄ 全为固相，未跨熔化边界；若论文 Fig.1 想显示固/液边界，可加宽 ψ̄（向液相）或降 R 重扫一片（可选）。

## 环境
- HPC `~/routeb_env`：SALib 1.4.8 + numpy 1.26.4（SALib≥1.5 要 numpy≥2，与 base 冲突，故 pin <1.5）。
- 本地 smoke/dev：`/opt/homebrew/anaconda3/bin/python3`（numpy 1.26.4，与 HPC base 一致）。
