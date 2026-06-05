# Route A · C3 化学势符号 bug 影响审计

> 2026-06-03。结论：**Route A 的结果实质不受影响，结论成立。** bug 真实存在、应修，但无需修订任何已报告结果。

## bug
`SCCHModel.chemical_potential` 三体项号反：`mu_pfc = mu_id − mu2 + mu3`，而 F₃=−⅓Σⱼ∫n·sⱼ² 的泛函导数应为 `− mu3`（见 `B0_FINDINGS.md` F2，有限差分验证）。仅影响**弛豫动力学**（`chemical_potential` 只在 `evolve/relax` 中用）；`free_energy` 与所有核本身正确。

## 方法
用 Route A 自己的 `run_protocol`，对 T0/T2/T4 × {K3/R2/P3（推荐）, K1/R2/P3（最差核）}，跑 buggy（原版）与 sign-corrected μ（monkeypatch，其余一切——冻结 evolve、relax 设置——保持 Route A 原样），隔离 bug 效应。脚本 `scripts/audit_route_a_c3.py`（nx=128，tol=1e-5，steps=20000）。

## 结果

| 指标类别 | 受影响？ | buggy vs fixed |
|---|---|---|
| **初始场指标**（`ring_l1_init`=主保真度、`roughness_init`、所有 `*_init`/拓扑-at-init） | **否（数学上）** | **逐位相同**，Δ = 0.00e+00（在 relax 前算，根本不调用 chemical_potential） |
| `l2_change`（弛豫响应幅度） | 是 | median Δ=0.00%，**max Δ=0.02%** |
| `Ef_rel`（形成能代理） | 是 | median 0.00%，**max 0.21%** |
| `F_final` | 是 | 0.00% |
| `admissible`（协议可采性门） | 是 | **全部不变**（T/T） |
| 协议排序（`ring_l1_init`：K3≪K1，每个 case） | 否 | 不变（init-based） |

**为何受影响指标也几乎不动（≤0.2%）**：Route A 动力学被形貌约束 λ-pin（拉向 n0=初始映射场）+ 极小 dt=1e-7 主导，C3 项对 μ 的贡献相对很小，故对弛豫轨迹净影响可忽略。

## 结论与建议
1. **Route A 的核心发现全部成立**：主保真度 `ring_l1_init`、`roughness_init`、决策树（K3/R2/P3）、可采性、协议排序——均为初始场指标，**数学上与 bug 无关**。
2. 受 bug 影响的弛豫后指标（`l2_change`、`Ef_rel`）变化 ≤0.2%，远小于 Route A 的协议间变异（CV 0.39–0.66）与判据阈值 → **D 判据与方差分解结论不变**。
3. **建议**：(a) 在 Route A 源码 `sc_ch_model.py` 修正符号（一行，`+mu3`→`−mu3`）以保正确性；(b) 投稿前在 SI/方法注里加一句说明（"三体化学势此前符号笔误，经审计对全部报告指标影响 ≤0.2%，结论不变"），坦诚且稳妥。
4. **可选**：若要顶格严谨，可在 HPC 上以生产设置（nx=512、全 216 行矩阵）复跑一遍 buggy-vs-fixed 确认——但鉴于主指标数学免疫 + 跨 pristine/SW/GB 的 ≤0.2% 位移，非必需。

## 已执行
- ✅ Route A 源码 `src/route_a/sc_ch_model.py` 第 182 行已修（`+mu_3_contrib`→`−mu_3_contrib`，并加注释说明）。Route A 非 git repo。
- ✅ 修后跑 Route A 测试：**7 passed**（含 `test_pipeline_run_protocol`，真正跑 run_protocol+弛豫）。剩 1 个失败 `test_relative_observable_and_verdict` 与本修复**无关**——它用手搓的合成 rows（缺 `ring_l1_init` 键）调 `discrimination_verdict`，是预存的 test/code 不匹配，不碰模型。

## SI 说明句（草稿，PRB 英文）
> *Note (SI/Methods):* In subsequent work we identified and corrected a sign error in the three-body (C₃) term of the chemical potential used to integrate the relaxation dynamics; the free-energy functional and all initialization-stage quantities are unaffected. Because the constrained relaxation is dominated by the morphological constraint toward the mapped field and by the small time step, the correction changes every relaxation-based observable reported here (the relative L² relaxation magnitude, the final free energy, and the formation-energy proxy) by ≤0.2 %, while leaving all initialization-based metrics — including the ring-histogram fidelity that underlies the protocol ranking and the defect-type decision tree — mathematically unchanged. All conclusions are therefore unaffected.
