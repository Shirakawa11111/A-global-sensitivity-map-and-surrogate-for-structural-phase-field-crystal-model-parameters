# Route B · 新颖性与竞品定位（2026-06-04，本会话联网核实）

## 结论（中-高置信）
**核心贡献 = 首个对 PFC/XPFC 模型参数做全局方差型（Sobol）敏感性分析 → 力学/弹性/晶界响应电池 + 开源 GP 代理（敏感性矩阵 + 反向标定）**。多轮检索**未发现 PFC 专门的 Sobol/代理敏感性先例** → 看起来新颖。
**方法风险低**：SA+代理 在相邻材料模型已成熟（晶体塑性、相场微结构），故审稿人不会质疑方法本身；**新意在于把它用到 PFC 参数空间**（"哪个旋钮控哪个性能"的系统映射），这是空白。

## 锚点文献（已联网核实，可放参考文献）
- **Elder & Grant, PRE 70, 051605 (2004)** ✓ —— 介观 PFC 弹塑性奠基（"Modeling elastic and plastic deformations…"）。
- **Greenwood, Rottler, Provatas, PRE 83, 031601 (2011)** ✓ —— XPFC 结构参数化（控制晶体结构 + 温度/表面能参数）。
- **Wang, Huang, Liu, PRB 97, 144112 (2018)** ✓ DOI 10.1103/PhysRevB.97.144112 —— PFC 弹性常数测量框架（含内应力修正）。**用户原引用正确**（之前 sub-agent "可能是 PRE" 的提醒是误报）。
- **Ainsworth & Mao, PRB 100, 104101 (2019)** ✓ —— PFC 弹性常数随温度/密度的解析依赖。【2026-06-06 更正：此前误记为 "Adland et al."，投稿核实确认作者为 Mark Ainsworth & Zhiping Mao（Brown U.），DOI 10.1103/PhysRevB.100.104101，标题 "Phase field crystal based prediction of temperature and density dependence of elastic constants through a structural phase transition"。】
- **Jaatinen et al., PRE 80, 031602 (2009)** —— EOF-PFC（bcc Fe）；高置信真实，DOI 待最终核对。
- **Saltelli et al. (2010), Comput. Phys. Commun.** —— Sobol/SALib（标准方法）。✓

## 竞品/相邻工作（定位用）
| 先前工作 | 做了什么 | Route B 的差异 |
|---|---|---|
| Elder-Grant 04 / Wang 18 / Adland 19 | PFC 弹性常数：解析式 / 测量框架 / T-密度依赖（**正向、分片**） | **全局数值 SA**，全参数同时 + 交互效应 + 缺陷/GB |
| GRP 11 / Jaatinen 09 | XPFC 参数化（**正向拟合**到某材料） | **逆向**：哪些参数控哪些响应 + 代理供标定 |
| PFC GB 能/迁移率（ScienceDirect ’25 等） | 固定参数下的 GB 能/迁移率（Read-Shockley） | γ_GB 对 **XPFC 参数** 的敏感性 |
| 晶体塑性 Bayesian 代理标定；相场微结构 ML 代理（npj 2020） | SA/代理用于**别的**模型 | 方法成熟（降风险），但**未用于 PFC 参数空间** ← 空白 |

## 目标期刊 framing（npj Computational Materials）
- **npj 确实发相场 + 代理方法学论文**（npj 2020 的 ML-surrogate 相场微结构论文为先例）→ 期刊合适。
- **卖点**：首个系统的"参数→性能敏感性地图 + 可复用开源代理"，把此前靠试错的 PFC 标定变成有方向的优化（方法学贡献 + 可复用 artifact + **可靠域映射**）。
- **无量纲/介观定位**：诚实处理——价值在方法学 + 对 Route C 标定的前置，而非"预测真实材料绝对性能"。

## 红线/审稿弹药（预判）
1. "为何不对标真实材料绝对单位？" → 无量纲定位；绝对标定是 Route C。
2. "介观 SC-CH、缺陷 premelt？" → 这正是诚实的**可靠域**结论（完美晶体弹性稳健；高角 GB premelt、低角可测）。
3. "PFC 全局 SA 真的新？" → 强调**系统矩阵 + 交互 + 代理**（vs 此前解析/分片正向工作）；引相邻领域的 SA+代理证明方法可靠。
4. "只 4 参（r₀,R,α,ψ̄）？" → 说明 M 解析剔除、λ 方法旋钮固定；X(三体) 可作扩展。

## 建议
新颖性站得住，无量纲叙事按上面打硬即可。投稿前最终再 DOI 核对 Jaatinen 09，并扫一遍 2024–2026 最新 PFC 文献（本检索覆盖到一些 2025/2026 条目，未见冲突）。
