# 研究状态

截至 2026-12-02。证明稿、外部复审、算例核验、待证明及撤回按各自范围登记。

## 2026-12-02 阶段进展

本次归档包含解析推导稿与最终收口补全（详见[2026-12-02 专题索引](research-log/2026-12-02-dgw/README.md)）。

### 常规半整数偶源 SMF（全谱 $w\ge 1$ 闭合）

- [非零频率 Jacobi 首项与截断周期核](research-log/2026-12-02-dgw/dgw-three-analytic-results.md)、[有理双 Bessel 特解与普通零频腿有限反演](research-log/2026-12-02-dgw/dgw-half-even-rational-bessel-construction.md)及[同号首项复核](research-log/2026-12-02-dgw/dgw-same-sign-trace-review.md)建立非零频率块的有理表示与 Jacobi 迹。
- [零频腿 FKR 边界项与一致尾界](research-log/2026-12-02-dgw/dgw-half-even-zero-leg-leading-term.md)完成普通支与 $b=1/2$ 对数支零频腿的 FKR 边界项匹配及固定非零总频率的一致尾界。
- [对数端点完整零模与全局解（$w\ge 3$）](research-log/2026-12-02-dgw/dgw-log-endpoint-zero-mode-global-solution.md)给出 $b=1/2,\ w\ge 3$ 的完整零模与热半群全局解。
- [全谱闭合与 FKR–DGW (1.7) 桥接](research-log/2026-12-02-dgw/dgw-half-even-closure.md)通过 Kronecker 极限族将全局存在唯一性与完整零模推广至全部许可半整数偶源（$w\ge 1$，含 $w=2$ 与双对数腿 $w=1$），补全从 FKR $\tilde a(N)$ 到 DGW (1.7) $\lambda_f$ 的显式换算及逐模唯一性，并附 5 组独立数值交叉检验记录。

### 整数偶谱与方法迁移

- 整数偶谱有一条从 DKS 特解直接作 Petersson 投影的[全参数推导](research-log/2026-12-02-dgw/dks-integer-even-petersson.md)，包括[顶谱](research-log/2026-12-02-dgw/dks-top-even-petersson.md)。
- [格点核构造](research-log/2026-12-02-dgw/dgw-integer-even-lattice-kernel.md)给出整数偶谱消去空间的基及权 10 算例。[水平格点的独立算法](research-log/2026-12-02-dgw/dgw-three-analytic-results.md)也导出权 8 的单 Eisenstein 修正为正号，与 DGW v2 (4.47) 的印刷符号相反。
- 方法迁移记录包括[权 12 的 Rallis 测试](research-log/2026-12-02-dgw/rallis-dgw-6-4-4.md)及[精简版 seesaw 源码对照](research-log/2026-12-02-dgw/rh-tools-dgw-period-kernel.md)。

## DGW 原猜想与基准算例

| 状态 | 命题 | 证据或缺口 |
|---|---|---|
| 全谱证明稿已修订 | DGW (4.13) 全部整数偶谱的补全系数及完整余循环，即猜想 1 的整数指标部分 | [证明](general-conjecture/proof.md)补明固定权重延拓、混合尾有限部、两种零腿及权 4。FKL v1 迹项取订正符号。较早版本的网页复审及覆盖范围见[审计记录](research-log/2026-11-25-even-audit.md) |
| 已推导 | DGW 猜想 2 中整数二圈 MGF 的每个全纯尖形式系数为零 | 由整数偶谱公式逐项接到 DGW 的 Manin 周期关系。保留 $s=1$ 的常数例外。另从周期积分解析导出 (4.64) 的特殊和。[消去命题及特殊和](general-conjecture/integer-manin.md) |
| 已核对 | FKL 定理 B 的参数区间覆盖 DGW 式 (4.13) | 用 $d=s-s_1-s_2$ 与 $r_i=2s_i-1$ 换元 |
| 已核验 | $(s;s_1,s_2)=(6;4,4)$ 对应 $k=12$、$(r_1,r_2,d)=(7,7,-2)$ | 核对 FKL 定理 B 的参数、适用范围及两个 $L$ 值的自变量 |
| 已核验 | 该例的两个 Jacobi 多项式及分段卷积核 | 按二项式定义展开，与 FKL 式 (32)、(36)–(37) 的核对照 |
| 已推导 | 权重 12 的 FKL 卷积尖点项与 DGW 齐次项的有符号系数比是 $-540$ | 在共同周期归一化下分别是 $-21/512$ 和 $7/92160$。用 Petersson 迹公式与 Mellin 移线订正 FKL 预印本 v1 的正号 |
| 已核验 | DKS 的周期比形式与 DGW 的 Petersson 内积形式给出同一个权重 12 特例系数 | DKS (2.42)、(3.11) 和 DGW 期刊版 (4.19)、(4.22) 逐步换算 |
| 已核验 | DKS 的 $M_{01}$ 等于两倍指标次序为 $(1,0)$ 的原始二重模值 | 在 $i$ 展开正则化迭代积分，数值复核与式 (3.9) 一致 |
| 已推导 | 从 FKL 正则化卷积导出 $\widecheck F^{+(6)}_{4,4}$ 的完整 $S$-余循环 | 在小高度配对正正、正零、混合符号频率，确定全部齐次 Fourier 模，再计算尖点形式的周期积分 |
| 已推导 | 非对角 $(6;5,3)$ 与权重 18 的 $(9;7,6)$ 的完整补全和 $S$-余循环 | 前者复现 DKS 的 $-5/11056$ 周期比系数。后者直接得到与 DGW 猜想相同的 Petersson 归一化系数 |

原猜想的后续核验点是对照 FKL 与 DKS，确认混合、正正和正零三个 Fourier 块在全谱上合成同一归一化下的有符号边界迹。

## 莱文特–Claude 方法迁移

| 状态 | 命题 | 证据或缺口 |
|---|---|---|
| 已测试，直接代入不成立 | Alpöge–Claude 的 Rallis 核内积引理能否计算 DGW $(6;4,4)$ 的齐次补全 | [权重 12 迁移测试](method-transfer/rallis-dgw-6-4-4.md)。正定、稳定秩和尖性条件失败。DKS 有符号边界迹仍由 FKL–DKS 基线计算。 |
| 推测 | 其他 Levent–Riemann 引理可用于一般指标 | 尚无已核实的迁移。待有适用分裂格、非尖输入和所需边界泛函的具体引理，再作比对。 |

## DGW §5.1 奇谱扩展

| 状态 | 命题 | 证据或缺口 |
|---|---|---|
| 初稿已由网页 Gemini 独立复审，已处理意见 | 奇谱的齐次补全及完整 $S$ 余循环，含顶谱、底谱和权重 4 | [奇谱证明](general-conjecture/odd-proof.md)。对提交 a6e24c6 的复审未指出改变结论的漏洞。修订明确了 FKL 归一化、底谱零模的归属及权重 4 的相反号配对。[复审记录](research-log/2026-11-25-odd-spectrum.md) |
| 精确因子已复核，数值结果经独立复算 | 权重 24 奇底谱 $F^{-(12)}_{2,13}$ 的两个尖形式系数、一个 Eisenstein 修正及完整余循环 | [权重 24 底谱算例](general-conjecture/weight-24-odd-bottom.md)。原计算用 DKS 积分三点反解，保留第四点检验。网页 Gemini 独立复算精确因子、尖形式数据及四点周期值。未给出严格截断误差界 |
| 固定参数全模证明经网页 Neon 独立复审，已补充边界论证 | DGW §5.1 半整数奇源 $(6;3/2,5/2)$ 的 $H^-_{\Delta_{12}}$ 系数 | [首模基准](general-conjecture/half-odd-benchmark.md)固定特解后得到 $-8\Lambda(5)\Lambda(9)/(\pi\langle\Delta,\Delta\rangle)$。[全模证明及复审记录](general-conjecture/half-odd-positive.md)核对任意正频率比的割线恒等式及 $n=1,2,3,4$ 四模。 |
| 初稿经网页 Neon 独立复审，已补充表述 | $s\ge3$、$s\equiv m+b\bmod2$ 的一般半整数奇源全模补全 | [频率延拓与系数公式](general-conjecture/half-odd-general.md)。复审基线为 c7805b6。在 $m+b\le s$ 得到两个奇临界值。在非绝对收敛边界按总模延拓定义参考解 |
| 初稿经网页 Neon 独立复审，已补充表述 | 带行列式插入的四维奇 theta 提升中，每个 $H_f^-$ 的总系数均为零 | [提升积分与消去证明](general-conjecture/half-odd-theta.md)。复审基线为 c7805b6。边界给出反对称源的实际系数，Manin 三角形给出消去。权 16 的两个非零单项提供显例 |
| 新推导，待独立复审 | 临界带内 $m,b\ge3/2$ 的半整数奇源组合逐尖形式消去，当且仅当其系数向量在行列式 theta 提升生成的空间内 | [消去空间的显式基和维数](general-conjecture/half-odd-span.md)。固定命题 1 的参考特解。与具体物理振幅的匹配待做 |
| 证明稿，待独立复审 | 半整数奇谱在带外第一档 $w=s+2$ 的消去空间及端点方向的格点积分 | [推导与格点积分](general-conjecture/half-odd-first-exterior.md)。稿件给出一维商及 Bernoulli 权重的积分实现。几何选权与具体物理来源待定。 |

## 撤回

| 状态 | 命题 | 证据或缺口 |
|---|---|---|
| 撤回 | 从半整数指标 Bessel 推导直接移用到整数指标的论证 | 撤回范围和理由见专页 |

[一般证明](general-conjecture/proof.md) · [权重 12 对角证明](weight-12/s-cocycle-proof.md) · [权重 12 非对角证明](weight-12/off-diagonal-5-3.md) · [权重 18 证明](weight-18/README.md) · [撤回记录](corrections/README.md)
