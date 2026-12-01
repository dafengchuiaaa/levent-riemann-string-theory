# 显式 seesaw 引理的适用范围与 DGW 整数偶谱的跨层消去

取一级模群、DKS 原特解和齐次项的归一化。本文从现有整数偶谱系数公式推导固定谱参数下的全部线性消去条件。这里的核指**形式源项系数向量**的核，两条腿交换计为同一个坐标。所得判据并不要求给系数向量构造格点实现。

## 精简版 RH 源码提供了什么

下载版本为 leanprover-community/riemann-hypothesis 的提交 dd5f17447c4242f6680373f75c96392d507ca6ff。此版将一个与本题直接相关的结构单独写成了定理。取两个厄米空间上的共轭尖核类型、一族符合无穷权与有限特征条件的 Weil 数据，以及给出实处对应的 Fock 多项式 \(P\)。对另一多项式 \(Q\)，定理给出一个 \(\kappa\in\mathbb C\)，使由 \(Q\) 定义的提升的 Petersson 配对等于由 \(P\) 定义的转置提升的配对乘以 \(\kappa\)。量词在有限模数、测试函数和形式之前，故同一个 \(\kappa\) 可用于所有这些输入。源码用存在量词给出 \(\kappa\)，并无非零条件或其在 DKS 归一化下的值。[适用假设，第 139–150 行](https://github.com/leanprover-community/riemann-hypothesis/blob/dd5f17447c4242f6680373f75c96392d507ca6ff/src/Lib/Weil/Seesaw.lean#L139-L150) · [配对定理，第 389–397 行](https://github.com/leanprover-community/riemann-hypothesis/blob/dd5f17447c4242f6680373f75c96392d507ca6ff/src/Lib/Weil/Seesaw.lean#L389-L397)

这比原先试用的正定 Rallis 范数恒等式更接近本题，因为它保留两个不同向量的线性配对。不过，将 \(E(4)\) 放入要求尖性的自守槽时，其常数项首项 \(2\zeta(8)y^4/\pi^4\) 已经违反条件。将整个 \(\widecheck F\) 放入自守槽时，还缺少模不变性。把 Eisenstein 因子移到允许适度增长的权函数中，是另一个可精确判断的代入方式。此时 \(\texttt{seesaw_periods}\) 需要两套提升的加权核逐点匹配、匹配多项式张成多项式空间，并且第一侧所有实平移的周期和已落在指定直线内。尤其取目标向量 \(c=0\) 时，第一侧的消去已经是匹配条件的一部分。DGW 的单个 Manin 三角形恒等式给出一条积分关系，尚未提供这些逐点和全平移条件。故这条定理能**传递**已实现的消去，目前不能独立导出权 12 的符号和常数，也不能替代格点实现。[匹配定义和迁移定理](https://github.com/leanprover-community/riemann-hypothesis/blob/dd5f17447c4242f6680373f75c96392d507ca6ff/src/Lib/Weil/Seesaw.lean#L687-L739) · [原先的权 12 输入比对](rallis-dgw-6-4-4.md)

## 固定 \(s\) 时的全部层

令 \(s\ge2,\ p\ge1,\ w=s+2p\)，把无序两腿写为 \(b=p+q,\ m=p+s-q\)，其中 \(1\le q\le\lfloor s/2\rfloor\)。记 \(M_p(f,q)\) 为该 GES 对归一化 Hecke 本征形式 \(f\in S_{2s}\) 的补全系数。将 \(A=2q,\ B=2s-2q,\ Z=2s+2p-1\) 代入整数偶谱系数公式，得到
\[
 M_p(f,q)=
 \frac{2^{3-2s}(p-1)!(2s-2)!}{(s+p-1)!}
 \frac{\Lambda_f(Z)}{\langle f,f\rangle}
 D_p(q)\,\Lambda_f(2q),
\quad
 D_p(q)=\frac{(-1)^{q+1}(q-1)!(s-q-1)!}
 {(p+q-1)!(p+s-q-1)!(2q-1)!(2s-2q-1)!}.
\]
于是每个源项向量 \(a\) 同时消去所有 \(H_f^+\) 的充要条件是
\[
 \sum_{q=1}^{\lfloor s/2\rfloor} a_q D_p(q)\Lambda_f(2q)=0
 \quad\text{对所有 } f\in S_{2s}.
\]
非临界值 \(Z\ge2s+1\) 在本征形式 Euler 乘积的绝对收敛非零区内，故行因子可除。移除行因子后，表达式对任意尖形式线性，故从 Hecke 基可延伸到整个空间。此前的展开积分中 \(\zeta(2u)\) 已与 Eisenstein 种子抵消，此步所需的非零性也来自尖形式自身在远右侧的 Euler 乘积。RH 工具库的 Dirichlet 特征无零定理不参与这两步。[整数偶谱系数公式及展开积分](dks-integer-even-petersson.md) · [RH 工具库的 L 函数对象](https://github.com/leanprover-community/riemann-hypothesis/blob/dd5f17447c4242f6680373f75c96392d507ca6ff/src/Statements.lean)

**核的维数。** 上式在复数上的秩为 \(\dim S_{2s}\)，故核维数为 \(\lfloor s/2\rfloor-\dim S_{2s}\)。事实上，若一个尖形式的这些 \(\Lambda_f(2q)\) 都为零，函数方程 \(\Lambda_f(t)=(-1)^s\Lambda_f(2s-t)\) 补齐上半的全部偶临界值。奇周期多项式中的系数是这些偶临界值的非零二项式与相位倍数，由奇周期多项式映射的单射性，该形式为零。各 \(D_p(q)\) 均非零，秩结论随即成立。[奇周期多项式同构](https://www.imar.ro/~purice/Inst/2013/APopa/periods.pdf#page=5)

**跨层递推。** 设 \(K_p=\ker M_p\)。直接约去阶乘有
\[
 \boxed{\quad K_{p+1}
 =\operatorname{diag}_{q}\!\big((p+q)(p+s-q)\big)\,K_p .\quad}
\]
因为 \(D_{p+1}(q)=D_p(q)/[(p+q)(p+s-q)]\)，等号两侧的周期条件逐项相同，逆对角变换也存在。由此，已知一层的全部关系即可生成固定 \(s\) 的每一层。这个结论只使用整数偶谱系数公式。

**权 12。** 取 \(s=6\)。DGW (4.47) 在 \(p=1\) 给出 \((3,5),(4,4)\) 两坐标的关系 \(112:75\)，\((2,6)\) 的系数为零。进入 \(p=2\) 后，这两个系数分别乘 \(3\cdot5\) 与 \(4\cdot4\)，得 \(1680:1200=7:5\)。所以在 \(w=10\) 时，
\[
 7\,\mathcal E(6;4,6)+5\,\mathcal E(6;5,5)
\]
的 \(H_{\Delta_{12}}^+\) 系数精确消去。这里的 \(7:5\) 是相对于各自 DKS 特解的齐次项消去关系。这个推导没有为组合给出新的格点积分。[DGW §4.3](https://arxiv.org/html/2501.03996v2#S4.SS3) · [起始关系的 Manin 周期推导](../../general-conjecture/integer-manin.md)

本文为基于现有系数稿的推论。本轮按约定只读源码和推导，未编译 Lean、做数值复算或独立复审。
