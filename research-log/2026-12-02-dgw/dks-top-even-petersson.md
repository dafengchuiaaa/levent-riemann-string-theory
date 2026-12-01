# DGW 整数偶谱顶层：从 DKS 特解直接取尖形式系数

设 $m,b\ge2$ 为整数，$s=m+b-2$。模函数 $F$、DKS 特解 $\widecheck F$ 和 $H_f^+$ 均取 DKS I、II 的归一化。$f\in S_{2s}(\mathrm{SL}_2(\mathbb Z))$ 遍历首项为一的 Hecke 本征基。用通常的 Petersson 内积，双曲测度为 $dx\,dh/h^2$，其中 $\tau=x+ih$。写 $\Lambda_f(z)=(2\pi)^{-z}\Gamma(z)L(f,z)$。

**命题。** 在 $F=\widecheck F+\sum_f\lambda_f H_f^+$ 中，
$$
\boxed{\displaystyle
 \lambda_f=
 \frac{(-1)^b\,2^{3-2s}(2s-2)!}
 {s!(m-1)(b-1)\Gamma(2m-2)\Gamma(2b-2)}
 \frac{\Lambda_f(2b-2)\Lambda_f(2s+1)}{\langle f,f\rangle}.}
 \tag{1}
$$
若尖形式空间为零，和为空。交换两腿时，函数方程同时改变临界值和相应符号，给出同一系数。这正是 DGW 猜想 1 在 $s_1+s_2=s+2$ 的一档。以下使用 DKS 对其参考特解给出的高阶微分方程，配对和展开只涉及深度一 Eisenstein 级数。[DKS I，§§4.2–4.5](https://arxiv.org/abs/2109.05017) · [DKS II，§2.2](https://arxiv.org/abs/2109.05018) · [DGW，§4.1](https://arxiv.org/html/2501.03996v2#S4.SS1)

## 1. 将补全系数化成普通 Petersson 配对

取 $R_k=2i\partial_\tau+k/h$，上标 $R^j$ 表示从权零起逐次升权至 $2j$，$R^0=1$。令 $\nabla=2ih^2\partial_\tau$，则 $\nabla^j=h^{2j}R^j$ 在权零输入上成立。DKS I 在 §4 的 Cauchy–Riemann 方程中固定 $\widecheck F$ 的齐次项为零，因而
$$
 R^s\widecheck F=\sum_{i=1}^{s-1}c_i (R^i E_m)(R^{s-i}E_b). \tag{2}
$$
系数延拓为 $c_0=c_s=0$ 后，DKS 的两个端点条件和内部递推可合写为
$$
 (m-1-i)(m+i)c_{i+1}
 +(i-m+2)(b+s-1-i)c_i=\binom{s-1}{i}
 \qquad(0\le i\le s-1). \tag{3}
$$
这里第二因子的分解用了 $s=m+b-2$。DKS II 对齐次积分的显式微分给
$R^s H_f^+=(-1)^s2^{2s-1}\pi^s f$。

若 $U$ 是权 $k$、至多多项式增长的光滑模形式，$f$ 是权 $k+2$ 的全纯尖形式，则 $\langle R_kU,f\rangle=0$。事实上，连同测度高度幂的被积式为 $2i\,\partial_\tau(h^k U\bar f)\,dx\,dh$。在截断基本域上分部积分，配对边由模性抵消，上边由 $f$ 的指数衰减消失。本例中的有限阶导数在尖点至多多项式增长，由 DKS 的尖点展开得到。于是 $\langle R^s F,f\rangle=0$。另一方面，对总权 $2s-2$ 的两个因子使用升权的乘积法则，可得
$$
 I_i=\big\langle(R^iE_m)(R^{s-i}E_b),f\big\rangle,\qquad I_{i+1}=-I_i.
$$
左边的模不变原函数用的是 $F$，右边 (2) 用的是固定的 $\widecheck F$；没有对非模不变的 $\widecheck F$ 作分部积分。设 $S=\sum_{i=1}^{s-1}(-1)^ic_i,\ j=m-2$，则
$$
 \lambda_f=-\frac{(-1)^{s+j}2^{1-2s}}{\pi^s}
 \frac{S I_j}{\langle f,f\rangle}. \tag{4}
$$

## 2. 一个可展开的双线性积分

取 $j=m-2$ 的好处是另一条腿恰好升到 $s-j=b$。DKS I 的 Eisenstein 微分公式给
$$
 R^bE_b=\frac{\Gamma(2b)}{\pi^b\Gamma(b)}G_{2b},\qquad
 G_{2b}=2\zeta(2b)+
 \frac{2(2\pi i)^{2b}}{\Gamma(2b)}
 \sum_{n\ge1}\sigma_{2b-1}(n)e^{2\pi i n\tau}.
$$
先把第一条腿替换为 $E_u$，保持 $j,b,s$ 固定。按
$E_u=2\zeta(2u)\pi^{-u}\sum_{\Gamma_\infty\backslash\Gamma}\Im(\gamma\tau)^u$
展开，$R^j$ 将种子改为 $(u)_j h^{u-j}$，其中 $(u)_j=\Gamma(u+j)/\Gamma(u)$，且保留通常的权 $2j$ 变换因子。在 $\Re u$ 足够大时展开到条带：$x$ 积分将 $G_{2b}$ 与 $\bar f$ 的同频系数相配，常数项消失。设 $z=u-j+2s-1$，高度积分为 $\Gamma(z)/(4\pi n)^z$。因此
$$
 I_j(u)=\frac{2\zeta(2u)(u)_j}{\pi^u}
 \frac{\Gamma(2b)}{\pi^b\Gamma(b)}
 \frac{2(2\pi i)^{2b}}{\Gamma(2b)}
 \frac{\Gamma(z)}{(4\pi)^z}
 \frac{L(f,z)L(f,z-2b+1)}{\zeta(2u)} .
$$
最后的因子由 Hecke 关系直接给出。具体地，在素数 $p$，令 $X=p^{-z}$、$t=p^{2b-1}$、$D(X)=1-a_f(p)X+p^{2s-1}X^2$。局部 Dirichlet 级数是
$[t/D(tX)-1/D(X)]/(t-1)=(1-p^{2s-1}tX^2)/(D(X)D(tX))$；
其中 $2z-(2s-1)-(2b-1)=2u$。这解释了分母与 Eisenstein 种子里的 zeta 因子精确相消。展开和逐项 Mellin 积分先在绝对收敛半平面完成。左侧在 $\Re u>1$ 全纯：基本域内 $R^jE_u$ 的紧参数集多项式增长由 $\bar f$ 的尖点衰减控制。右侧化简后可延拓到 $u=m$，故无须在临界点对 Dirichlet 级数逐项积分。

现在 $z=2s+1,\ z-2b+1=2m-2$。以完成 $L$ 值表示并消去 Gamma 因子，得到
$$
 I_{m-2}
 =\frac{8(-1)^b\pi^s}{(m-1)!(b-1)!}
 \Lambda_f(2m-2)\Lambda_f(2s+1). \tag{5}
$$

## 3. DKS 系数递推的交错和

还需从 (3) 求一个有符号标量。结果为
$$
 S=(-1)^{m+1}\frac{(m-2)!(b-2)!}{2\,s!}
       \binom{2s-2}{2m-3}. \tag{6}
$$

**证明。** 置 $t=i-m+1,\ c_i=\binom{2s}{m+i-1}d_i$。约去二项式因子后，(3) 化成
$$
 (t+1)d_i-t d_{i+1}=H(i),\qquad
 H(i)=\frac{(s-1)!}{(2s)!}(i+1)_{m-1}(s-i)_{b-1}. \tag{7}
$$
$H$ 为 $s$ 次多项式，且 $H(m-1)=H(m-2)$。考虑多项式算子 $Dg=g(t)-t[g(t+1)-g(t)]$。在上升阶乘基 $(t)_k$ 中它的特征值是 $1-k$；一次基项的系数恰为 $g(0)-g(-1)$。故 (7) 有次数至多 $s$ 的多项式解，任意两解之差为 $t$ 的倍数。所有解的最高次系数为
$$
 L=\frac{(-1)^b(s-1)!}{(s-1)(2s)!}.
$$

取左解 $d_L$ 满足 $d_L(0)=0$，右解 $d_R$ 满足 $d_R(s)=0$，此处自变量写作 $i$。实际递推在 $i\le m-1$ 取左解，在 $i\ge m-1$ 取右解；两解在 $t=0$ 处相等。由于 $H$ 的整数零点，向外递推给出 $d_L(i)=0$ 对 $1-m\le i\le0$ 成立，$d_R(i)=0$ 对 $s\le i\le s+b-1$ 成立。写
$d_R-d_L=\kappa(i-m+1)$。

为求 $\kappa$，改用 $a=m+i-1$，并置 $z_0=2m-2,\ r=m+s-1,\ N=b-2$。$d_L$ 在 $a=0,\ldots,m-1$ 处为零，在 $a=r,\ldots,r+N=2s-1$ 处等于 $-\kappa(a-z_0)$。这 $s+1$ 个节点确定其最高次系数 $L=-\kappa T$，Lagrange 插值给
$$
 T=\sum_{k=0}^{N}
 \frac{(-1)^{N-k}(r+k-z_0)}
 {k!(N-k)!(r+k)_{\underline m}},
 \qquad (a)_{\underline m}=a(a-1)\cdots(a-m+1).
$$
用 $1/(a)_{\underline m}=\int_0^1 x^{a-m}(1-x)^{m-1}dx/(m-1)!$。对 $k$ 求和使用 $(x-1)^N$ 及其导数，得到
$$
 T=\frac{(-1)^N}{(m-1)!N!}
 \big[(b-1)\mathrm B(s,s)-N\mathrm B(s+1,s-1)\big]
 =\frac{(-1)^N(s-1)!^2}{(2s-1)!(s-1)(m-2)!(b-2)!}.
$$
故 $\kappa=-(m-2)!(b-2)!/(2\,s!)$。最后将 $S$ 的求和扩到 $a=0,\ldots,2s$，新添项都为零。左多项式 $d_L$ 的贡献是其 $2s$ 阶差分，为零。剩下 $\kappa(a-z_0)$ 在 $a>z_0$ 的贡献。由 Pascal 公式，
$\sum_{a>z_0}(-1)^a\binom{2s}{a}(a-z_0)=(-1)^{z_0+1}\binom{2s-2}{z_0-1}$。
再乘 $(-1)^{m-1}\kappa$ 即得 (6)，包括 $m=2$ 或 $b=2$ 的端点。

## 4. 合并

将 (5) 代入 (4)，因 $s=m+b-2$，在 $\Lambda_f(2m-2)$ 的写法中得到系数 $-2^{4-2s}S/[(m-1)!(b-1)!]$。再用 (6) 及 $\Lambda_f(2m-2)=(-1)^s\Lambda_f(2b-2)$，即得 (1)。非临界因子 $\Lambda_f(2s+1)$ 来自展开后的单次 Mellin 积分；选择 DKS 特解所带来的有符号有理数来自 (3) 的交错和。证明逐个本征形式成立，不取决于尖形式空间的维数。

本稿为新推导，未做数值验证或独立复审。结论限于整数偶谱顶层。
