# DGW 猜想 1 的整数偶谱：从 DKS 高阶微分方程作 Petersson 投影

设 $m,b\ge2$，$w=m+b$，$1\le p\le\min(m,b)-1$，$s=w-2p$。这恰好是整数指标偶函数的全部许可谱。记
$$
 A=s+b-m=2b-2p,\qquad B=s+m-b=2m-2p,\qquad Z=w+s-1 .
$$
取 DKS 的参考特解 $\widecheck F$ 和 $H_f^+$，$f$ 为权 $2s$、首项为一的一级 Hecke 尖形式。用 $dx\,dh/h^2$ 的 Petersson 测度，$\tau=x+ih$，$\Lambda_f(z)=(2\pi)^{-z}\Gamma(z)L(f,z)$。

**命题。** 在 $F=\widecheck F+\sum_f\lambda_f H_f^+$ 中，逐个本征形式有
$$
\boxed{\displaystyle
\lambda_f=
(-1)^{b+p+1}2^{3-2s}
\frac{(p-1)!(2s-2)!(m-p-1)!(b-p-1)!}
{(s+p-1)!(m-1)!(b-1)!\,\Gamma(A)\Gamma(B)}
\frac{\Lambda_f(A)\Lambda_f(Z)}{\langle f,f\rangle}.} \tag{1}
$$
这是 DGW 猜想 1 的整数偶谱系数。$A$ 为偶临界点，$Z=2s+2p-1$ 在临界带外。$S_{2s}=0$ 时没有补全项。证明输入是 DKS 给其特解的高阶 Cauchy–Riemann 方程与齐次项归一化。解析部分只需展开一个深度一 Eisenstein 级数，有限组合部分由本文推导。沿用[顶谱稿](dks-top-even-petersson.md)的记号。[DKS I，§4](https://arxiv.org/abs/2109.05017) · [DKS II，§2.2](https://arxiv.org/abs/2109.05018) · [DGW，§4.1](https://arxiv.org/html/2501.03996v2#S4.SS1)

## 1. 所有谱层共用的投影

令 $R_k=2i\partial_\tau+k/h$，$R^i$ 代表从权零逐次升权。由 $\nabla^i=h^{2i}R^i$（作用于权零输入），DKS I 的特解方程给
$$
 R^s\widecheck F=\sum_{i=1}^{s-1} c_i(R^iE_m)(R^{s-i}E_b),\qquad
 c_0=c_s=0 ,
$$
$$
 (m-1-i)(m+i)c_{i+1}
 +(b-s+i)(b+s-1-i)c_i=\binom{s-1}{i}
 \quad(0\le i<s). \tag{2}
$$
端点是 DKS 的 $c_1=1/[m(m-1)]$ 及 $c_{s-1}=1/[b(b-1)]$。DKS II 的齐次积分满足 $R^sH_f^+=(-1)^s2^{2s-1}\pi^s f$。

对模不变解 $F$ 作最后一次升权时，与 $f$ 的配对为零：权 $k$ 输入 $U$ 的被积式 $(R_kU)\bar f h^k\,dx\,dh=2i\partial_\tau(h^kU\bar f)\,dx\,dh$，基本域的配对边相消，上边由尖点指数衰减消失。这里用到的 $F$ 与 Eisenstein 各有限阶导数在尖点至多多项式增长。对权 $2s-2$ 的两个因子的乘积作同样的分部积分，由 Leibniz 法则，各相邻配对互为相反数。因此令
$$
 S=\sum_{i=1}^{s-1}(-1)^ic_i,\qquad
 I_0=\langle E_m R^sE_b,f\rangle ,
$$
即有
$$
 \lambda_f=-(-1)^s 2^{1-2s}\pi^{-s} S I_0/\langle f,f\rangle. \tag{3}
$$
整个分部积分只作用于模对象，未假设 $\widecheck F$ 模不变。

## 2. 底谱也适用的 Rankin 积分

将 $E_m$ 变为 $E_u$，先取 $\Re u$ 足够大。它的 Poincaré 种子为 $2\zeta(2u)h^u/\pi^u$。将积分展开到条带后，尖形式使 $x$ 积分只选正频的同频乘积。对频率 $n>0$，$R_{2k}$ 在径向上为 $\partial_h-2\pi n+2k/h$。在高度积分中反向移动这 $s$ 次升权。第一次作用于 $h^{u+2s-2}e^{-2\pi nh}$ 的伴随中，两项 $2\pi n$ 抵消，所得因子为 $-u$，高度幂降一；依次给 $-(u+1),\ldots,-(u+s-1)$。于是
$$
 I_0(u)=\frac{2\zeta(2u)}{\pi^u}(-1)^s(u)_s
 \sum_{n\ge1}\overline{a_f(n)}
 \int_0^\infty h^{u+s-2}e^{-2\pi nh}(E_b)_n(h)\,dh ,
$$
$(x)_v$ 表示上升阶乘。这里 Hecke 系数为实。DKS 归一化下
$$
 (E_b)_n(h)=\frac4{\Gamma(b)}\sqrt h\, n^{b-1/2}
 \sigma_{1-2b}(n)K_{b-1/2}(2\pi nh).
$$
固定频率的下端点由充分大的 $\Re u$ 控制，上端点有指数衰减。用
$\int_0^\infty t^{a-1}e^{-t}K_\nu(t)\,dt=
\sqrt{\pi}\Gamma(a+\nu)\Gamma(a-\nu)/(2^a\Gamma(a+1/2))$，
取 $a=u+s-1/2,\ \nu=b-1/2$。所得 Dirichlet 级数是
$$
 \sum_{n\ge1}\frac{a_f(n)\sigma_{2b-1}(n)}{n^{z}}
 =\frac{L(f,z)L(f,z-2b+1)}{\zeta(2u)},
 \qquad z=u+s+b-1 .
$$
例如在素数 $P$ 处，设 $X=P^{-z},t=P^{2b-1},D(X)=1-a_f(P)X+P^{2s-1}X^2$，局部和为
$[t/D(tX)-1/D(X)]/(t-1)=(1-P^{2s-1}tX^2)/(D(X)D(tX))$。
这说明种子中的 zeta 因子完全抵消。在绝对收敛半平面合并 Mellin 矩和完成因子后，有
$$
 I_0(u)=
 \frac{8(-1)^s\pi^s}{\Gamma(u)\Gamma(b)}
 \Lambda_f(u+s+b-1)\Lambda_f(u+s-b).
$$
左侧在 $\Re u>1$ 全纯，因基本域上的紧参数集多项式界可由 $\bar f$ 的衰减控制。右边用完成 $L$ 函数延拓，故可以取 $u=m$。该做法允许 $s<b$，也不要求在临界点逐项取 Dirichlet 和。由 (3) 得
$$
 \lambda_f=
 -\frac{2^{4-2s}S}{(m-1)!(b-1)!}
 \frac{\Lambda_f(B)\Lambda_f(Z)}{\langle f,f\rangle}. \tag{4}
$$

## 3. 任意谱层的有限递推

置 $\ell=2p-1,\ N=s+w-2=2s+\ell-1$。要证
$$
 S=(-1)^{m+p}
 \frac{(p-1)!(m-p-1)!(b-p-1)!}{2(s+p-1)!}
 \binom{2s-2}{2m-2p-1}. \tag{5}
$$

令 $a=m+i-1,\ z_0=2m-2,\ t=a-z_0=i-m+1$，写 $c_i=\binom Na d_i$。(2) 约去公共因子变为
$$
 (\ell+t)d_i-t d_{i+1}=H(i),\qquad
 H(i)=\frac{(s-1)!}{N!}(i+1)_{m-1}(s-i)_{b-1}. \tag{6}
$$
在 $0\le a\le N$ 的有限格点上，对物理区间外的 $d_i$ 补零。$H$ 在 $1-m\le i<0$ 和 $s\le i\le s+b-2$ 为零，故 (6) 在延拓的区间内部仍成立。

多项式算子 $\ell-t\Delta$（$\Delta g(t)=g(t+1)-g(t)$）在上升阶乘基 $(t)_j$ 上的特征值为 $\ell-j$。$H$ 的第 $\ell$ 个基系数为零。事实上，它正比于
$\sum_{k=0}^{\ell}(-1)^k\binom{\ell}{k}H(m-1-k)$，
亦即下式中 $X^{m-1}Y^{b-1}$ 的系数乘常数：
$$
 (1+X)^{2m-2-\ell}(1+Y)^{2b-2-\ell}(X-Y)^\ell .
$$
两指数非负；按双次数 $(2m-2,2b-2)$ 同时反转两变量时，因 $\ell$ 为奇数，此多项式变号，中央系数遂为零。因此 (6) 有次数 $w-2$ 的多项式解，所有此类解相差 $(t)_\ell$ 的倍数，最高次系数均为
$L=(-1)^b(s-2)!/N!$。

取左解 $d_L$ 在 $a=0$ 为零，右解 $d_R$ 在 $a=N$ 为零。这两个归一化均合法，因为两端的 $(t)_\ell\ne0$。左端向右递推至 $t=0$，右端向左递推至 $t=1-\ell$，均给出实际 $d_i$。重叠处恰是 $(t)_\ell$ 的零点。故可在 $a>z_0$ 使用右解，其余点使用左解。左解在 $a=0,\ldots,m-1$ 为零，右解在 $a=r,\ldots,N$ 为零，其中 $r=m+s-1$。记 $d_R-d_L=\kappa(a-z_0)_\ell$。

在所有左零点及 $a=r,\ldots,N-1$ 插值，共 $w-1$ 点。左解在后一组点取 $-\kappa(a-z_0)_\ell$，其最高次系数即 $L=-\kappa T$，其中 $n=b-2$，
$$
 T=\sum_{k=0}^n
 \frac{(-1)^{n-k}(r+k-z_0)_\ell}{k!(n-k)!(r+k)_{\underline m}}.
$$
下划线表示下降阶乘。用 Beta 积分表示 $1/(r+k)_{\underline m}$；将 $(r+k-z_0)_\ell$ 按 $k_{\underline v}$ 展开，其系数是 $\binom\ell v(b-1)_{\underline{\ell-v}}$。由 $(x-1)^n$ 的各阶导数求和，得
$$
 T=\frac{(-1)^{b-2}{\rm B}(s,w-2)}{(m-1)!(b-2)!}\,Q,\qquad
 Q=\sum_{v=0}^{\ell}(-1)^v\binom{\ell}v
 (b-1)_{\underline{\ell-v}}(b-2)_{\underline v}
 \frac{(s)_v}{(w-3)_{\underline v}}. \tag{7}
$$
这里 $w-3\ge\ell$，分母均非零。下一节求得
$$
 Q=
 \frac{(-1)^{p-1}\ell!(m-1)!(b-2)!(s+p-2)!}
 {(p-1)!(m-p-1)!(b-p-1)!(s-1)(w-3)!}. \tag{8}
$$
因此
$\kappa=(-1)^p(p-1)!(m-p-1)!(b-p-1)!/[2\ell!(s+p-1)!]$。
对 $S$ 在 $a=0,\ldots,N$ 上求和，$d_L$ 的贡献是 $N$ 阶差分，因 $\deg d_L=w-2<N$ 而为零。余下
$$
 \sum_{a>z_0}(-1)^a\binom Na(a-z_0)_\ell
 =(-1)^{z_0+1}\ell!\binom{N-\ell-1}{z_0-\ell}.
$$
令 $j=N-a$，再用 $(1-X)^N(1-X)^{-\ell-1}$ 的 $N-z_0-1$ 次系数即可得此式。乘 $(-1)^{m-1}\kappa$ 给出 (5)。

## 4. 终止求和与端点

先令固定 $p$ 下的 $b,m$ 足够大。将 (7) 的和写作
$\sum_v(-1)^v\binom{\ell}v(b-1-v)(s-1+v)W_v$，其中
$$
 W_v=\frac{(b-1)!(b-2)!\Gamma(s-1+v)\Gamma(s+\ell-1-v)}
 {(b-1-\ell+v)!(b-1-v)!\Gamma(s)\Gamma(s+\ell-1)}.
$$
有 $W_{\ell-v}=W_v$。因 $\ell$ 为奇数，二次因子只须保留它在反射 $v\mapsto\ell-v$ 下的反对称部分，即 $(1-m)(2v-\ell)/2$。这正好将所需有限和化成以下初等恒等式：
$$
 \sum_{v=0}^h \frac{a+2v}{a}
 \frac{(a)_v(c)_v(-h)_v}{v!(1+a-c)_v(1+a+h)_v}
 =\frac{(1+a)_h((1+a)/2-c)_h}
 {((1+a)/2)_h(1+a-c)_h}. \tag{9}
$$
为完整起见，按 $h$ 归纳。乘 $(1+a-c)_h$ 后两侧是关于 $c$ 的至多 $h$ 次多项式。当 $c=-j,\ 0\le j<h$ 时，左侧交换 $-j,-h$ 后用归纳假设，右侧借助 $(d+j)_h/(d)_h=(d+h)_j/(d)_j$ 也对称。最后取 $c=(1+a)/2$，右侧为零（$h>0$），左侧约去 $(c)_v$ 后，用 Chu–Vandermonde 分别求常数项和 $2v/a$ 项，结果为 $[(1+h)_h-2h(1+h)_{h-1}]/(1+a+h)_h=0$。$h=0$ 直接成立；从一般 $a$ 作有理延拓即可。

在 (9) 取 $h=b-1,\ c=s-1,\ a\to-\ell$，保持 $b,m$ 足够大以避免求和分母为零。由 $W_0=(b-2)!/[(b-1-\ell)!(s-1)]$，(7) 的 $Q$ 等于 (9) 的右侧极限乘 $\ell(m-1)W_0/2$。两个比的极限分别是
$$
 \frac{(1+a)_h}{((1+a)/2)_h}
 \longrightarrow
 2(-1)^{p-1}\frac{(2p-2)!(b-2p)!}{(p-1)!(b-p-1)!},
 \qquad
 \frac{((1+a)/2-c)_h}{(1+a-c)_h}
 \longrightarrow
 \frac{(s+p-2)!(m-2)!}{(m-p-1)!(w-3)!}.
$$
第一式将分子、分母各自唯一的零因子约去，带出因子 $2$。代回即为 (8)。对固定 $p$，(7) 的 $Q$ 和 (8) 都是 $m,b$ 的有理函数：相应阶乘比的指标差均固定。它们在一整片独立的充分大整数 $m,b$ 上相等，故为有理恒等式。许可谱上 $m,b\ge p+1,\ s\ge2$，两端原表达式无极点，因此也覆盖靠近底谱的各点，无需在这些点分别取超几何奇异参数的极限。

将 (5) 代入 (4)，使用函数方程 $\Lambda_f(B)=(-1)^s\Lambda_f(A)$，即可得到 (1)。本稿为解析推导，未做数值验证或独立复审。
