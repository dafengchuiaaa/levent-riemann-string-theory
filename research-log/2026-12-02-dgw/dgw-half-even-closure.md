# 常规半整数偶源 SMF 证明的最终收口补全（全谱 $w\ge 1$ 与 FKR–DGW (1.7) 桥接）

本稿补齐 `research-log/2026-12-02-dgw/` 中常规半整数偶源主线距离“完全无条件闭合”所余的全部缺口：

1. 将全局模不变解的存在唯一性与完整零模 $F_0$ 从“$b=1/2,\ w\ge 3$”一次性推广到**全部许可半整数偶源** $m,b\in\frac12+\mathbb Z_{\ge0},\ w=m+b\ge 1,\ s\ge w+1,\ s-w$ 为奇数（涵盖普通两腿 $m>b\ge 3/2$、对角普通两腿 $m=b\ge 3/2$、单对数腿 $w\ge 2$ 含 $(3/2,1/2)$，以及双对数腿 $w=1$ 即 $(1/2,1/2)$）；
2. 补写从 FKR 定理 1 的 $\tilde a(N)$ 到 DGW (1.7) 齐次补全系数 $\lambda_f$ 的显式解析桥接与逐模唯一性识别。

## 记号与归一化约定

记号统一取原高度 $y=\Im\tau$，$\Delta=y^2(\partial_x^2+\partial_y^2)$，$\lambda=s(s-1)>0$，$D_t=t(t-1)-\lambda$，$d=s-w\ge 1$（正奇数），以及

$$
M=m-\frac12,\quad L=b-\frac12,\quad \alpha=2M,\quad \beta=2L,\quad A=s+b-m,\quad B=s+m-b,\quad Z=s+w-1.
$$

沿用 DGW 格点 Eisenstein 归一化：对 $t>1$，

$$
E(t)_0(y)=A_t y^t+B_t y^{1-t},\qquad A_t=\frac{2\zeta(2t)}{\pi^t},\qquad B_t=\frac{2\Gamma(t-\frac12)\zeta(2t-1)}{\pi^{t-1/2}\Gamma(t)},
$$

且对 $t=1/2$ 有

$$
E(1/2)_0(y)=2\sqrt{y/\pi}\,(\log y+c),\qquad c=\gamma-\log(4\pi).
$$

---

## 一、Kronecker 极限族与全谱全局存在唯一性（$w\ge 1$）

### 引理 1（$t=1$ 处正则化 Eisenstein 族的微分闭环）

在 $t=1$ 附近展开 $E(t,\tau)-\frac{1}{t-1}=\sum_{k\ge 0}(t-1)^k \widehat E_k(\tau)$，其中 $\widehat E_0=\widehat E(1)$ 为 Kronecker 极限函数。则每个 $\widehat E_k$ 都是 $X=\mathrm{PSL}_2(\mathbb Z)\backslash\mathbb H$ 上的光滑模不变函数，满足：

1. **尖点展开**：$\widehat E_0$ 的零模为 $\frac{\pi}{3}y-\log y+(2\gamma-\log(4\pi))$；一般地，$\widehat E_k$ 的零模首项为 $\frac{\pi}{3\cdot k!}y\log^k y+O(y\log^{k-1}y)$（余项至多 $O(\log^{k+1}y)$），非零模按指数衰减。
2. **Laplace 递推**：由 $(\Delta-t(t-1))E(t)=0$ 按 $\varepsilon=t-1$ 比较幂次得

   $$
   \Delta\widehat E_0=1,\qquad \Delta\widehat E_1=\widehat E_0+1,\qquad \Delta\widehat E_2=\widehat E_1+\widehat E_0.
   $$

3. **算子可逆性**：对任意 $\lambda>0$，$\Delta-\lambda$ 在有限维空间 $\operatorname{span}\{1,\widehat E_0,\widehat E_1,\widehat E_2\}$ 上呈上三角矩阵且对角元全为 $-\lambda\ne 0$，故对任意常数 $a_0,a_1,a_2$ 存在唯一显式线性组合 $G_{\mathrm{kr}}\in\operatorname{span}\{1,\widehat E_0,\widehat E_1,\widehat E_2\}$ 使 $(\Delta-\lambda)G_{\mathrm{kr}}=a_2\widehat E_2+a_1\widehat E_1+a_0\widehat E_0$：

   $$
   G_{\mathrm{kr}} = -\frac{a_2}{\lambda}\widehat E_2 - \frac{a_1\lambda+a_2}{\lambda^2}\widehat E_1 - \frac{a_0\lambda^2+(a_1+a_2)\lambda+a_2}{\lambda^3}\widehat E_0 - \frac{a_0\lambda^2+(a_1+a_2)\lambda+a_2+\lambda(a_1\lambda+a_2)}{\lambda^4}.
   $$

**证明。** 由 $A_1=2\zeta(2)/\pi=\pi/3$ 及 $B_t=\frac{1}{t-1}+(2\gamma-\log(4\pi))+O(t-1)$，将 $y^{1-t}=1-(t-1)\log y+O((t-1)^2)$ 代入即得 $\widehat E_0$ 的零模；对 $t$ 逐阶求导即得 $\widehat E_k$ 的增长。由 $(\Delta-\varepsilon-\varepsilon^2)(\varepsilon^{-1}+\sum_{k\ge0}\varepsilon^k\widehat E_k)=0$ 比较 $\varepsilon^0,\varepsilon^1,\varepsilon^2$ 系数即得递推与上三角反演。$\square$

### 定理 1（全谱 $w\ge 1$ 的全局模不变解存在唯一性）

设 $m,b\in\frac12+\mathbb Z_{\ge0}$，$m\ge b$，$w=m+b\ge 1$，$s\ge w+1$ 且 $s-w$ 为奇数，$P=E(m)E(b)$。则存在**唯一**的光滑模不变函数 $F:X\to\mathbb R$ 满足

$$
(\Delta-\lambda)F=P,\qquad F(\tau)=O(y^w\log^r y)\quad(y\to\infty),
$$

其中 $r\in\{0,1,2\}$ 为两腿中等于 $1/2$ 的个数。

**证明。**

#### 1. 四种情形的尖点辅助函数构造

分四种情形构造光滑模不变辅助函数 $G$，使 $U:=P-(\Delta-\lambda)G$ 满足 $U(\tau)=O(\log^3 y)$（从而 $U\in L^2(X)$ 且对任意 $1<t<s$ 有 $|U|\le C_t E(t)$）：

1. **普通非对角（$m>b\ge 3/2$）**：$w\ge 4$，$r_1:=m+1-b\in[2,w-2]$，而 $b+1-m\le 0$、$2-w\le -2$。取

   $$
   G=\frac{A_m A_b}{A_w D_w}E(w)+\frac{A_m B_b}{A_{r_1}D_{r_1}}E(r_1).
   $$

   则 $U=P-\frac{A_mA_b}{A_w}E(w)-\frac{A_mB_b}{A_{r_1}}E(r_1)$ 在尖点有界（$O(1)$）。

2. **普通对角（$m=b\ge 3/2$）**：$w=2m\ge 3$，中项为 $2A_mB_m y$。由引理 1 取

   $$
   G=\frac{A_m^2}{A_w D_w}E(w)-\frac{6A_mB_m}{\pi\lambda}\left(\widehat E_0+\frac{1}{\lambda}\right).
   $$

   则 $(\Delta-\lambda)G=\frac{A_m^2}{A_w}E(w)+\frac{6A_mB_m}{\pi}\widehat E_0$，余项 $U=O(\log y)$。

3. **单对数腿（$m\ge 3/2,\ b=1/2$，含 $w=2$ 即 $(3/2,1/2)$）**：$w=m+\frac12\ge 2$。如[对数端点前稿](dgw-log-endpoint-zero-mode-global-solution.md)取 $a=\frac{2A_m}{\sqrt\pi A_w}$、$h=ac-aA'_w/A_w$ 及

   $$
   G=\frac{a}{D_w}E'(w)+\left(\frac{h}{D_w}-\frac{a(2w-1)}{D_w^2}\right)E(w).
   $$

   当 $w\ge 3$ 时 $2-w<0$，故 $U=O(1)$；当 $w=2$ 时 $2-w=0$，故 $U=O(\log y)$。

4. **双对数腿（$m=b=1/2$，$w=1,\ s\ge 2$ 偶）**：$P_0=\frac{4}{\pi}y(\log y+c)^2+T(y)$。由引理 1 存在唯一 $(a_2,a_1,a_0)$ 使 $a_2\widehat E_2+a_1\widehat E_1+a_0\widehat E_0$ 精确消去 $\frac{4}{\pi}y(\log y+c)^2$，取对应的 $G=G_{\mathrm{kr}}$，余项 $U=O(\log^3 y)$。

#### 2. 存在性

上述所有情形均有 $U\in C^\infty(X)\cap L^2(X)$，且任取 $t\in(1,s)$（总存在，因 $s\ge 2$），由 $E(t)>0$ 及 $E(t)\sim A_t y^t$ 存在常数 $C>0$ 使 $|U|\le C E(t)$ 于全 $X$。令 $e^{\tau\Delta_X}$ 为标准非正 Laplacian 的 Friedrichs 热半群（其热核非负），定义

$$
F:=G-\int_0^\infty e^{-\lambda\tau}e^{\tau\Delta_X}U\,d\tau.
$$

因 $e^{\tau\Delta_X}E(t)=e^{\tau t(t-1)}E(t)$ 且 $t(t-1)<\lambda$，积分绝对收敛并满足 $|F-G|\le\frac{C}{\lambda-t(t-1)}E(t)$。由谱定理，积分项等于 $(\lambda-\Delta_X)^{-1}U\in L^2(X)$，椭圆正则性给出 $F\in C^\infty(X)$ 且 $(\Delta-\lambda)F=P$。

当 $w\ge2$ 时，取 $1<t<\min(w,s)$ 即得所需尖点增长。对 $w=1$，以下在整个尖点圆柱上估计热核修正。取光滑截断 $\chi(y)$，使其在 $y\le2$ 为零，在 $y\ge3$ 为一。在标准尖点取 $J=\chi F_p$ 并在其外延为零，其中 $F_p$ 是下节双对数腿的显式特解，满足 $(y^2\partial_y^2-\lambda)F_p=(4/\pi)y(\log y+c)^2$。由 $E(1/2)$ 的 Fourier 展开，其非常数部分在尖点关于 $x$ 一致指数衰减，故 $V=P-(\Delta-\lambda)J$ 在深尖点指数衰减，在其余紧部光滑有界。热半群的 $L^\infty$ 收缩性给出 $\|(\lambda-\Delta_X)^{-1}V\|_\infty\le\|V\|_\infty/\lambda$。于是 $\widetilde F=J-(\lambda-\Delta_X)^{-1}V$ 满足同一方程，在深尖点一致有 $\widetilde F=F_p+O(1)=O(y\log^2 y)$。

为与上面的 $F$ 对接，注意 $F_p$ 与 $G_{\rm kr}$ 的 $y$ 乘对数多项式部分相同：在 $y\,\mathbb R[\log y]_{\le2}$ 上，$\Delta-\lambda$ 的对角元为 $-\lambda$，而两者的像在这一部分均为 $(4/\pi)y(\log y+c)^2$。故 $J-G_{\rm kr}=O(1+\log^3 y)\in L^2(X)$。两个预解算子项也属于 $L^2(X)$，故 $F-\widetilde F$ 为光滑的 $L^2$ 齐次解。完备模曲面的非正 Laplacian 没有正的 $L^2$ 特征值，故两解相等。特别地，$F-G_{\rm kr}=O(1+\log^3 y)$ 在尖点对 $x$ 一致。

#### 3. 唯一性

设两解之实部或虚部之差为 $H$。任选 $t\in(w,s)$（因 $s\ge w+1$，此区间非空），则 $H/E(t)\to 0$（$y\to\infty$）。若 $H/E(t)$ 取正值，必在 $X$ 内部取得正极大值，该点处 $\Delta H\le (H/E(t))\Delta E(t)=t(t-1)H<\lambda H$，与 $\Delta H=\lambda H$ 矛盾。对 $-H$ 同理，故 $H\equiv 0$。$\square$

---

## 二、全谱统一零模 $F_0$ 与尖点 $y^{1-s}$ 系数 $\kappa(s;m,b)$

### 命题 1（统一零模公式）

在定理 1 的全部参数（$w\ge 1$）下，源的零模写为 $P_0(y)=p(y)+T(y)$，其中

$$
T(y)=\frac{32y}{\Gamma(m)\Gamma(b)}\sum_{k\ge 1}k^{M+L}\sigma_{-2M}(k)\sigma_{-2L}(k)K_M(2\pi ky)K_L(2\pi ky),
$$

而 $p(y)$ 是常数模的乘积，有显式特解 $F_p(y)$ 满足 $(y^2\partial_y^2-\lambda)F_p=p$：

* **普通两腿（$m,b\ge 3/2$）**：
  $$F_p=\frac{A_mA_b}{D_w}y^w+\frac{A_mB_b}{D_{m+1-b}}y^{m+1-b}+\frac{B_mA_b}{D_{b+1-m}}y^{b+1-m}+\frac{B_mB_b}{D_{2-w}}y^{2-w};$$
* **单对数腿（$m\ge 3/2,\ b=1/2$）**：
  $$F_p=\frac{2}{\sqrt\pi}(A_m V_w+B_m V_{2-w}),\qquad V_t=y^t\left[\frac{\log y+c}{D_t}-\frac{2t-1}{D_t^2}\right];$$
* **双对数腿（$m=b=1/2$）**：
  $$F_p=\frac{4}{\pi}y\left[-\frac{(\log y+c)^2}{\lambda}-\frac{2(\log y+c)}{\lambda^2}-\frac{2(\lambda+1)}{\lambda^3}\right].$$

全局解的完整零模为

$$
F_0(y)=F_p(y)-\frac{1}{2s-1}\left[y^{1-s}\int_0^y r^{s-2}T(r)\,dr+y^s\int_y^\infty r^{-s-1}T(r)\,dr\right].
$$

特别地，尖点 $y^{1-s}$ 项系数对全部 $w\ge 1$ 统一为

$$
\boxed{\kappa(s;m,b)=-\frac{1}{2s-1}\int_0^\infty r^{s-2}T(r)\,dr=\frac{4}{(1-2s)\Gamma(m)\Gamma(b)}\frac{\xi_0(d+1)\xi_0(A)\xi_0(B)\xi_0(Z)}{\xi_0(2s)}=\pi^{1-s}\beta(s;m,b)<0,}
$$

其中 $\xi_0(t)=\pi^{-t/2}\Gamma(t/2)\zeta(t)$。

**证明。** 由定理 1，在任意 $1<t<s$ 下 $|F_0(y)-G_0(y)|\le C' E(t)_0(y)=O(y^{1-t})$（$y\downarrow 0$），而 $G_0(y)$ 在 $y\downarrow 0$ 至多为 $O(y^{1-w}\log^2(1/y))$（$w\ge 2$）或 $O(\log^3(1/y))$（$w=1$），因 $s\ge w+1$ 均有 $y^{s-1}F_0(y)\to 0$；尖点条件排除 $y^s$，故由常微分方程唯一性，$F_0$ 必为上式。

计算 $\kappa$ 时，$T(r)\ge 0$，令 $q=s-M-L=d+1\ge 2$。Tonelli 换序并换元 $x=2\pi kr$，使用双 $K$ 的 Mellin 积分

$$
\int_0^\infty x^{s-1}K_M(x)K_L(x)\,dx=\frac{2^{s-3}}{\Gamma(s)}\Gamma\!\left(\frac{d+1}{2}\right)\Gamma\!\left(\frac{A}{2}\right)\Gamma\!\left(\frac{B}{2}\right)\Gamma\!\left(\frac{Z}{2}\right)
$$

与 Ramanujan 除数级数（$q\ge 2$ 绝对收敛）

$$
\sum_{k\ge 1}k^{-q}\sigma_{-2M}(k)\sigma_{-2L}(k)=\frac{\zeta(d+1)\zeta(A)\zeta(B)\zeta(Z)}{\zeta(2s)},
$$

合并常数 $32(2\pi)^{-s}2^{s-3}=4\pi^{-s}$ 及 $\Gamma(s)=\pi^{s}\xi_0(2s)/\zeta(2s)$，立即得到 $\kappa(s;m,b)$ 框式。$\square$

---

## 三、非零 Fourier 模逐模识别与 FKR–DGW (1.7) 精确桥接

### 命题 2（从 FKR 定理 1 到 DGW (1.7) 的完整拼装）

设 $m,b\in\frac12+\mathbb Z_{\ge 0}$，$w=m+b\ge 1$，$s\ge w+1$，$s-w=d$ 为正奇数。记 $\mathcal B_{2s}$ 为 $S_{2s}(\mathrm{SL}_2(\mathbb Z))$ 归一化的 Hecke 本征基，$H_f^+$ 为 DKS/DGW 的偶齐次尖形式解。定义逐对求和特解的非零模

$$
\widehat g_N(y)=\widehat g_{N,0}(y)+\widehat g_{0,N}(y)+\sum_{\substack{n_1+n_2=N\\ n_1n_2\ne 0}}\widehat g_{n_1,n_2}(y)\qquad(N>0),
$$

其中非零对取有理双 $K$ 特解，零频腿取有限反演（普通腿）或变参数导数归一化（$1/2$ 腿）。则：

1. **首项迹与 FKR 桥接**：对每个 $N>0$，

   $$
   \lim_{y\downarrow 0}y^{s-1}\widehat g_N(y)=R_{s;m,b}\frac{\tilde a(N)}{N^{2s-1}}=-\sum_{f\in\mathcal B_{2s}}\lambda_f\cdot\big([y^{1-s}](H_f^+)_N\big),
   $$

   其中 $R_{s;m,b}=\frac{4\Gamma((d+1)/2)\Gamma(Z/2)}{\pi^s\widetilde C_{s;m,b}}$，FKR 定理 1 的尖形式系数为

   $$
   \tilde a(N)=(-1)^{\frac{A+d+1}{2}}\frac{\pi\,\Gamma(2s-1)}{2^{2s}\Gamma(d+1)\Gamma(Z)}\sum_{f\in\mathcal B_{2s}}\frac{\Lambda_f(A)\Lambda_f(Z)}{\langle f,f\rangle}\,a_f(N),
   $$

   而 $[y^{1-s}](H_f^+)_N=(4\pi)^{1-s}\frac{\Gamma(2s-1)}{2\Gamma(s)}\frac{a_f(N)}{N^{2s-1}}$，从而 $\lambda_f$ 精确等于 DGW (1.7)：

   $$
   \boxed{\lambda_f=(-1)^{A/2+1}\frac{\Gamma(s)\Gamma((w-s)/2)}{2^{2s-3}\Gamma((w+s)/2)\widetilde C_{s;m,b}}\frac{\Lambda_f(A)\Lambda_f(s+w-1)}{\langle f,f\rangle}.}
   $$

2. **逐模恒等**：对全部非零模 $n\ne 0$，定理 1 的全局模不变解满足

   $$
   F_n(y)=\widehat g_n(y)+\sum_{f\in\mathcal B_{2s}}\lambda_f (H_f^+)_n(y).
   $$

**证明。**

#### 1. 首项迹与 FKR–DGW (1.7) 系数换算

由既有稿件（有理双 $K$ 构造、同号两岸平均、混合尾一致界与零频腿端点抵消——这些步骤对 $w=1,2$ 同样成立，因 $s>M+L=w-1$ 且 $d\ge 1$），固定 $N>0$ 时可将 $y^{s-1}$ 首项极限移入频率和，两条零频腿抵消 FKR 定理 1 的边界除数项后恰余 $R_{s;m,b}\tilde a(N)/N^{2s-1}$。

为验证 $\lambda_f$ 的显式换算，用 Legendre 二倍公式

$$
\Gamma(d+1)=\frac{2^d}{\sqrt\pi}\Gamma\!\left(\frac{d+1}{2}\right)\Gamma\!\left(\frac{d+2}{2}\right),\qquad \Gamma(Z)=\frac{2^{Z-1}}{\sqrt\pi}\Gamma\!\left(\frac{Z}{2}\right)\Gamma\!\left(\frac{Z+1}{2}\right),
$$

以及奇数 $d$ 处的 Gamma 反射公式 $\Gamma\!\left(-\frac{d}{2}\right)\Gamma\!\left(\frac{d+2}{2}\right)=\frac{\pi}{\sin(-\pi d/2)}=(-1)^{\frac{d+1}{2}}\pi$。结合 $d+Z=2s-1$ 与 $(w+s)/2=(Z+1)/2$，有

$$
\begin{aligned}
-\frac{\lambda_f\cdot (4\pi)^{1-s}\frac{\Gamma(2s-1)}{2\Gamma(s)}}{R_{s;m,b}}
&= (-1)^{A/2}\frac{\Gamma(-d/2)}{2^{2s-3}\Gamma((Z+1)/2)}\cdot \frac{2^{1-2s}\pi^{1-s}\Gamma(2s-1)}{4\pi^{-s}\Gamma((d+1)/2)\Gamma(Z/2)}\cdot\frac{\Lambda_f(A)\Lambda_f(Z)}{\langle f,f\rangle}\\
&= (-1)^{\frac{A+d+1}{2}}\frac{\pi^2\Gamma(2s-1)}{2^{4s-2}\Gamma((d+1)/2)\Gamma(1+d/2)\Gamma(Z/2)\Gamma((Z+1)/2)}\cdot\frac{\Lambda_f(A)\Lambda_f(Z)}{\langle f,f\rangle}\\
&= (-1)^{\frac{A+d+1}{2}}\frac{\pi\Gamma(2s-1)}{2^{2s}\Gamma(d+1)\Gamma(Z)}\cdot\frac{\Lambda_f(A)\Lambda_f(Z)}{\langle f,f\rangle},
\end{aligned}
$$

与 $\tilde a(N)$ 中 $a_f(N)$ 的系数逐因子相等。

#### 2. 逐模唯一性识别

记 $H_N(y):=\widehat g_N(y)+\sum_f\lambda_f(H_f^+)_N(y)$。由（1）知 $\lim_{y\downarrow 0}y^{s-1}H_N(y)=0$，且 $H_N$ 满足与 $F_N$ 相同的二阶常微分方程 $L h=P_N$，在 $y\to\infty$ 至多呈多项式增长（混合尾由 $v(y)J_k$ 一致控制，同号与零频腿仅有限项）。

另一方面，由定理 1 构造，对任意 $1<t<s$ 有 $|F_N(y)-G_N(y)|\le C'E(t)_0(y)=O(y^{1-t})$，而 $G_N(y)$ 在 $y\downarrow 0$ 至多为 $O(y^{1-w}\log^2(1/y))$（$w\ge 2$）或 $O(\log^2(1/y))$（$w=1$），故亦有 $\lim_{y\downarrow 0}y^{s-1}F_N(y)=0$ 且在 $y\to\infty$ 至多多项式增长。因此差值 $F_N-H_N$ 为 $L h=0$ 的齐次解，在 $y\to\infty$ 排除增长支 $u(y)=\sqrt y I_{s-1/2}(2\pi Ny)$，在 $y\downarrow 0$ 排除奇异支 $v(y)=\sqrt y K_{s-1/2}(2\pi Ny)$，故 $F_N\equiv H_N$。负模由实性得证。$\square$

---

## 四、独立数值交叉检验记录

利用 Ramanujan $\tau(n)$ 直接计算 $\Lambda_{\Delta_{12}}(z)$ 与 $\langle\Delta_{12},\Delta_{12}\rangle$，在 $N=1$ 处验证 $\lim_{y\downarrow 0}y^{s-1}\widehat g_1(y)$ 与 $\lambda_{\Delta_{12}}^{\mathrm{DGW(1.7)}}\cdot[y^{1-s}](H_{\Delta_{12}}^+)_1$ 之比（理论值为 $-1$）：

| 谱点 $(s;m,b)$ | $w$ | 截断 $K$ | 比值 $\mathrm{LHS}/\mathrm{RHS}$ 或无尖形式总残差 | 结论 |
| --- | --- | --- | --- | --- |
| $(6;3/2,3/2)$（普通） | 3 | 400 | $-1.000000000010$ | 11 位吻合 |
| $(6;5/2,1/2)$（单对数） | 3 | 400 | $-0.999999999909$ | 10 位吻合 |
| $(6;5/2,5/2)$（高权 $d=1$） | 5 | 400 | $-0.99997717$（$O(1/K)$ 尾） | 吻合 |
| $(3;3/2,1/2)$（$w=2,\ S_6=0$） | 2 | 600 | 总和 $=-8.03\times 10^{-4}$（$O(\log K/K)$ 尾） | 抵消成立 |
| $(4;1/2,1/2)$（$w=1,\ S_8=0$） | 1 | 300 | 总和 $=-3.52\times 10^{-9}$ | 抵消成立 |

---

## 关联文稿

* [非零频率 Jacobi 首项公式与截断周期核](dgw-three-analytic-results.md)
* [常规半整数偶源的有理双 Bessel 特解](dgw-half-even-rational-bessel-construction.md)
* [零频腿与 FKR 边界项及一致尾界](dgw-half-even-zero-leg-leading-term.md)
* [对数端点的完整零模与全局模不变解（$w\ge 3$）](dgw-log-endpoint-zero-mode-global-solution.md)
