# 对数端点的完整零模与全局模不变解

取 \(y=\Im\tau,\ b=1/2,\ w=m+1/2\ge3,\ M=m-1/2,\ s=w+1,w+3,\ldots\)。沿用 DGW 的格点和归一化，\(P=E(m)E(1/2)\)，\(\Delta=y^2(\partial_x^2+\partial_y^2)\)，\(\lambda=s(s-1)\)，\(D_t=t(t-1)-\lambda\)。求解 \((\Delta-\lambda)F=P\)，在尖点要求 \(F=O(y^w\log y)\)。以下两种构造独立地确定零模；全局构造本身不使用 Jacobi 首项猜测。

## 一、完整零模与齐次系数

写 \(A_t=2\zeta(2t)/\pi^t,\ B_t=2\Gamma(t-1/2)\zeta(2t-1)/[\pi^{t-1/2}\Gamma(t)]\)（此处只取 \(t>1\)），\(c=\gamma-\log(4\pi)\)。由 DGW Fourier 展开及对数常数模，源的零模为 \(P_0=p+T\)，其中
\[
 p=\frac2{\sqrt\pi}(A_m y^w+B_m y^{2-w})(\log y+c),\qquad
 T=\frac{32y}{\Gamma(m)\sqrt\pi}\sum_{k\ge1}
 k^M\sigma_{-2M}(k)\sigma_0(k)K_M(2\pi ky)K_0(2\pi ky).
\]
因子 32 包括正负两种配对。令
\[
 V_t=y^t\left[\frac{\log y+c}{D_t}-\frac{2t-1}{D_t^2}\right],
 \qquad F_p=\frac2{\sqrt\pi}(A_m V_w+B_m V_{2-w}).
\]
两分母均非零，直接微分给 \((y^2\partial_y^2-\lambda)F_p=p\)。其余部分由两端 Green 公式确定，完整答案为
\[
 F_0(y)=F_p(y)-\frac1{2s-1}\left[
 y^{1-s}\int_0^y r^{s-2}T(r)\,dr+
 y^s\int_y^\infty r^{-s-1}T(r)\,dr\right]. \tag{1}
\]
两个齐次支为 \(y^s,y^{1-s}\)。式 (1) 在无穷远排除 \(y^s\)，在零高度满足 \(y^{s-1}F_0\to0\)。后一个结论只需 \(r^{s-2}T(r)\) 可积：第二项乘 \(y^{s-1}\) 后的核为 \({\bf1}_{r>y}(y/r)^{2s-1}\)，可用支配收敛。两端条件排除两个齐次自由度。

尖点 \(y^{1-s}\) 的系数为 \(\kappa=-(2s-1)^{-1}\int_0^\infty r^{s-2}T(r)\,dr\)。令 \(q=s-M>1\)。各项非负，Tonelli 换序后使用
\[
 \int_0^\infty x^{s-1}K_M(x)K_0(x)\,dx
 =\frac{2^{s-3}}{\Gamma(s)}
 \Gamma((s-M)/2)^2\Gamma((s+M)/2)^2 .
\]
除数级数为 \(\sum k^{-q}\sigma_{-2M}(k)\sigma_0(k)=
\zeta(q)^2\zeta(q+2M)^2/\zeta(2q+2M)\)；其素数局部因子由
\(\sum_{j\ge0}(j+1)(1+u+\cdots+u^j)v^j=(1-uv^2)/[(1-v)^2(1-uv)^2]\)
取 \(u=\ell^{-2M},v=\ell^{-q}\) 得到。这同时证明所需积分收敛。用 \(\xi_0(t)=\pi^{-t/2}\Gamma(t/2)\zeta(t)\)，结果化为
\[
 \boxed{\kappa=\frac{4}{(1-2s)\Gamma(m)\sqrt\pi}
 \frac{\xi_0(s-M)^2\xi_0(s+M)^2}{\xi_0(2s)}
 =\pi^{1-s}\beta(s;m,\tfrac12)<0 .}
\]
DGW 的 \(\beta\) 乘的是 \((\pi y)^{1-s}\)。在原高度，\(F_0=F_p+\kappa y^{1-s}\) 加指数小余项；尖点 \(y^w\log y\) 的系数为 \(2A_m/(\sqrt\pi D_w)\)。

## 二、在模曲面上构造全局解

记 \(E'(w)=\partial_t E(t)|_{t=w}\)，\(A'_w=\partial_w A_w\)，令
\[
 a=\frac{2A_m}{\sqrt\pi A_w},\quad h=ac-aA'_w/A_w,\qquad
 U=P-aE'(w)-hE(w).
\]
在基本域的尖点，\(aE'(w)+hE(w)\) 精确匹配 \(P\) 的 \(y^w\log y\) 和 \(y^w\) 两项。余项至多为衰减幂乘对数及指数小项，因为 \(2-w<0\)。在基本域紧部各函数光滑，故 \(U\) 是全局有界光滑模不变函数。由 Eisenstein 特征方程及其参数导数，取
\[
 G=\frac{a}{D_w}E'(w)+
 \left(\frac{h}{D_w}-\frac{a(2w-1)}{D_w^2}\right)E(w).
\]
则 \((\Delta-\lambda)G=P-U\)。在 \(X={\rm PSL}_2(\mathbb Z)\backslash\mathbb H\) 上定义
\[
 F=G-\int_0^\infty e^{-\lambda t}e^{t\Delta_X}U\,dt . \tag{2}
\]
这里使用标准非正 Laplacian 的 Friedrichs 热半群。其热核非负、质量至多一，故积分项一致有界于 \(\|U\|_\infty/\lambda\)。又因 \(X\) 有限面积，\(U\in L^2(X)\)，谱定理给积分为 \((\lambda-\Delta_X)^{-1}U\)，椭圆正则性给光滑解。由此 (2) 模不变、满足源方程和指定尖点增长。构造无需对 \(E(m)E(1/2)\) 本身作 \(L^2\) 展开。

**唯一性。** 设两解之差为实函数 \(H\)，选 \(w<t<s\)。正函数 \(E(t)\) 在尖点按 \(y^t\) 增长，故 \(H/E(t)\to0\)。若比值有正值，其正最大值在内部取得，此处 \(\Delta H\le (H/E(t))\Delta E(t)=t(t-1)H\)，与 \(\Delta H=\lambda H\) 矛盾。对 \(-H\) 再用一次即得 \(H=0\)，复函数分实虚部处理。

## 三、两个构造的对接

式 (2) 的有界修正的每个 Fourier 系数在全高度一致有界。因 \(E(w)_0=A_w y^w+B_w y^{1-w}\)，取零模立得
\[
 F_0(y)=\frac{a B_w}{D_w}y^{1-w}\log(1/y)+O(y^{1-w})
 \quad (y\downarrow0).
\]
此增长给 \(y^{s-1}F_0\to0\)；尖点排除 \(y^s\)，故由常微分方程唯一性，全局解的零模恰是 (1)。对任意固定 \(n\ne0\)，把 \(B_w\) 替换为
\(2\Gamma(w-1/2)\sigma_{1-2w}(|n|)/[\pi^{w-1/2}\Gamma(w)]\)
即得同一小高度公式，依据是 \(E(w)_n\) 的 Bessel 展开及其参数导数。这独立恢复上稿的非零对数系数。

对照上一稿按 FKR 减去首项的候选非零模：二者源项相同，零高度均为 \(o(y^{1-s})\)，无穷远均至多多项式增长。候选模的混合无限尾在 \(y\ge1\) 仍由衰减齐次支乘可和的 \(J_k\) 控制，同号项和端点只有有限个。因此差中增长的 \(I\) 支与奇异的 \(K\) 支依次被排除，逐模相等。这一识别沿用前稿对有理双 \(K\) 特解的首项推导；零模公式及全局存在唯一性本身不依赖该输入。

原文定位为 DGW v2 的格点 Eisenstein Fourier 展开、式 genEisPert 与 beta，以及式 genEisPert 前关于半指标对数项的脚注。[DGW v2](https://arxiv.org/abs/2501.03996v2)。本稿限于一条腿为 \(1/2\)、\(w\ge3\) 的常规谱，为符号推导，未经外部复审。
