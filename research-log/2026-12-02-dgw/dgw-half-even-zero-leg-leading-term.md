# DGW 半整数偶源的零频腿与 FKR 边界项

设 \(y=\tau_2,\ N=|n|>0,\ z=2\pi N\)。固定有序频率对 \((n,0)\)，权 \(m\) 的腿带频率 \(n\)，权 \(b\) 的腿取常数模。令 \(m,b\in\tfrac12+\mathbb Z_{\ge0}\)，\(d=s-m-b\) 为正奇数，并记
\[
 \alpha=2m-1,\quad \beta=2b-1,\quad M=m-\tfrac12,\quad S=s-\tfrac12,\quad
 Z=s+m+b-1,\quad A=s+b-m,\quad B=s+m-b .
\]
因此 \(A=d+\beta+1,\ B=d+\alpha+1,\ Z=d+\alpha+\beta+1\)。沿用非零频率稿第六节的归一化
\[
 R=\frac{4\sqrt\pi\,\Gamma(S)\Gamma((d+1)/2)\Gamma(Z/2)}
 {\pi^s\Gamma(m)\Gamma(b)\Gamma((A+1)/2)\Gamma((B+1)/2)} .
\]
用 \(\mathcal T g=\lim_{y\downarrow0}y^{s-1}g(y)\) 表示原高度的首项系数。本稿得到
\[
 \boxed{\mathcal T\widehat g_{n,0}=R N^{-Z}\sigma_\alpha(N)\,Z_d^{(\alpha,\beta)}(N).}
\]
这里 \(Z_d^{(\alpha,\beta)}\) 是 FKR 定理 1 的端点函数。下面从 DGW 源项直接计算；普通幂支用原附节的有限特解，对数支的齐次归一化在第二节给出。

## 一、普通常数模的两支

DGW 附录 A 的 Fourier 展开给出非零腿因子 \(D_m=4N^{-M}\sigma_\alpha(N)/\Gamma(m)\)，乘以 \(\sqrt y\,K_M(zy)\)。当 \(b>1/2\) 时，常数腿为 \(c_b y^b+c_{1-b}y^{1-b}\)，其中
\[
 c_b=\frac{2\zeta(2b)}{\pi^b},\qquad
 c_{1-b}=\frac{2\Gamma(b-1/2)\zeta(2b-1)}{\pi^{b-1/2}\Gamma(b)} .
\]
令 \(L=y^2\partial_y^2-z^2y^2-s(s-1)\)，\(L g_t=y^{t+1/2}K_M(zy)\)。对 \(t=b,1-b\)，原附节的有限和末指标为 \(J=(s+t-m-2)/2\)，末阶为 \(l_J=m+1/2+J\)。递推分子分解成 \(-4(J-j)((s+m+1-t)/2+j)\)，故末系数为
\[
 v_J=\frac{2^{J-1}J!\,((s+m+1-t)/2)_J}{(1-t)_{J+1}z^{J+1}},
\]
其中 \((u)_j\) 是升阶乘。末项是唯一贡献 \(y^{1-s}\) 的项。将 \(v_J\) 乘以 \(2^{l_J-1}\Gamma(l_J)z^{-l_J}\)，用 \(z=2\pi N\) 得
\[
 T(t):=\mathcal T g_t=
 \frac{\Gamma(S)\Gamma(1-t)}
 {8(\pi N)^{S+t}}\,
 \frac{\Gamma((S+t+M)/2)\Gamma((S+t-M)/2)}
 {\Gamma((2+S-t+M)/2)\Gamma((2+S-t-M)/2)} . \tag{1}
\]
在这一步，(1) 只由两个离散幂的有限反演推出。

将两支的 \(D_m c_t T(t)\) 各除以 \(F=R N^{-Z}\sigma_\alpha(N)\)。对 \(t=b\)，频率幂为 \(-M-S-b=-Z\)。对 Gamma 函数用二倍公式和反射公式，并用 \(\sin(\pi b)=(-1)^{\beta/2}\)，得到
\[
 \frac{D_m c_bT(b)}F
 =\frac{\Gamma(d+\beta+1)}{\Gamma(d+1)}
   \frac{(-1)^{\beta/2}\zeta(\beta+1)}{4(2\pi)^\beta}
 =\binom{d+\beta}{d}\frac{\zeta'(-\beta)}2 .
\]
末等号来自 Riemann zeta 函数方程在负偶数处的一阶项。对 \(t=1-b\)，频率幂为 \(-B=-Z+\beta\)。同一二倍公式给出
\[
 \frac{D_m c_{1-b}T(1-b)}F
 =\frac{2^\beta\Gamma(b-1/2)\Gamma(b)}{4\sqrt\pi}
   \frac{\Gamma(B)}{\Gamma(Z)}\,N^\beta\zeta(\beta)
 =\frac{(\beta-1)!(d+\alpha)!}{2(d+\alpha+\beta)!}\,N^\beta\zeta(\beta).
\]
两行之和恰为 \(Z_d^{(\alpha,\beta)}(N)\)。特别地，\(\zeta'(-\beta)\) 的交替符号保留在第一支中。

## 二、\(b=1/2\) 的对数常数模

在 DGW 常数模中令 \(b=1/2+\varepsilon\)。提取 \(2\sqrt{y/\pi}\) 后，两支的极点分别为 \(1/(2\varepsilon)\) 和 \(-1/(2\varepsilon)\)。用 \(\zeta(0)=-1/2,\ \zeta'(0)=-\tfrac12\log(2\pi)\) 和 \(\psi(1/2)=-\gamma-2\log2\)，有限部分给出
\[
 E(1/2)_0=2\sqrt{y/\pi}\,[\log y+\gamma-\log(4\pi)] .
\]
为对源项求导，保持 \(s,m,N\) 固定，在 \(t=1/2\) 附近直接构造 \(g_t\)。令 \(u(y)=\sqrt y\,I_S(zy),\ v(y)=\sqrt y\,K_S(zy)\)，则 \(uv'-u'v=-1\)。写 \(h_t(r)=r^{t-3/2}K_M(zr)\)，取
\[
 g_t(y)=v(y)\int_y^\infty u(r)h_t(r)\,dr
       -u(y)\int_y^\infty v(r)h_t(r)\,dr .
\]
变参数公式给出所需正号的源项。取 \(M-S<\Re t<1\) 的小邻域时，两积分在无穷远收敛，解在无穷远满足 \(g_t=o(e^{-zy})\)，这唯一固定了齐次自由度。对 \(t\) 求导后仍满足此条件。该归一化也与 \(t=1/2\) 处有限特解的 \(O(y^{-1/2}e^{-zy})\) 行为相合。

在原点，\(u h_t\) 可积，第二项乘以 \(y^{s-1}\) 后趋零，因为 \(S+\Re t>M\)；\(M=0\) 时的对数亦可积。这些估计在较小闭邻域上一致，加入一个 \(\log r\) 仍成立。因此首项及其 \(t\) 导数均可由下式计算：
\[
 \mathcal T g_t=2^{S-1}\Gamma(S) z^{-S-t}
   \int_0^\infty x^{t-1} I_S(x)K_M(x)\,dx .
\]
具体地，令 \(p=(S+t+M)/2,\ q=(S+t-M)/2\)。将 \(I_S\) 展成幂级数、逐项用 \(K_M\) 的 Mellin 积分，得到
\(2^{t-2}\Gamma(p)\Gamma(q)\,{}_2F_1(p,q;S+1;1)/\Gamma(S+1)\)
作为上式中的积分值。实 \(t\) 时各项非负，邻域内由绝对收敛延拓；Gauss 求和的余量为 \(1-t\)。代回即得 (1)，从而此处的求导有一个在邻域内解同一固定算子方程的特解族作依据。

现取 \(\beta=0,\ d=s-m-1/2\)。在 \(t=1/2\)，(1) 的分母两 Gamma 参数分别为 \(p+1/2,q+1/2\)。由 digamma 二倍公式及 \(\psi(k+1)=H_k-\gamma\)，
\[
 \frac{T'(1/2)}{T(1/2)}
 =-\log(\pi N)-\psi(1/2)
 +\tfrac12[\psi(p)+\psi(p+1/2)+\psi(q)+\psi(q+1/2)]
 =H_{d+\alpha}+H_d-\gamma-\log(\pi N),
\]
其中 \(p,q\) 取 \(t=1/2\) 的值。又由 (1) 和 \(R\) 的定义，\(D_m(2/\sqrt\pi)T(1/2)=F/4\)。把对数源与常数源相加，得到
\[
 \boxed{\mathcal T\widehat g_{n,0}
 =\frac F4[H_{d+\alpha}+H_d-\log(4\pi^2 N)] .}
\]
这正是 FKR 定理 1 的 \(\beta=0\) 分支。对数中的 \(N\) 来自对 \((\pi N)^{-t}\) 求导，另一常数 \(\log(4\pi)\) 来自 DGW 常数模。

## 三、两端点的抵消

交换 \(m,b\) 即得 \((0,n)\) 的系数，\(R,Z\) 对交换对称。由于 \(d\) 为奇数，FKR 在非零频率对卷积右侧给出的两项分别是 \(-Z_d^{(\alpha,\beta)}\sigma_\alpha\) 和 \(-Z_d^{(\beta,\alpha)}\sigma_\beta\)。两条零频腿各带正号，恰好逐项抵消；\(m=b\) 时两个有序端点都要计入。若采用第六节的非零频率对首项，FKR 恒等式作用于这些系数后仅余 \(R\,\tilde a(N)/N^{2s-1}\)，因为 \(Z+d=2s-1\)。

## 四、固定非零总频率的极限交换

《DGW 两个整数谱输入及常规半整数 SMF 的周期核》第四节所用的混合 Green 估计可直接在原高度证明。固定 \(n=N>0\)。同号对仅有 \(N-1\) 个，异号对分成 \((-k,N+k)\) 及其交换，\(k\ge1\)。设负腿的阶为 \(M=m-1/2\)，正腿的阶为 \(L=b-1/2\)。去掉两个正的除数因子 \(\sigma_{-2M}(k)\sigma_{-2L}(N+k)\) 后，源为
\[
 f_k(y)=\frac{16 k^M(N+k)^L y}{\Gamma(m)\Gamma(b)}
 K_M(2\pi ky)K_L(2\pi(N+k)y).
\]
取第二节的 \(u,v\)。混合特解在无穷远比 \(e^{-zy}\) 衰减更快，故变参数公式仍适用，其中 \(h=f_k/y^2\)。由 \(uv'-u'v=-1\)，\(u/v\) 严格递增，积分核在 \(r\ge y\) 非负，故
\[
 0\le g_k(y)\le v(y)J_k,\qquad J_k=\int_0^\infty u(r)f_k(r)\,\frac{dr}{r^2}.
\]
当 \(k\ge 2N\)，用 \(I_S(x)\ll_S x^Se^x\) 以及 \(K_L\) 在正轴上递减，换元 \(x=2\pi kr\) 得
\[
 J_k\ll_{N,m,b,s} k^{M+L-s}
 \int_0^\infty x^{s-1}e^{x/2}K_M(x)K_L(x)\,dx .
\]
这里 \(u(r)\ll r^s e^{2\pi Nr}\)。原点处 \(s>M+L=w-1\)，其中 \(w=m+b\)，零阶 \(K_0\) 只带对数；无穷远两 \(K\) 的乘积指数衰减，故积分有限。其余有限个 \(k\) 的 \(J_k\) 也存在，因为两腿衰减指数之和严格超过 \(2\pi N\)。

由于 \(y^{s-1}v(y)\) 在 \(0<y\le1\) 有界，恢复除数因子（各由普通除数个数控制），对任意 \(\epsilon>0\) 得到原系数的统一界
\[
 \sup_{0<y\le1} y^{s-1}|\widehat g_{-k,N+k}(y)|
 \ll_{N,m,b,s,\epsilon} k^{-(d+1)+\epsilon}.
\]
交换两腿同理。取 \(0<\epsilon<d\)，截断于 \(k>K\) 的两尾合计为 \(O(K^{-d+\epsilon})\)，一致于高度。这证明固定非零总频率时可将首项极限移入完整频率和，也涵盖某腿阶为零及最低的 \(d=1\)。负总频率由实性恢复。

## 证明范围与残余缺口

结合第三节，采用既有逐对 Jacobi 首项和本文端点归一化时，完整非零 Fourier 模的首项极限为 \(R\,\tilde a(N)/N^{2s-1}\)。极限交换的证明独立于 Jacobi 求值。逐对非零频率证明稿仍未经独立复审。

## 五、减去齐次解后的实际增长阶

固定 \(N=|n|>0,\ w=m+b\ge3,\ s\ge w+1\)。记 \(H_n\) 为减去首项相同的衰减齐次解后的模，\(P_n\) 为乘积 \(P=E(m)E(b)\) 的 Fourier 系数。则 \(L H_n=P_n,\ \lim_{y\to0}y^{s-1}H_n=0\)。逐对方程可在任一紧高度区间先按分布求和，第四节的一致可和界在该区间适用（任意有限上端只改变常数），源项的 Bessel 尾指数收敛，故得到经典常微分方程。

**局部估计。** 若 \(P_n=O(y^{1-w})\)，则 \(H_n=O(y^{1-w})\)。确实，用第二节的 \(u=O(y^s),v=O(y^{1-s})\)，解可写成常数乘 \(u\)，加上两项积分，其绝对值分别至多为
\[
 |v(y)|\int_0^y |u(r)P_n(r)|\,dr/r^2,\qquad
 |u(y)|\int_y^1 |v(r)P_n(r)|\,dr/r^2 .
\]
两项依次为 \(O(y^{1-s}y^{s-w})\) 和 \(O(y^sy^{1-w-s})\)。独立的 \(v\) 项由零首项条件排除。该论证也可用于先减去一个显式对数项后的解。

**普通两腿。** 当 \(m,b>1/2\)，乘积在标准基本域的尖点为 \(O(y^w)\)。取正的 \(E(w)\) 作上界，在基本域紧部放大常数后，模不变性给出全上半平面的 \(|P|\le C E(w)\)。因此 \(|P_n|\le C E(w)_0=O(y^{1-w})\) 于原点。局部估计即证 DGW 所需的严格幂界。此处使用的是已知源项的模不变性。

**对数腿。** 取 \(b=1/2\)。由第二节，乘积在尖点的 \(y^w\log y\) 系数为 \(4\zeta(2m)/\pi^w\)。令 \(E'(w)=\partial_t E(t)|_{t=w}\)，\(a=2\zeta(2m)/\zeta(2w)\)。由于 \(E(t)\) 在尖点的首项为 \(2\zeta(2t)y^t/\pi^t\)，模不变函数 \(P-aE'(w)\) 在尖点为 \(O(y^w)\)，故如上一段，其每个 Fourier 系数在原点为 \(O(y^{1-w})\)。对 DGW 的非零 Fourier 系数直接用 \(K_{t-1/2}(x)\sim \Gamma(t-1/2)(x/2)^{1/2-t}/2\)，得到
\[
 P_n(y)=a B_n(w)y^{1-w}\log(1/y)+O(y^{1-w}),\qquad
 B_n(w)=\frac{2\Gamma(w-1/2)}{\pi^{w-1/2}\Gamma(w)}\sigma_{1-2w}(N)>0 .
\]
这里可在 \(w\) 的小复邻域使用非整数阶 \(K\) 的两支收敛级数逐项求参数导数，因为 \(w-1/2\) 是半整数。令 \(D=w(w-1)-s(s-1)<0\)。将 \(L\) 作用于 \(y^{1-w}\log(1/y)\)，最高对数项系数为 \(D\)，误差为 \(O(y^{1-w})\)。减去该显式项后应用局部估计（其首项迹仍为零），得
\[
 H_n(y)=\frac{a B_n(w)}D\,y^{1-w}\log(1/y)+O(y^{1-w}).
\]
故对数腿的每个非零模均不满足严格幂界。零高度的这一对数是源项强迫的。调整衰减齐次解只能重新引入 \(y^{1-s}\)。普通情形中，两端边界和同一源方程唯一确定非零模；与已知模不变解比较即可识别这些模。对数情形应使用与尖点对数相称的边界条件。本文未处理零总频率或独立证明对数族全局解的存在性。

依据为本库基线 `c8b800f` 的《常规半整数偶源的有理双 Bessel 特解》附节及《DGW 两个整数谱输入及常规半整数 SMF 的周期核》第六节。原文定位为 DGW v2 §4.2、附录 A 的 Fourier 展开，以及 FKR 定理 1 的两支端点公式。[DGW v2](https://arxiv.org/abs/2501.03996v2) · [FKR](https://arxiv.org/abs/2312.00722)
