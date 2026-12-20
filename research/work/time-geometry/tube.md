# 在一整颗球里改写钟速，要付出多少光线曲率？

**数学附录 · 四维共形模型**

只指定一条世界线的钟速，和指定一整座实验室的钟速，会得到不同的下界。下面固定半径和钟速随时间的完整曲线，允许球外自由调整。先求出能做到的最小值，再问只知道一次读数偏差时还剩下什么结论。

## 1　用什么量比较两种几何

取 $c=1$，固定闵氏背景 $\eta=-dt^2+d\mathbf x^2$ 及其惯性系，比较 $h=f^{-2}\eta$，其中 $f>0$。记 $r=|\mathbf x|$。取 $R>0$ 和实函数 $w\in C_c^\infty(\mathbb R)$，要求

$$
f(t,\mathbf x)=1+w(t)>0\qquad (r\le R).
$$

半径 $R$ 按背景坐标给定，球内同一 $t$ 切片上的径向固有长度是 $R/(1+w(t))$。球内固定空间位置的钟沿测地线运动，读数满足 $d\tau_h=dt/(1+w(t))$。给定球区的历史也就给定了这族钟相对于背景的走速。

用 $\mathbf b\in\mathbb R^3$ 及 $\mathbf n\in S^2$ 标记过 $t=0$ 的光线 $\mathbf x=\mathbf b+t\mathbf n$。取 $D=\partial_t+\mathbf n\cdot\nabla_{\mathbf x}$，固定 $h$ 的仿射参数归一化为 $ds=f^{-2}dt$，切向量为 $\hat k=f^2D$。先取光滑 $f$，要求光线两端的仿射长度都无限，且几乎每条光线上 $[fDf]_{-\infty}^{+\infty}=0$，两端极限均存在且有限。球外扰动可以延续到任意晚的时刻。

四维共形变换给出 $\operatorname{Ric}_h(D,D)=2f^{-1}D^2 f$。于是逐条光线有

$$
-\frac12\int_{\mathbb R}\operatorname{Ric}_h(\hat k,\hat k)\,ds
=-\int_{\mathbb R}fD^2 f\,dt
=\int_{\mathbb R}(Df)^2dt.
$$

对 $\mathbf b$ 用勒贝格测度积分，对 $\mathbf n$ 用 $d\Omega/(4\pi)$ 取平均。位置空间无限大，这里没有再除以空间体积。先在单条光线上分部积分，再用非负函数的 Tonelli 定理交换积分。平移 $\mathbf b\mapsto\mathbf x$ 的雅可比为一，方向平均满足 $\langle n_i\rangle=0$、$\langle n_i n_j\rangle=\delta_{ij}/3$。因此所求的光线积分总量恰为

$$
\mathcal E[f]=\int_{\mathbb R^4}
\left((\partial_t f)^2+\frac13|\nabla_{\mathbf x}f|^2\right)dt\,d^3\mathbf x.
\tag{1}
$$

若边界项的两端只各自收敛、数值却不同，单条光线的右边还须减去 $[fDf]_{-\infty}^{+\infty}$。在 (1) 有限且 $f>0$ 时，几乎每条光线上 $Df\in L^2(dt)$，故 $f(t)=o(\sqrt{|t|})$，这是对任意远尾段用柯西不等式的结果。此时若 $fDf$ 有有限极限，它只能为零，否则 $(f^2)'=2fDf$ 会给出非零线性增长率。

这里的 $\mathcal E$ 随背景系和光线归一化而定，量纲为长度平方。即使另加爱因斯坦方程把光向 Ricci 收缩换成应力张量收缩，也不能由它读出一台钟耗费了多少焦耳。

## 2　给定完整钟速曲线的精确下界

取傅里叶约定 $\widehat w(\omega)=\int e^{-i\omega t}w(t)\,dt$，记

$$
B(w)=\int_{\mathbb R}|\omega|\,|\widehat w(\omega)|^2\frac{d\omega}{2\pi}.
$$

**定理。** 所有符合上述要求的光滑延拓中，(1) 的下确界为

$$
\boxed{\mathcal E_*(R,w)=\frac{4\pi}{3}
\left(R\|w\|_2^2+\sqrt3\,R^2 B(w)+R^3\|w'\|_2^2\right).}
\tag{2}
$$

只允许 $f-1$ 在整个时空有紧支集，答案也相同。若 $w\ne0$，光滑类中达不到这个数。放宽到局部有平方可积一阶弱导数且 (1) 有限的函数时，唯一的极小函数在球外为

$$
f_*(t,r)=1+\frac{R}{r}\big(P_{\sqrt3(r-R)}*w\big)(t),
\qquad P_a(t)=\frac{a}{\pi(a^2+t^2)}\quad(a>0).
\tag{3}
$$

这是对 (1) 的弱极小化。球面上的导数跳变不应用光滑 Ricci 公式直接略过。

### 外部解和常数

记 $u=f-1$。球内时间导数这一项已固定为 $(4\pi/3)R^3\|w'\|_2^2$。球外的一阶变分方程为

$$
3\partial_t^2u+\Delta_{\mathbf x}u=0 .
$$

这个方程来自正定二次型的最小化，属于椭圆型。它没有规定引力如何随时间因果传播。先构造径向候选解，随后再和所有非径向延拓比较。对 $t$ 做傅里叶变换，令 $\kappa=\sqrt3|\omega|$，球外得到 Yukawa 方程 $(\Delta_{\mathbf x}-\kappa^2)v=0$。取衰减解

$$
v(\omega,r)=\widehat u_*(\omega,r)
=\widehat w(\omega)\frac{R}{r}e^{-\kappa(r-R)} .
$$

零频处取 $R/r$ 的连续极限。用 $\widehat P_a=e^{-a|\omega|}$ 即得 (3)。由于 $P_a$ 非负且积分为一，$f_*$ 始终落在 $m=\min(1,\inf(1+w))>0$ 与 $M=\max(1,\sup(1+w))$ 之间。沿任一光线两端 $u_*=O(|t|^{-2})$，$Du_*=O(|t|^{-3})$，可由 (3) 对紧支集内的积分逐项估计。因而无穷远不贡献边界项，仿射长度也足够长。

用 $(r^2v')'=\kappa^2r^2v$，这里撇号指径向导数，得到

$$
\int_R^\infty r^2(|v'|^2+\kappa^2|v|^2)dr
=[r^2\bar v v']_R^\infty
=(R+\kappa R^2)|\widehat w|^2 .
$$

由 Plancherel 定理乘上 $(4\pi/3)d\omega/(2\pi)$ 积分，再加球内项，得到 (2)。本计算对导数做平方积分即可。事实上，球外 $\int |u_*|^2dt\,d^3\mathbf x$ 等于

$$
\frac{2\pi R^2}{\sqrt3}
\int_{\mathbb R}\frac{|\widehat w(\omega)|^2}{|\omega|}\frac{d\omega}{2\pi},
$$

若 $\int w\,dt\ne0$，它就在低频处发散。若一开始要求全时空 $L^2$，反而会排除这类极小函数。

### 为什么所有非径向延拓也不能更小

先证一个无穷远条件。任何满足球内数据和有限 (1) 的 $u$ 都属于 $L^4(\mathbb R^4)$。在四维半径 $N$ 的欧氏球 $B_N$ 上取均值 $c_N$，尺度不变的 Sobolev–Poincaré 不等式给出

$$
\|u-c_N\|_{L^4(B_N)}
\le C\|\nabla_{t,\mathbf x}u\|_{L^2(B_N)}.
$$

限制到固定单位球可知 $c_N$ 有界。取收敛子列并用 Fatou 引理得 $u-c\in L^4$。球管内有无限四维体积的区域满足 $u=0$，迫使 $c=0$。

令 $q=u-u_*$。它在球内为零，球面迹也为零。以截断函数 $\zeta_N$ 乘 $q$，其中 $\zeta_N=1$ 于 $B_N$，为零于 $B_{2N}$ 外，$0\le\zeta_N\le1$ 且 $|\nabla\zeta_N|\le C/N$。则

$$
\|q\nabla\zeta_N\|_2\le C\|q\|_{L^4(B_{2N}\setminus B_N)}\longrightarrow0.
$$

故 $\zeta_N q$ 在梯度范数下趋于 $q$。每个截断函数在外域有紧支集至边界且迹为零，可以用外域内部的光滑紧支函数按一阶 Sobolev 范数逼近。对球外方程用这些函数测试，再取极限，得到 $\partial_t u_*\partial_t q+\nabla_{\mathbf x}u_*\cdot\nabla_{\mathbf x}q/3$ 的全空间积分为零。展开平方便得

$$
\mathcal E[f]=\mathcal E_*(R,w)
+\int_{\mathbb R^4}\left((\partial_t q)^2+\tfrac13|\nabla_{\mathbf x}q|^2\right)dt\,d^3\mathbf x.
\tag{4}
$$

等号要求 $q$ 为常数，由球内条件知它只能为零。这个证明没有假定竞争函数径向对称，也没有要求它们在时间方向有紧支集。

### 如何保持球内历史和严格正性，同时消掉球面的折角

球内 $\partial_r u_*=0$，球外法向导数的傅里叶变换在 $R^+$ 是 $-(R^{-1}+\sqrt3|\omega|)\widehat w$。除非 $w=0$，两侧不可能一致。这解释了光滑类里只有下确界。

取 $0\le\chi\le1$ 为光滑函数，在 $s\le1$ 时为零，在 $s\ge2$ 时为一。在球外用

$$
u_\epsilon=w+\chi((r-R)/\epsilon)(u_*-w)
$$

替代 $u_*$，球内保留 $w$。球外表达式光滑至边界，因为 $\widehat w$ 快速衰减。由径向乘子有

$$
\|\partial_r u_*(\cdot,r)\|_2\le R^{-1}\|w\|_2+\sqrt3\|w'\|_2,\qquad
\|\partial_t u_*(\cdot,r)\|_2\le\|w'\|_2 .
$$

从 $R$ 积至 $r$ 得 $\|u_*(\cdot,r)-w\|_2\le C_R(r-R)$，正好抵消截断导数的 $1/\epsilon$。薄层厚度只有 $2\epsilon$，故梯度误差的平方积分为 $O_R(\epsilon)$，这里固定了 $w$。

最后取 $f_{\epsilon,N}=1+\zeta_N u_\epsilon$。取足够大的 $N$ 覆盖 $r\le R$ 且 $t\in\operatorname{supp}w$ 的区域，球内历史就完全保留。两次都是凸组合，故 $m\le f_{\epsilon,N}\le M$。与 (4) 前相同的 $L^4$ 尾部估计保证先令 $N\to\infty$、再令 $\epsilon\to0$ 时能量趋于 (2)。每个近似度规都光滑，球外远处恢复背景，所有光线完整且无边界项。

## 3　只知道钟的偏差时

**峰值界。** 对所有曲线都有

$$
\boxed{\mathcal E[f]\ \ge\ 4\pi R^2\|w\|_\infty^2 .}
\tag{5}
$$

令 $A(\omega)=1+\sqrt3 R|\omega|+R^2\omega^2$。直接配方可算出

$$
\int_{\mathbb R} A^{-1}\frac{d\omega}{2\pi}
=\frac{1}{\pi R}\int_0^\infty\frac{ds}{s^2+\sqrt3s+1}
=\frac{1}{3R}.
$$

在逆傅里叶积分上用带权柯西不等式，再用 $\mathcal E_*=(4\pi R/3)\int A|\widehat w|^2d\omega/(2\pi)$，即得 (5)。

这个峰值常数不能增大。令 $G$ 为 $A^{-1}$ 的逆傅里叶变换，则 $G\in H^1(\mathbb R)$ 且 $|G(t)|\le G(0)=1/(3R)$，取 $w=G$ 时上述柯西不等式在零点取等。将 $G$ 乘以足够小的正常数使 $\|w\|_\infty<1$，再在 $H^1$ 中用实光滑紧支函数逼近。一维 $H^1$ 收敛保证一致收敛，故正性得以保持，(2) 与峰值之比也收敛。再用上一节的光滑延拓即可逼近 (5) 的常数。

**累计偏差。** 设背景时长为 $T>0$ 的区间 $I$ 内，钟的累计偏差为 $\delta=\int_I((1+w)^{-1}-1)\,dt$。若 $a=\|w\|_\infty<1$，则 $|\delta|\le Ta/(1-a)$。若 $a\ge1$，显然也有 $a\ge|\delta|/(T+|\delta|)$。因此

$$
\mathcal E[f]\ge4\pi R^2\left(\frac{|\delta|}{T+|\delta|}\right)^2 .
\tag{6}
$$

这是必要条件，未断言 (6) 对给定 $T,\delta$ 最优。若允许任意长的积累时间，即使 $R$ 固定、$\delta\ne0$ 固定，也没有正的统一下界。取非负 $\phi\in C_c^\infty(0,1)$，$\int\phi=1$，令 $w_L(t)=b_L\phi(t/L)$。函数 $F(b)=\int_0^1((1+b\phi)^{-1}-1)\,ds$ 在零点的导数为 $-1$。故可解 $LF(b_L)=\delta$，且 $b_L=-\delta/L+O(L^{-2})$。代入 (2)，三项分别为 $O(R/L)$、$O(R^2/L^2)$、$O(R^3/L^3)$，都趋于零。

### 读数只差一点和相差极大时，哪条界最有用

再把给定区间 $I$ 和偏差 $\delta$ 时，对所有可选的 $w$ 及其延拓取的下确界记为 $M_R(I,\delta)$。由严格正性，$\delta>-T$。记

$$
Q(w)=\frac{3\mathcal E_*}{4\pi R},\qquad
K=\int_{\mathbb R}\frac{|\widehat{\mathbf 1_I}(\omega)|^2}{A(\omega)}\frac{d\omega}{2\pi}
\le\min\left(T,\frac{T^2}{3R}\right).
$$

上界分别来自 $A\ge1$ 和 $|\widehat{\mathbf 1_I}|\le T$。事实上

$$
M_R(I,\delta)\ge\frac{4\pi R^2\delta^2}{(\sqrt{3RK}+|\delta|)^2},
\qquad
\lim_{\delta\to0}\frac{M_R(I,\delta)}{\delta^2}=\frac{4\pi R}{3K}.
\tag{7}
$$

证明用到 $Q(|w|)\le Q(w)$。普通导数项由链式法则得到，半阶项由

$$
B(w)=\frac{1}{2\pi}\int_{\mathbb R^2}\frac{|w(t)-w(s)|^2}{(t-s)^2}\,dt\,ds
$$

得到。这个恒等式对平移差用 Plancherel 定理，再用 $\int_{\mathbb R}(1-\cos x)x^{-2}dx=\pi$ 即可验证。对 $\int_I|w|$ 用傅里叶带权柯西不等式给出上界 $\sqrt{KQ(w)}$。因而 $(1-\|w\|_\infty)|\delta|\le\sqrt{KQ(w)}$，左边非正时依然成立。代入峰值界 $\|w\|_\infty\le\sqrt{Q(w)/(3R)}$ 就得到 (7) 的下界。

为证极限，令 $\widehat v=\widehat{\mathbf 1_I}/A$，于是 $Q(v)=\int_Iv=K$。在 $H^1$ 中用实光滑紧支的 $v_j$ 逼近 $v$。对每个足够大的固定 $j$，取 $w=bv_j$，累计偏差在 $b=0$ 处对 $b$ 的导数为 $-\int_I v_j\ne0$。故对足够小的 $\delta$ 可精确解出 $b=-\delta/\int_Iv_j+O_j(\delta^2)$。先令 $\delta\to0$ 再令 $j\to\infty$，所得上界与下界首项相同。

**多走与少走并不对称。** 若 $\delta<0$，凸函数 $x\mapsto1/x$ 的 Jensen 不等式给出 $\int_I w\ge T|\delta|/(T-|\delta|)$。又因 $|\int_Iw|\le\sqrt{KQ(w)}$，所以当钟的读数趋近于零，即 $\delta\downarrow-T$ 时，$M_R(I,\delta)$ 发散。

反过来，若允许 $f$ 的最小值无限接近零，就有

$$
\lim_{\delta\to+\infty}M_R(I,\delta)=4\pi R^2 .
\tag{8}
$$

下界来自 (5) 和 (6)。取 $I$ 的内点为时间原点，令 $g=G/G(0)$。由 $A(\omega)\ge R^2\omega^2$ 有

$$
0\le1-g(t)=3R\int_{\mathbb R}\frac{1-\cos(\omega t)}{A(\omega)}\frac{d\omega}{2\pi}
\le\frac{3|t|}{2R}.
$$

取 $w=-b g$，$0<b<1$。分母 $1-bg(t)$ 不超过 $1-b+3|t|/(2R)$，故 $b\uparrow1$ 时在原点附近的固有时积分至少对数发散。对任意指定的正 $\delta$，先选一个 $b<1$ 使偏差超过目标值，再在 $H^1$ 中用实光滑紧支函数 $g_j$ 逼近 $g$。一致收敛保证充分大的 $j$ 仍保持正性且超过目标值。由连续性把振幅从 $b$ 降到某个 $b_j\in(0,b)$ 就能精确命中 $\delta$。由峰值界的取等构造，所得下确界至多 $4\pi R^2 b^2$，从而得证 (8)。这里每个共形因子都严格为正，整列共形因子没有共同的正下界。

### 离上限还差多少

设 $\lambda=T/R$，$D_0=\delta/R>0$，$\mu=M_R(I,\delta)/(4\pi R^2)$。若 $\lambda$ 有固定正下界，$D_0\to\infty$ 且 $\sqrt\lambda=o(D_0)$，则

$$
\boxed{\lim\frac{\log(1/(1-\mu))}{D_0}=\frac34 .}
\tag{9}
$$

例如固定 $\delta/T=\alpha>0$，只要 $T/R\to\infty$，就有 $1-\mu=\exp[-(3/4+o(1))\alpha T/R]$。这个结论确定对数尺度上的系数，未给出指数前的常数。

**第一步，计算峰附近的斜率。** 用 $y=t/R$，令 $J=I/R$，$U(y)=-w(Ry)$。此时

$$
D_0=\int_J\frac{U}{1-U}\,dy,\qquad
q=\frac{\mathcal E_*}{4\pi R^2}
=\frac13\int_{\mathbb R}(1+\sqrt3|\xi|+\xi^2)|\widehat U(\xi)|^2\frac{d\xi}{2\pi}.
$$

以 $q$ 为平方范数，记实内积为 $\langle\cdot,\cdot\rangle_q$。令 $k(y)=g(Ry)$，$k_s(y)=k(y-s)$。由傅里叶反演，$\langle U,k_s\rangle_q=U(s)$ 且 $\|k_s\|_q=1$。记 $d(y)=1-k(y)$。对 $y\ne0$，该函数严格为正，且由 Riemann–Lebesgue 引理在无穷远趋于一。换元 $z=\xi|y|$ 后用支配收敛定理得

$$
\frac{d(y)}{|y|}
=3\int_{\mathbb R}\frac{1-\cos z}{y^2+\sqrt3|yz|+z^2}\frac{dz}{2\pi}
\longrightarrow\frac32=:L\qquad(y\to0).
$$

**第二步，限制任意脉冲的读数。** 已知 $\mu<1$，求下确界时只需考虑 $q<1$。设 $U$ 在 $s$ 处达到最大值 $a=1-e$。因 $D_0>0$，有 $0<a<1$。又有 $\int_J|U|\le\sqrt{3\lambda}$，所以 $D_0\le\sqrt{3\lambda}/e$，从而 $e$ 一致趋零。正交投影给出

$$
|U(y)-a k(y-s)|
=|\langle U-a k_s,k_y-k(y-s)k_s\rangle_q|
\le\sqrt{q-a^2}\sqrt{1-k(y-s)^2}
\le2\sqrt{e\,d(y-s)}.
$$

固定任意小的 $\varepsilon>0$。写 $x=y-s$。取充分小的 $\rho>0$，使得 $|x|\le\rho$ 时 $d(x)\ge(L-\varepsilon)|x|$。分三段估计 $J$ 上的积分，峰在区间外时估计也成立。

- $|x|<C_\varepsilon e$ 时，$1-U\ge e$，故这段贡献至多 $2C_\varepsilon$。
- $C_\varepsilon e\le|x|\le\rho$ 时，$1-U\ge e+(1-e)d-2\sqrt{ed}$。选 $C_\varepsilon$ 足够大使 $2/\sqrt{(L-\varepsilon)C_\varepsilon}\le\varepsilon/2$。一旦 $e\le\varepsilon/2$，就有 $1-U\ge(1-\varepsilon)(L-\varepsilon)|x|$。
- $|x|>\rho$ 时 $d(x)$ 有固定正下界。同一投影估计保证 $1-U$ 也有正下界。由 $\int_J|U|\le\sqrt{3\lambda}$，贡献至多 $O_\varepsilon(\sqrt\lambda)$。

因 $1-q\le1-a^2\le2e$，三段合并得到

$$
D_0\le\frac{2}{(1-\varepsilon)(L-\varepsilon)}
\log\frac{2}{1-q}+O_\varepsilon(1+\sqrt\lambda).
$$

所有常数均可独立于脉冲选择。令 $q\downarrow\mu$，再用题设的极限条件，最后令 $\varepsilon\downarrow0$，可知 (9) 的下极限至少为 $L/2$。

**第三步，构造反向界。** 令 $J$ 的中心为原点，试取 $U=b k$。在固定的 $[-\rho,\rho]\subset J$ 上有 $1-U\le1-b+L|y|$，这是 (8) 前的全局估计。在区间其余部分，$U/(1-U)\ge-|U|$。故当 $b\uparrow1$ 时

$$
\int_J\frac{U}{1-U}\,dy\ge\frac{2}{L}\log\frac{1}{1-b}-C(1+\sqrt\lambda).
$$

取 $\log(1/(1-b))=(L/2)[D_0+(C+1)(1+\sqrt\lambda)]$，试函数的偏差严格超过目标。按 (8) 的逼近与校准方法，$\mu\le b^2$，于是 $1-\mu\ge1-b$。除以 $D_0$ 后，(9) 的上极限至多为 $L/2$。结合两向估计即得 $L/2=3/4$。

## 4　半径收缩到零时，哪件事消失了

固定非零 $w$，有 $\mathcal E_*(R,w)/R\to(4\pi/3)\|w\|_2^2$。这意味着一条指定的中心世界线，即使钟速历史完全固定，也不能给这种全空间光线积分强加正的统一下界。可独立取光滑紧支的空间函数 $0\le\psi\le1$，令它在单位球内为一。使用 $f_R=1+w(t)\psi(\mathbf x/R)$ 即得

$$
\mathcal E[f_R]=R^3\|w'\|_2^2\|\psi\|_2^2
+\frac{R}{3}\|w\|_2^2\|\nabla\psi\|_2^2 .
$$

每个半径上的中心读数都一样，但球外过渡层里的空间一阶、二阶导数可分别长到 $R^{-1}$、$R^{-2}$ 量级。穿过该层的个别光线可以受强烈影响。极限在中心和其余位置通常不连续，不能把它当成光滑时空里无代价改写一条钟的构造。若要求每条完整光线上 $\int\operatorname{Ric}_h(\hat k,\hat k)ds\ge0$，第一节恒等式已经迫使 $Df=0$，所有方向合起来给出 $f\equiv1$。再小的正 $\mathcal E$ 仍然违反该条件。

这里还保留了背景、指定球区和比较两条历史的规则。它们能用来讨论某个钟速差有多难藏进几何里，不能由此断定时间本身需要钟、物质或燃料才能存在。

## 参考与复核

光向共形 Ricci 公式和仿射参数变换可对照 [Folkestad 与 Hernández-Cuenca，第 2 节及第 3 节](https://arxiv.org/pdf/2106.09037)。Poisson 核与分数阶算子的联系见 [Caffarelli 与 Silvestre，第 2.4 节及第 3 节](https://arxiv.org/pdf/math/0608640)。式 (2) 至 (9) 在本文的背景、区域和归一化下直接推得。配套的 [tube.py](tube.py) 用独立积分、径向数值解和尺度测试核对常数。
