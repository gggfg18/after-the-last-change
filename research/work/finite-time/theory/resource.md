# 只读一次末态，需要多少资源？

设 $0<s<\ell$，两种等候时间等可能，$R=\ell/s$。一只钟是 $n$ 态时间齐次连续时间马尔可夫链，行生成元 $L$ 的速率有限，对满支撑的平衡分布 $\pi$ 满足详细平衡。两档共用初态 $\mu$ 和读出规则。记 $P_t=e^{tL}$、$p_t=\mu P_t$，用自然对数。定义

- $B=D_{\rm KL}(\mu\Vert\pi)$，即以 $k_BT$ 为单位的初始非平衡自由能。
- $d=n-1$，即状态数减一。
- $K_t$ 为从启动到 $t$ 的真实跳转次数的期望，$K_\ell$ 专指长档。
- $\Lambda=\max_i(-L_{ii})$ 为最大总离开率，$s\Lambda$ 无量纲。

要求平均正确率至少为 $1-\varepsilon$，其中 $0<\varepsilon<1/2$。令 $v=1-2\varepsilon$，并记

$$
C_+=R-1-\ln R,\quad C_-=\ln R-1+1/R,\quad
\gamma=\left(\frac{2\arcsin v}{\ln R}\right)^2 .
$$

以 $D_{\min}(v)$ 表示两个伯努利参数相差 $v$ 时的最小相对熵，精确定义见第 3 节。以下记 $D_*=D_{\min}(v)$。

**各资源都必须满足下表的界。** 单独给定任一项预算不足，就能排除所有满足模型的装置。

| 资源 | 必要下界 |
| --- | --- |
| $B$ | $\max\{2\gamma,D_*(1+2/C_+)\}$ |
| $d=n-1$ | $\max\{\gamma,D_*/C_-\}$ |
| $K_\ell$ | $\max\{\gamma,D_*/C_-\}$ |
| $s\Lambda$ | $\max\{\gamma/R,D_*/C_+\}$ |

还可用 $K_s\ge D_*/C_+$。第 2 节给出同时约束 $B$ 和 $K_\ell$ 的非线性式，第 5 节给出同一台装置同时满足四项量级上界的构造。

## 1　从末态概率的导数到判别差

令 $g_i\in[0,1]$ 为看到末态 $i$ 时判长的概率，$m(t)=p_tg$。平均正确率为 $(1+m(\ell)-m(s))/2$，所以 $m(\ell)-m(s)\ge v$。

每条无向边只计一次，暂取方向 $i\to j$。在时刻 $u$ 记

$$
a=p_{u,i}L_{ij},\quad b=p_{u,j}L_{ji},\quad
J=a-b,\quad A=a+b,\quad
\Pi_t=\int_0^t\sum_{i<j}\frac{J^2}{A}\,du .
$$

$A=0$ 的项置零。真实跳数满足 $K_t=\int_0^t\sum_{i<j} A\,du\le t\Lambda$，因而 $\Pi_t\le K_t$。

固定 $t>0$，令 $h(u)=P_{t-u}g$。因 $L$ 与 $P_u$ 交换，$p_uLh(u)=m'(t)$。另有 $h'=-Lh$。下式中的平方逐坐标计算，

$$
t m'(t)=\int_0^t\sum_{i<j}J(h_j-h_i)\,du,\qquad
\frac d{du}\left[p_u(h^2)\right]
=p_u[L(h^2)-2h\,Lh]=\sum_{i<j} A(h_j-h_i)^2.
$$

对时间和边一起用 Cauchy–Schwarz 不等式，得到

$$
t^2m'(t)^2\le\Pi_t\left[p_t(g^2)-\mu\big((P_tg)^2\big)\right]
\le\Pi_t\,m(t)(1-m(t)).
$$

第二步用 $\mu((P_tg)^2)\ge m(t)^2$ 和 $g^2\le g$。注意第一对方括号一般小于末态方差。

取 $\theta(x)=\arcsin(2x-1)$，则 $\theta'(x)=1/\sqrt{x(1-x)}$。长度为 $v$ 的区间上，$\theta$ 的增幅以区间居中时最小，因为其导数关于 $1/2$ 对称且远离中心时增加。于是

$$
2\arcsin v
\le\theta(m(\ell))-\theta(m(s))
\le\int_s^\ell\frac{\sqrt{\Pi_t}}{t}\,dt
\le\sqrt{\Pi_\ell}\ln R .
$$

无需假设 $m(t)$ 单调。若 $m(t)$ 在正时刻取 0 或 1，正时刻的可达支撑不变，故 $m$ 在所有正时刻为同一常数，无法满足 $v>0$。所以分母合法。结论是 $\Pi_\ell\ge\gamma$。

## 2　从净流到初始自由能

记 $\Sigma_t=B-D_{\rm KL}(p_t\Vert\pi)$。对相对熵求导并用详细平衡，得到

$$
\Sigma_t=\int_0^t\sum_{i<j}J\ln(a/b)\,du .
$$

详细平衡和 $\pi_i>0$ 保证正速率边双向存在。只在有初始质量的闭类上积分，这些类的每个状态在任意正时刻都有正质量。空类的流为零。初态有零坐标时，从任意正时刻开始计算再取右极限，相对熵的连续性给出上式。此处不将 $\pi$ 在可达类上重新归一。

在有流量的边上置 $y=J^2/A^2$。因 $J\ln(a/b)=2A\sqrt y\,\operatorname{atanh}\sqrt y$，且 $\sqrt y\,\operatorname{atanh}\sqrt y=\sum_{k\ge0}y^{k+1}/(2k+1)$ 凸且递增，按权重 $A\,du/K_t$ 用 Jensen 不等式得到

$$
B\ge\Sigma_t\ge 2\sqrt{K_t\Pi_t}\,
\operatorname{atanh}\sqrt{\Pi_t/K_t}\ge2\Pi_t .
$$

$K_t=0$ 时中项按零处理。$K_t>0$ 时 $\Pi_t<K_t$，因为正时刻每条有流量的边都有双向正流。在 $t=\ell$ 处可把中项的 $\Pi_\ell$ 换成 $\gamma$，得到自由能和跳数的联合约束。也可在 $t=s$ 处换成第 3 节给出的 $D_*/C_+$。

这里每条无向边计一次。有关伪熵产生及计数约定可参照 [Shiraishi，第 2.3 节](https://arxiv.org/pdf/2106.11634#page=5)。熵产生和活性的关系见 [Unified thermodynamic-kinetic uncertainty relation，附录 A](https://arxiv.org/pdf/2203.11501#page=11)。上文直接给出本模型所需的推导。

## 3　两档相对熵给出的联合下界

定义

$$
D_{\min}(v)=\min_{0\le q\le1-v}
D_{\rm bin}(q+v\Vert q).
$$

对固定 $q$，$D_{\rm bin}(p\Vert q)$ 在 $p\ge q$ 时不减。分别将长、短判断及其补事件用于两个 KL 方向，由数据处理得

$$
D_*\le D_{\rm KL}(p_s\Vert p_\ell),\qquad
D_*\le D_{\rm KL}(p_\ell\Vert p_s).
$$

该二元极值与 [Fedotov、Harremoës 和 Topsøe 的结果](https://doi.org/10.1109/TIT.2003.811927) 有关。这里用的是概率差，等于 $\ell^1$ 距离的一半。

### 3.1　在同一个单位时间区间比较

先给出不用路径积分的有限时间比较。内插参数 $\tau\in[0,1]$，基准分布 $p(\tau)=p_{T\tau}$ 使用生成元 $TL$。设 $q(\tau)$ 从同一初态出发，满足另一组速率 $TL_{ij}r_{ij}(\tau)$ 的前向方程，对角元按行和为零补齐。以下两种选择的倍数都严格为正且有界。写 $f_i=q_i/p_i$，$H(r)=r\ln r-r+1$。在正时刻，逐项求导并用两条前向方程给出

$$
\frac d{d\tau}D_{\rm KL}(q\Vert p)
=T\sum_{i\ne j}q_iL_{ij}
\left[r_{ij}\ln\frac{f_j}{f_i}-\frac{f_j}{f_i}+1\right]
\le T\sum_{i\ne j}q_iL_{ij}H(r_{ij}).
$$

最后一步只用 $r\ln y-y+1\le H(r)$，最大值在 $y=r$。此处按**有向**边求和。两个比较的 $q(\tau)$ 均为 $p_{T'\tau}$。对任一可达状态 $i$，若从初始支撑到它最少要走 $k_i$ 条边，指数级数的首个非零项给出 $p_{u,i}=c_i u^{k_i}+O(u^{k_i+1})$，$c_i>0$。因此 $\tau\downarrow0$ 时 $q_i/p_i\to (T'/T)^{k_i}$，且 $D_{\rm KL}(q\Vert p)\to0$。在零时刻未定义的速率倍数可以任取，单点不影响积分。

### 3.2　将长档减速到短档

取 $T=\ell$，$\alpha=s/\ell=1/R$，$\delta=1-\alpha$，目标边际 $q(\tau)=p_{s\tau}$。在该目标边际下计算

$$
x_{ij}=\frac{q_i L_{ij}-q_j L_{ji}}{q_i L_{ij}+q_j L_{ji}},\qquad
r_{ij}=1-\delta x_{ij}.
$$

零分母取 $x_{ij}=0$。有 $x_{ji}=-x_{ij}$ 和 $\alpha\le r_{ij}\le2-\alpha$。在任一边上记 $a=q_iL_{ij}$、$b=q_jL_{ji}$，则

$$
a r_{ij}-b r_{ji}=a-b-\delta x_{ij}(a+b)=\alpha(a-b).
$$

所以在基准生成元 $\ell L$ 下加入倍数后，净流正好变为 $s(a-b)$。这证明所选 $q$ 满足第 3.1 节的前向方程。辅助速率只用于证明，实际装置始终用同一个 $L$。

对 $|x|\le1$，因 $0<\delta<1$，有绝对收敛级数

$$
H(1-\delta x)=\sum_{k=2}^\infty
\frac{(\delta x)^k}{k(k-1)}
\le x^2 H(1-\delta)=x^2 H(\alpha).
$$

将两个方向合并，$ax_{ij}^2+bx_{ji}^2=J^2/A$。第 3.1 节的不等式积分后用 $u=s\tau$ 换元，得到

$$
D_*\le D_{\rm KL}(p_s\Vert p_\ell)
\le \frac{\ell}{s}H(\alpha)\Pi_s
=C_+\Pi_s
\le C_+\min\{B/2,K_s,s\Lambda\}.
$$

### 3.3　反方向与任意时间比

反过来取 $T=s$，每条有向边的 $r_{ij}=R$，则 $q(\tau)=p_{\ell\tau}$。这时直接积分得到

$$
D_*\le D_{\rm KL}(p_\ell\Vert p_s)
\le (s/\ell)H(R)K_\ell=C_-K_\ell .
$$

另外，详细平衡给出对所有时间比均有用的 $B\ge D_*$。令 $f=p_s/\pi$、$Q=P_{(\ell-s)/2}$，于是 $p_\ell/\pi=Q^2f$。对数凹性和 $Q$ 自伴给出

$$
\langle f,\ln Q^2f\rangle_\pi
\ge\langle f,Q\ln Qf\rangle_\pi
=\langle Qf,\ln Qf\rangle_\pi
=D_{\rm KL}(p_{(s+\ell)/2}\Vert\pi)\ge0 .
$$

故 $D_{\rm KL}(p_s\Vert p_\ell)\le D_{\rm KL}(p_s\Vert\pi)$。空闭类按第 2 节处理。将短档之前已耗散的自由能和短档仍然保有的自由能相加，记 $w=D_*/C_+\le\Pi_s<K_s$，得到更强的联合式

$$
B=\Sigma_s+D_{\rm KL}(p_s\Vert\pi)
\ge D_*+2\sqrt{K_s w}\,\operatorname{atanh}\sqrt{w/K_s}
\ge D_*(1+2/C_+).
$$

## 4　Gamma 表示给出的维数界

[精确维数界](gamma_review.md) 给出 $p_t$ 是 $Z_t\sim\mathrm{Gamma}(d,\text{rate }t)$ 经固定随机核的输出。由数据处理及 $\mathbb E Z_\ell=d/\ell$，

$$
D_*\le D_{\rm KL}(p_\ell\Vert p_s)
\le D_{\rm KL}(Z_\ell\Vert Z_s)
=d\ln R-(\ell-s)d/\ell=dC_- .
$$

另有 $d\ge\gamma$。将读出规则并入随机核，记 $G(z)\in[0,1]$ 为给定 $z$ 时判长的概率。对 Gamma 密度关于 $\ln t$ 求导得
$t m'(t)=\mathbb E[G(Z_t)(d-tZ_t)]$。括号内的得分均值为零、方差为 $d$。由 Cauchy–Schwarz 不等式，$t^2m'(t)^2\le d\,m(t)(1-m(t))$。沿用第 1 节的角度积分即可。这一步不要求 $\Pi_t\le d$。

## 5　同时实现四项量级的可逆计数链

令

$$
\lambda=\frac{\ln R}{\ell-s},\qquad
d_1=e^{-\lambda s}-e^{-\lambda\ell}
=R^{-1/(R-1)}(1-1/R),\qquad
M=\left\lceil\frac{8\ln(1/\varepsilon)}{d_1^2}\right\rceil .
$$

取状态 $k=0,\ldots,M$，从 0 启动。通向 $k+1$ 的速率为 $(M-k)\lambda/2$，通向 $k-1$ 的速率为 $k\lambda/2$，边界外的跳转速率为零。平衡分布为 $\pi_k=2^{-M}\binom Mk$，相邻两态直接满足详细平衡。

这条链等分布于 $M$ 个独立对称翻转位中取值为 1 的个数。每位从 0 启动，两方向翻转率均为 $\lambda/2$。时刻 $t$，计数服从二项分布 $\mathrm{Bin}(M,p(t))$，其中 $p(t)=(1-e^{-\lambda t})/2$。可以直接实现计数链，所以数学模型的状态数是 **$n=M+1$**。若物理上逐一制造翻转位，则微观配置有 $2^M$ 种。

读出时以 $[p(s)+p(\ell)]/2$ 为比例阈值，超过阈值判长，相等时任选。两个均值距阈值均为 $d_1/4$。由 [Hoeffding 不等式](https://doi.org/10.1080/01621459.1963.10500830)，每档误判概率均至多 $\exp[-2M(d_1/4)^2]\le\varepsilon$。该装置同时实现

$$
B=M\ln2,\qquad d=M,\qquad
K_\ell=\frac{MR\ln R}{2(R-1)},\qquad
s\Lambda=K_s=\frac{M\ln R}{2(R-1)} .
$$

## 6　两个极限和联合量级

对任意总变差为 $v$ 的二元分布 $p,q$，记 $F=\sum_i\sqrt{p_iq_i}$。对数凹性给出 $D_{\rm KL}(p\Vert q)\ge-2\ln F$，对 $|\sqrt p-\sqrt q|(\sqrt p+\sqrt q)$ 用 Cauchy–Schwarz 得 $v^2\le1-F^2$。取二元参数 $1,1-v$ 作上界，故

$$
-\ln[4\varepsilon(1-\varepsilon)]
\le D_*\le-\ln(2\varepsilon).
$$

令 $\rho=\ln R$。当 $\rho\downarrow0$ 时，$C_+\sim C_-\sim\rho^2/2$、$d_1\sim\rho/e$、$R\rho/(R-1)\to1$。将第 3、4 节与第 5 节合用，得到下表。表中的量级指达到目标时**各项资源各自的下确界**，而上界可由同一个构造同时实现。

| 极限 | $B$、$n$、$K_\ell$、$s\Lambda$ 各自的必要且充分量级 |
| --- | --- |
| 固定 $0<\varepsilon<1/2$，$R\downarrow1$ | $\Theta(1/\ln^2R)$ |
| 固定 $R>1$，$\varepsilon\downarrow0$ | $\Theta(\ln(1/\varepsilon))$ |
| $R\downarrow1$ 且 $\varepsilon\downarrow0$ | $\Theta(\ln(1/\varepsilon)/\ln^2R)$ |

最后一行不限制两个极限的相对速度。更一般地，固定 $R_0>1$ 和 $0<\varepsilon_0<1/2$，在 $1<R\le R_0$、$0<\varepsilon\le\varepsilon_0$ 上，第三行的双边常数只需依赖 $R_0,\varepsilon_0$。这些界不包括装置制造、读出与重置损耗，也不把期望跳数解释为每次运行的硬上限。
