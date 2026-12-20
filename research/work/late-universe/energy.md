# H　如果只知道最初给了多少能量？

[D2](late.md) 固定两个态，没说对所有态统一多久。[F4](copies.md) 和 [G2](tails.md) 的速度依赖分布。现在允许每个开机日重新挑最难遗忘的态，但对它加一个统一的能量约束。

只用辅助平直真空 Fock 表示，记 $\mathsf H=d\Gamma(|\mathbf k|)$ 为扣掉真空后的非负能量。它是**共形场的平直时间生成元**，不等于宇宙的总引力能量。取 $\beta>0$，只限 $\operatorname{tr}(\rho \mathsf H^\beta)\le E^\beta$。对于 $x=dE\downarrow0$，
$$
 \sup_\rho D_{dO}(\rho,\omega_0)=
 \begin{cases}
 \Theta(x^{\beta/2}) & 0<\beta<2,\\
 \Theta(x\sqrt{\ln(1/x)}) &\beta=2,\\
 \Theta(x)&\beta>2.
 \end{cases}
$$
$O=D_1$ 或 $V_1$。下面给出直接证明。相关背景有 [Dybalski 的低能量相空间研究](https://arxiv.org/abs/0706.4049)。这里需控制的是所有范数不超过一的局域算符。按 E1 缩放，单粒子动量由 $\mathbf k$ 变为 $d\mathbf k$，二次量子化后限制变成单位区域上的 $\langle\mathsf H^\beta\rangle\le x^\beta$。

## H1　任意局域算符在低能量子空间上的一致界

记 $P_\lambda=1_{[0,\lambda]}(\mathsf H)$，$0<\lambda\le1$。断言
$$
 \|P_\lambda(A-\omega_0(A)I)P_\lambda\|\le C_O\lambda\|A\|,\qquad A\in\mathcal M(O).
$$

**第一步。** 先取有限个局域 Weyl 算符的线性组合。单粒子空间用 $d^3 k$，$h_f(\mathbf k)=\widehat f(k,\mathbf k)/\sqrt{2k(2\pi)^3}$，$k=|\mathbf k|$。指数向量 $e(z)=\bigoplus_{n\ge0}z^{\otimes n}/\sqrt{n!}$。定义
$$
 F_A(z,w)=e^{-\langle z,w\rangle}\langle e(z),A e(w)\rangle .
$$
它在 $\bar z,w$ 上整，绝对值至多 $\|A\|\exp((\|z\|+\|w\|)^2/2)$。对于 $W(f)$，此式等于
$$
 \omega_0(W(f))\exp(i\langle z,h_f\rangle+i\langle h_f,w\rangle).
$$
按 $\bar z,w$ 求 $m,n$ 次导数得正规序核 $K_{mn}$。对单个 $W$ 它就是真空期望乘 $m$ 个 $i h_f(\mathbf k)$ 和 $n$ 个 $i\overline{h_f(\mathbf k)}$ 的乘积。

**第二步。** 对 $0<k\le1$，作为实 $f$ 的函数，$h_f(\mathbf k)$ 的实部和虚部来自余弦、正弦平面波。按 E1 的局域柯西截断，二者的实对偶范数至多 $C_O/\sqrt k$，故各自可写成 $\operatorname{Re}\langle z,h_f\rangle$，$\|z\|\le C_O/\sqrt k$。实部是两个线性项之和的一半。因而 $h_f(\mathbf k)$ 或其共轭都可由
$\langle z',h_f\rangle+\langle h_f,w'\rangle$
实现，两向量范数均至多 $C'_O/\sqrt k$，与 $f$ 无关。可分别选择 $\bar z',w'$ 的复系数，因为它们是独立变量。

令 $j=m+n\ge1$。每个动量按上述方法放一个独立复方向，沿这些方向取混合一阶导数，就得到 $K_{mn}$ 在指定动量的值。用半径 $\sqrt{k_i/j}$ 的多圆盘，盘内 $\|z\|+\|w\|\le C\sqrt j$。Cauchy 估计给出
$$
 |K_{mn}|\le\|A\| C^j j^{j/2}\prod_{i=1}^j k_i^{-1/2}.
$$
关键是右边只含整个算符的范数，不含线性组合系数的绝对值之和。

**第三步。** 对能量至多 $\lambda$ 的有限粒子单位向量 $\xi,\zeta$，正规序矩阵元是各核与
$\langle a(\mathbf k_1)\cdots a(\mathbf k_m)\xi,a(\mathbf p_1)\cdots a(\mathbf p_n)\zeta\rangle$
配对再除以 $m!n!$ 求和。这一式从上面的单 Weyl 指数展开按粒子数取系数即得，在有限粒子之间仅有限项。每个动量都至多 $\lambda$。有
$$
 \int \prod_i k_i\,\|a(\mathbf k_1)\cdots a(\mathbf k_m)\xi\|^2\prod_i d^3k_i
 \le \langle\xi,\mathsf H^m\xi\rangle\le\lambda^m .
$$
第一步是只加总不同粒子的有序选择，允许重复选择会得到总能量的 $m$ 次方。再由 $\int_{k\le\lambda} k^{-2}d^3k=4\pi\lambda$ 和柯西不等式，左右两边分别至多付常数倍幂 $\lambda^m,\lambda^n$。去掉零阶真空期望后，总和被
$$
 \|A\|\sum_{j\ge1}(C'\lambda)^j j^{j/2}2^j/j!\le C''\lambda\|A\|
$$
控制。粒子数截断与能量投影对易，有限粒子向量稠密。Weyl 有限和范数稠密于所生成的代数，再由 Kaplansky 稠密性传到冯诺依曼闭包。H1 得证。对 $(A-\omega_0(A)I)\otimes I_{\rm aux}$ 与 $P_\lambda\otimes I_{\rm aux}$，压缩范数不变，足供下文纯化。

## H2　为什么二阶矩会多出一个对数？

将态纯化，按 $[0,x]$、$(2^{j-1}x,2^jx]$ 到 $1$ 以及 $>1$ 分层，末个中间层可以截短。第 $j$ 层概率记为 $p_j$，上端量级 $\lambda_j=2^jx$。对 $A-\omega_0(A)I$，每一交叉项归给能量较高的一层。将所有比这层低的分量**先合并成一个向量**，其范数至多一。H1 使本层代价至多 $C\lambda_j\sqrt{p_j}$。首层至多 $Cx$，高于一的部分至多 $C x^{\beta/2}$。中间各层由
$$
 \sum_j\lambda_j\sqrt{p_j}
 \le \left(\sum_j \lambda_j^\beta p_j\right)^{1/2}
      \left(\sum_j\lambda_j^{2-\beta}\right)^{1/2}
 \le 2^{\beta/2}x^{\beta/2}\left(\sum_j\lambda_j^{2-\beta}\right)^{1/2}
$$
控制。第二个和分别为有界、对数和 $O(x^{2-\beta})$，得到三种上界。

## H3　不需要很多粒子就能逼到这个量级

选固定实 $f\in C_c^\infty(O)$ 满足 $\int f\ne0$，取充分小常数 $k_0$，使球内 $|h_f|^2$ 上下皆为常数倍 $1/k$。令
$$
 I_x=\int_{x<k<k_0} k^{-\beta}|h_f|^2d^3 k,\qquad
 u_x=\frac{x^{\beta/2}}{2\sqrt{I_x}}1_{\{x<k<k_0\}}\,k^{-\beta}h_f .
$$
则 $\|u_x\|^2\le1/4$，能量 $\beta$ 阶矩为 $x^\beta/4$。取真空与一粒子叠加 $\sqrt{1-\|u_x\|^2}\,\Omega+u_x$。测 $\sin\chi(f)$，两对角项因粒子数宇称为零，交叉项绝对值为
$$
 2e^{-\|h_f\|^2/2}\sqrt{1-\|u_x\|^2}\,|\langle h_f,u_x\rangle|
 \asymp x^{\beta/2}\sqrt{I_x}.
$$
改成加一再除二就是效应。$I_x\asymp \int_x^{k_0} k^{1-\beta}dk$，给出每一行所需下界。硬截动量仍有紧动量支撑，位置波光滑。这一族态可依开机日改变。

## H4　固定态和最坏情形要分开

当 $0<\beta<2$ 且**固定**态有有限 $\beta$ 阶能量矩，可将 H2 的 $O(d^{\beta/2})$ 改为 $o(d^{\beta/2})$。在未缩放能量 $M$ 切开。低于 $M$ 的压缩代价至多 $CdM$。从 $dM$ 往上重新分层，含高能分量的项总代价至多
$C d^{\beta/2}(\operatorname{tr}\rho\,\mathsf H^\beta 1_{\{\mathsf H>M\}})^{1/2}$。
先固定 $M$ 令 $d\to0$，再令 $M\to\infty$。同法在 $\beta=2$ 时可得 $o(d\sqrt{\ln(1/d)})$。只限平均能量时，最坏情形的平方根来自允许少量振幅处在很高能量上，不等于每一份固定历史都按平方根衰减。
