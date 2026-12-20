# 始终只数一条固定边，三态够不够？

## 1　结论与范围

取[累计平均熵产模型](../infinite-change/dissipation.md)。物理状态只有 $C,D,U$，允许任意预先给定、可测、局部有界的时变跳率。所有 $C\to D$ 都得 $+1$，所有 $D\to C$ 都得 $-1$，其他跳跃得零。状态名和分数固定。不许换时段筛选，也不在同一对状态的平行通道中有选择地计数。若通道全部合并计数，对数和不等式保证合并后的平均熵产不增加。

令 $p_i(t)$ 为原过程的概率。每条无向边选一向 $i\to j$，记

$$
a=p_i k_{ij},\quad b=p_j k_{ji},\quad A=a+b,\quad J=a-b,\qquad
\Sigma=\int_0^\infty\sum_{i<j} J\ln(a/b)\,dt<\infty .
$$

两向流均为零的项取零。令 $N(t)$ 为计数，$S(t)$ 为得分，$\tau_n$ 为第 n 个计数时刻，未达到取无穷。存在只依赖 $\Sigma$ 和下文固定截断函数的常数，使每个确定终点 T 都满足

$$
\mathbb E |S(T\wedge\tau_n)|\ \le\ C_\Sigma n^{3/4}. \tag{1}
$$

故几乎必然在计数无穷的轨迹上 $S(\tau_n)/n\to0$。这里不设任何状态占据的统一正下限。两态可补一个孤立态。结合[四态构造](four.md)，使上述收敛失效的最小物理状态数恰为四。

## 2　三种质量及其耗散

取 $\lambda=n^{3/4}$，$g(z)=\max(-1,\min(1,z/\lambda))$。除了 p，再跟踪

$$
Q_i=\Pr(t<\tau_n, X_t=i),\qquad
q_i=\mathbb E[g(S(t))\,1_{\{t<\tau_n,X_t=i\}}],\qquad
\rho_i=Q_i/p_i,\quad r_i=q_i/p_i .
$$

若 $p_i=0$，两个比值都取零。总有 $|r_i|\le\rho_i\le1$。以列生成元 L 记主方程，存在源项

$$
p'=Lp,\qquad Q'=LQ+v,\qquad q'=Lq+u,\qquad
\int\|v\|_1\le1,\quad\int\|u\|_1\le K:=1+n/\lambda .
$$

这里及下文无上限的积分均覆盖 $[0,\infty)$。Q 在第 n 跳移除进入终点的质量，累计至多 1。q 在此前的每一计数跳额外改动权重至多 $1/\lambda$，第 n 跳时移除旧权重至多 1。固定有限 n 时，可直接对附加计数和分数的有限链写前向方程。p 始终不冻结。

若 $w_i=p_i z_i$ 且 $w'=Lw+e$，$|z_i|\le1$，则

$$
\left(\sum_i p_i z_i^2\right)'=-\sum_{i<j} A(z_i-z_j)^2+2\sum_i z_i e_i .
$$

这是对 $w_i^2/p_i$ 求导后按边合并。初始 $\rho_i=1$ 在 p 的支撑上成立，初始 $r_i=0$，于是

$$
\int\sum A(\Delta\rho)^2\le3,\qquad
\int\sum A(\Delta r)^2\le2K,\qquad
\int\sum J^2/A\le\Sigma. \tag{2}
$$

$\Delta$ 表示边两端之差，末式用 $(a-b)^2/(a+b)\le(a-b)\ln(a/b)$，$0/0$ 取零。

所有含比值的求导都可以在闭锥 $|q|\le Q\le p$ 上进行。形如 $p\Phi(q/p,Q/p)$ 的函数在原点取零。若 $\Phi$ 在 $|r|\le\rho\le1$ 上有界且有界可微，则此函数在锥上 Lipschitz，沿绝对连续路径仍绝对连续。$p_i=0$ 的时刻几乎处处对应三种质量的导数均为零，且没有非零入流。下文各式只需几乎处处成立。

## 3　把问题化成一个带符号的流量积分

设 $F(z)=\int_0^z g(w)\,dw$，则 $F(z)\ge |z|-\lambda/2$，且 $F(z+f)-F(z)\le g(z)f+f^2/(2\lambda)$。沿跳跃累加，包含第 n 跳。将线性项用跳前条件速率取期望，得

$$
\mathbb E|S(T\wedge\tau_n)|
\le\frac{\lambda}{2}+\frac{n}{2\lambda}
+\int_0^T (a r_C-b r_D)\,dt , \tag{3}
$$

此处 $a=p_Ck_{CD}, b=p_Dk_{DC}$。关键在于保留积分的符号。

取 $d=n^{-1/4}/16$。只算到 $T_0$，即 T 与 $\sum_i Q_i$ 首次降至 $16d$ 的时刻中较早者。若没有降到该值，取 $T_0=T$。若 $T_0<T$，其后最多还有 $16dn$ 的期望计数，因为只有未走满的路径还可进入积分。故 (3) 的尾部绝对值不超过 $16dn$。在 $[0,T_0]$ 上总有 $\sum Q_i\ge16d$。

记高存活区 $B=\{t\le T_0:\max(\rho_C,\rho_D)\ge d\}$。未走满前的期望计数满足 $\int(a\rho_C+b\rho_D)\le n$。在 B 内，令 c 为存活比至少 d 的一端的出发流，则 $A\le2c+|J|$，故 $A\le4c+J^2/A$。于是

$$
\int_B A\le 4n/d+\Sigma=:M,\qquad
\int_B \big(|a r_C-b r_D|+|a\rho_C-b\rho_D|+A|\Delta\rho|\big)
\le C\sqrt M\,(\sqrt K+1+\sqrt\Sigma). \tag{4}
$$

第二式用 $|az_C-bz_D|\le A|\Delta z|+|J|$、(2) 和柯西不等式。下文 C 均表示与 n、T、动力学无关的数值常数，允许逐行改变。

## 4　低存活区的势函数

令 $\chi(x)$ 在 $x\le d$ 时为 1，在 $x\ge2d$ 时为 0。令 $H(x)$ 在 $x\le4d$ 时为 0，在 $x\ge8d$ 时为 1。中间单调过渡，两函数取值在 $[0,1]$，一阶导数至多 $C/d$，一阶导数的 Lipschitz 常数至多 $C/d^2$。例如把过渡区缩放到 $[0,1]$ 后用 $3z^2-2z^3$ 或其补函数。

设

$$
\Phi(r,\rho)=r\chi(\rho),\quad Z_i=p_i\Phi(r_i,\rho_i)=q_i\chi(\rho_i),\qquad
V=Z_D+H(Q_C)Z_U .
$$

由于 $|r|\le\rho$，$\Phi$ 的一阶导数有统一常数界，梯度 Lipschitz 常数至多 $C/d$。$Z_i$ 对 $(p_i,q_i,Q_i)$ 的三个偏导分别为 $-r_i\rho_i\chi'_i,\ \chi_i,\ r_i\chi'_i$，其中 $\chi_i=\chi(\rho_i)$。它们也有统一常数界。$|Z_i|\le2d$，故 $|H'(Q_C) Z_U|\le C$。从而所有 u、v 源项在 V 的导数中累计绝对贡献至多 $C(K+1)$。余下的齐次项逐边处理。

**计数边 $C,D$。** 它对 $Z_D'$ 的贡献恰为

$$
\chi_D(a r_C-b r_D)+r_D\chi'_D\,a(\rho_C-\rho_D).
$$

第二项和第一项中把 $\chi_D$ 换成 1 的差，仅在 B 内出现。对 $H(Q_C)$ 求导另产生 $H'(Q_C)Z_U (b\rho_D-a\rho_C)$，也仅在 B 内出现，因为 $Q_C\ge4d$ 蕴含 $\rho_C\ge4d$。这些误差的积分由 (4) 控制。计数边不直接改变 $Z_U$。

**非计数边 $U,C$。** 若贡献不为零，必有 $Q_C\ge4d$ 和 $\rho_U\le2d$。因 $\rho_C\ge Q_C$，两端存活比至少相差 $2d$。在这部分时间上，(2) 给出该边的 $\int A\le3/(2d)^2$。V 的梯度有界，故绝对贡献至多 $C/d^2$。

**非计数边 $U,D$。** 这条边不改变 $Q_C$。当 $H(Q_C)<1$ 时，$Q_U+Q_D\ge8d$。若有贡献，则至少一端 $\rho_i\le2d$，另一端存活质量至少 $6d$，于是仍可用 (2) 将绝对贡献限制在 $C/d^2$ 内。

当 $H(Q_C)=1$ 时，两端共用同一个函数 $\Phi$。设 $z_i=(r_i,\rho_i)$，一向流量 a 从 i 到 j 对 $Z_i+Z_j$ 的导数贡献是

$$
a\big[\Phi(z_j)+\nabla\Phi(z_j)\cdot(z_i-z_j)-\Phi(z_i)\big].
$$

一阶项恰好抵消。按梯度的 Lipschitz 界，其绝对值至多 $Ca\|z_i-z_j\|^2/d$。反向同理。两向相加、积分后，(2) 给出至多 $C(K+1)/d$。

至此，除去目标积分，$V'$ 中所有项都已估计。$|V|\le4d$，故

$$
\left|\int_0^{T_0}(a r_C-b r_D)\,dt\right|
\le C\left[d+K+1+\sqrt M(\sqrt K+1+\sqrt\Sigma)
+\frac1{d^2}+\frac{K+1}{d}\right]. \tag{5}
$$

代入 $d=n^{-1/4}/16,\ K=1+n^{1/4},\ M=64n^{5/4}+\Sigma$，(3) 的两项、尾部 $16dn$ 和 (5) 全都不超过 $C_\Sigma n^{3/4}$，证得 (1)。

## 5　从期望到路径

令 $T\to\infty$。对固定 n，截停得分有极限、绝对值至多 n。于是对任意 $\epsilon>0$，

$$
\Pr\{\tau_n<\infty,\ |S(\tau_n)|>\epsilon n\}\le C_\Sigma/(\epsilon n^{1/4}).
$$

沿 $n=j^8$ 应用第一 Borel–Cantelli 引理，再对可数个正有理 $\epsilon$ 取交。相邻子列的间距为 $o(j^8)$，每跳的绝对得分为 1，即得所有计数位的几乎必然收敛。

若有多条**固定**边，每条以**固定**反对称系数计分，分母按这些边的总跳数计算，可对每条边分别使用结论。只走有限次的边贡献趋零，走无限次的边按各自频数加权后也趋零。不能由此放开计数时段或根据历史改变系数。

[three.py](three.py) 检验二次势、截断势逐边求导、同函数一阶消去、存活比区间划分及短时域的停机源项。有限算例用于检查代数和指标，收敛性依据以上估计。
