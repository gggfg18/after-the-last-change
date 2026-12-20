# H　只有有限个复关联数，能把读数代价算到多准

## H1　相位折回后，虚部还告诉我们什么

**重返本版 A6–A8。** 仍然在有限维正温吉布斯态上，按完备正交投影 $\{Q_j\}$ 做 Lüders 读取。把读取前后被测系统的平均能量增量写成 $E=\tau\Delta E/\hbar$，取 $b=\beta\hbar/\tau>0$，$t(x)=\tanh(bx/2)$。本篇撤去全部矩为实数的要求，输入为
$$
 C_r=\sum_j\operatorname{tr}(\gamma Q_j\alpha_{r\tau}(Q_j)),\qquad r=1,\ldots,M .
$$
对不相容的读数，这些复数需要额外的物理资料，不能拿两次测量答案相同的频率代替。

直接引用 A7 的有向能量对。把相同正能差 $x=(E_k-E_i)\tau/\hbar>0$ 的双向权重合并为 $c_x$，去掉零权重。记 $c_0=1-\sum_{x>0}c_x$，则
$$
 E=\sum_{x>0}c_x x t(x),\qquad
 C_r=c_0+\sum_{x>0}c_x\{\cos(rx)+i\,t(x)\sin(rx)\}.
$$
写 $\theta=x\bmod 2\pi$。沿用 A3 式的偶函数 $f$，增加奇函数 $g$，两者按 $2\pi$ 周期延拓。
$$
 \begin{aligned}
 f(\theta)&=\pi\frac{\cosh(\pi b)-\cosh(b(\pi-\theta))}{\sinh(\pi b)},\\
 g(\theta)&=\theta-\pi+\pi\frac{\sinh(b(\theta-\pi))}{\sinh(\pi b)}
 \quad(0<\theta<2\pi),\qquad g(0)=0 .
 \end{aligned}
$$
在内部 $g(\theta)=\theta-f(\theta)/t(\theta)$。由 $f\ge0$ 和 $t$ 递增，
$$
 x t(x)\ge f(\theta)+t(x)g(\theta)+(x-\theta)t(x).
$$
$\theta=0$ 时也成立。因此 A7 的折回相位概率测度 $\mu$ 给出 $E\ge\int(f+g)\,d\mu$。全部有权正能差严格小于 $2\pi$ 时等号成立。实矩情形奇函数积分为零，回到 A3 式。

只有前 $M\ge1$ 个矩时可用下式，不需要判断剩余矩的实性。
$$
 \begin{aligned}
 L_r&=\frac{2b(1-\operatorname{Re} C_r)}{b^2+r^2}
 -\left(\frac2r+\frac{2r}{b^2+r^2}\right)\operatorname{Im} C_r,\\
 E&\ge\sum_{r=1}^M\left(L_r+\frac4{M+1}\operatorname{Im} C_r\right)
       -\frac{b^2}{M^2}-\frac{4b}{M+1}.
 \end{aligned} \tag{H1}
$$
由 A8，$f$ 的展开是 $2b(1-\cos(r\theta))/(b^2+r^2)$ 求和，截断只会降低右边。分解 $g=2(\theta-\pi)+h$，跳点处两项都取零。分部积分得连续奇函数 $h$ 的正弦系数 $2b^2/(r(r^2+b^2))$，截断误差至多 $b^2/M^2$。对第一项取 $M$ 阶 Fejér 平均，系数 $-4(1-r/(M+1))/r$。以
$$
 F_M(u)=\frac{1}{M+1}\left|\sum_{j=0}^M e^{iju}\right|^2
$$
记 Fejér 核。由求导和 $\theta=\pi$ 处的值，平均减原函数的误差为 $2\int_\theta^\pi F_M(u)\,du$。在 $0<\theta<\pi$ 至多为 $\min(2\pi,8/((M+1)\theta))$，后项用 $F_M(u)\le[(M+1)\sin^2(u/2)]^{-1}$ 积分得到。另一半误差非正。若 $x=\theta$，乘 $t(x)\le b\theta/2$ 后损失至多 $4b/(M+1)$。若 $x>\theta$，额外的 $(x-\theta)t(x)$ 已经覆盖损失。合并即得式 H1。

## H2　从任意长度的关联表取出一个特征值

**重返 H1。** 改成对所有已知阶数共同加权。令 $K(u)=1+2\sum_{r=1}^M v_r\cos(ru)$ 处处非负，$v_r$ 为实数。对单个能差 $x>0$ 记
$$
 w_x(u)=1+\frac{\sinh(b(u-x/2))}{\sinh(bx/2)},\qquad
 \ell_r(x)=\frac{2b(1-\cos(rx))}{b^2+r^2}
 -\left(\frac2r+\frac{2r}{b^2+r^2}\right)t(x)\sin(rx).
$$
有一个精确的正余项恒等式
$$
 x t(x)-\sum_{r=1}^M v_r\ell_r(x)
 =t(x)\int_0^x w_x(u)K(u)\,du\ge0 . \tag{H2}
$$
确实 $w_x$ 从零增到二，积分为 $x$。函数 $w_x-1$ 的二阶导为自身乘 $b^2$，两个端点的导数均为 $b/t(x)$。分部积分两次即有
$$
 \int_0^x(w_x(u)-1)\cos(ru)\,du
 =\frac{r\sin(rx)-b(1-\cos(rx))/t(x)}{b^2+r^2}.
$$
这就给出 H2。按 $c_x$ 求和，$E\ge\sum_r v_rL_r$，其中 $L_r$ 如 H1。

现在取实单位向量 $a=(a_0,\ldots,a_M)$，令 $K(u)=|\sum_{j=0}^M a_j e^{iju}|^2$。设 $D_M$ 为实对称 Toeplitz 矩阵，下标从零至 $M$，对角元为零，非对角元为 $L_{|j-k|}/2$。由 $v_r=\sum_{j=0}^{M-r}a_j a_{j+r}$ 得
$$
 \boxed{E\ge\lambda_{\max}(D_M)\ge0 .} \tag{H3}
$$
最大特征值恰是这些平方核给出的最佳下界。多给一项数据时旧向量末端补零即可，所以下界单调不减。若各个 $L_r$ 只知近似值、误差至多 $\eta_r$，可从所得特征值扣去 $\sum_{r=1}^M\eta_r$，因为 $|v_r|\le1$。式 H1、H3 和 A8 各自满足适用条件时，可取其中最大的下界。

## H3　有限表逼近真实增能的两种速度

**重返 H2。** 现在固定一个有限系统，假定所有有权正能差均严格小于 $2\pi$。若没有正能差贡献，$D_M=0$ 且 $E=0$。否则令 $X=\max\{x>0:c_x>0\}$。则
$$
 \boxed{E-\lambda_{\max}(D_M)=
 \begin{cases}
 \Theta(\sqrt M\,\tan^{2M}(X/4)),&0<X<\pi,\\
 \Theta(M^{-1}),&\pi\le X<2\pi .
 \end{cases}} \tag{H4}
$$
常数可依赖全部固定数据。这里讨论 H3 这一个下界的精度，未对所有可能的数据处理法主张最优。

由 H2，差值等于在上述平方核上最小化
$$
 \sum_{x>0}c_x t(x)\int_0^x w_x(u)K(u)\,du .
$$
每个 $w_x(u)/u$ 在 $[0,x]$ 连续延拓且严格为正。只取 $X$ 项给出下界，把所有积分放大到 $[0,X]$ 给出上界。因此在固定倍数内，只需求 $\int_0^X uK(u)\,du$ 的最小值。

先取 $\pi\le X<2\pi$。因为 $\int_0^\pi K=\pi$ 且 $K\le M+1$，在 $u\ge\pi/(2(M+1))$ 的半圈内至少有 $\pi/2$ 的质量，故下界为常数乘 $1/M$。反向取 $n=\lfloor M/2\rfloor+1$，用 $|\sum_{j=0}^{n-1} e^{iju}|^4$ 除以它在一圈上的平均。它是一个实系数多项式的模平方，次数合格。由系数卷积的平方和，分母为 $\Theta(n^3)$。在 $0<u\le X$ 上，归一化核至多是某个常数乘 $\min(n,1/(n^3u^4))$，分段积分即得 $O(1/M)$。

再取 $0<X<\pi$。写 $c=\cos X$，$y=\cos u$，$K(u)=P(y)$。$P$ 是在 $[-1,1]$ 非负、次数至多 $M$ 的多项式，满足
$$
 \int_{-1}^1\frac{P(y)}{\sqrt{1-y^2}}\,dy=\pi.
$$
因为 $u/\sin u$ 在 $[0,X]$ 内有正的上下界，目标积分与 $J=\int_c^1 P(y)\,dy$ 同阶。把 $[c,1]$ 映到 $[-1,1]$，置
$$
 z(y)=\frac{2y-1-c}{1-c},\qquad
 R(y)=-z(y)+\sqrt{z(y)^2-1}\quad(-1\le y<c).
$$
$R_0=R(-1)=\cot^2(X/4)>1$，$R$ 严格递减，$\ln R$ 在 $-1$ 附近的导数严格为负且有限。

为求下界，用第二类切比雪夫多项式展开 $P(y)=\sum_{j=0}^M A_j U_j(z(y))$。由 $U_j(\cos v)=\sin((j+1)v)/\sin v$ 和正弦正交性，
$$
 |A_j|\le\frac2\pi\int_{-1}^1 P(y(z))\,dz=\frac{4J}{\pi(1-c)} .
$$
在 $-1$ 的某个固定小邻域，$R(y)$ 一致大于一。由 $|U_j(z)|=(R^{j+1}-R^{-j-1})/(R-R^{-1})$，几何求和给出 $P(y)\le C J R_0^M e^{-\kappa M(y+1)}$，其中 $C,\kappa>0$。故该段对归一化积分的贡献至多为 $C' J R_0^M/\sqrt M$。其余区域存在 $1<R_1<R_0$ 使 $|U_j|\le(j+1)R_1^j$，由上式的有限几何和及区间内的正弦公式得到。该段积分至多为 $O(J(M+1)^2R_1^M)$，可吸收到前界里。于是 $J\ge c'\sqrt M\,R_0^{-M}$。

上界取 $m=\lfloor M/2\rfloor$，用第一类切比雪夫多项式 $T_m(z(y))^2$ 再归一化。它确属 H2 的平方核，因为 $e^{imu}T_m(z(\cos u))$ 是 $e^{iu}$ 的次数不超过 $2m$ 的实系数多项式。未归一化的 $J$ 至多为 $1-c$。在 $-1\le y\le-1+1/M$ 上，充分大 $M$ 时 $|T_m|=(R^m+R^{-m})/2$ 至少为常数乘 $R_0^m$。故归一化所除的平均值至少为常数乘 $R_0^{2m}/\sqrt M$，给出匹配上界。式 H4 得证。
