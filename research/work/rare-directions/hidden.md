# 自治平衡系统可以隐藏任意多次跳跃吗

## U1　结论与新假设

在[每跳都计的自治问题](auto.md)中，加入可以任意往返的隐蔽通道。允许平行通道，事先选定哪些通道计数，反向通道的选择必须一致。计数通道正向记 $+1$、反向记 $-1$。其他跳跃不计分，也不计入活动预算。允许它们改变未来的等待时间和方向。**状态、通道选择、评分和速率都不随时刻改变。** 整台机器从平衡分布 $\pi$ 开始，各对通道满足详细平衡，包括未计数的通道。每个状态的总离开率至多为 1。

把每条轨迹最初 $n$ 次计数全为正、且都在确定时刻 $T$ 前完成的概率记为 $P$。设 $P\ge p_*\in(0,1)$，记 $K_*=\ln(1/p_*)$，$B=\mathbb E N_T$。每个 $n$ 可另选有限状态数和参数。则各自在这个更大类别内取下确界，仍有

$$
\boxed{\begin{aligned}
\ln B_{\min}&=(n-1)\ln(n/K_*)+\ln\ln n+O(1),\\
\ln T_{\min}&=n\ln(n/K_*)+\ln\ln n+O(1).
\end{aligned}}
\tag{U1}
$$

上界直接引用[全计数路径](auto.md)，它属于这里的允许类别。新工作是下界。隐藏跳跃会使距离第一次计数的时间偏离单一指数分布，还会改变两次计数之间的内部状态。下面用两次不同的可逆性估计解决这两个问题。

## U2　让未计数的过程一直运行

仅保留 $\pi_i>0$ 的状态。记正计数率矩阵为 $C$，正负计数的总出率分别为 $a_i,b_i$，即 $a_i=\sum_j C_{ij}$ 且 $\sum_i\pi_i C_{ij}=\pi_j b_j$。令

$$
D=\operatorname{diag}(a_i+b_i),\qquad
A=\sum_i\pi_i(a_i+b_i)=2\sum_i\pi_i b_i,\qquad B=AT.
$$

未计数跳跃单独构成生成元 $L$，置 $H=D-L$。在内积 $\langle u,v\rangle=\sum_i\pi_i u_i v_i$ 下，$H$ 自伴、半正定。矩阵 $e^{-sH}$ 给出经过 $s$ 时间仍未计数且处于各个状态的概率。这个解释直接来自把每个计数视为被移出系统的演化方程。即使某个连通分量从来不计数，表达式也成立。

令 $u_m(i)$ 是从状态 $i$ 开始、去掉截止限制后，能完成最初 $m$ 次计数且全为正的概率。置 $u_0=\mathbf 1$。按第一跳分解可得

$$
Hu_m=Cu_{m-1}\qquad(m\ge1).
\tag{U2}
$$

从不产生计数的分量取 $u_m=0$，无需假定 $H$ 可逆。

取 $\alpha>2$，记 $X_m=\sum_i\pi_i a_i u_m(i)^\alpha$ 和 $Y_m=\sum_i\pi_i b_i u_m(i)^\alpha$。用 $u_m^{\alpha-1}$ 乘式 (U2) 并积分。对于非负函数 $u$，

$$
\langle u^{\alpha-1},-Lu\rangle=
\tfrac12\sum_{i\ne j}\pi_i L_{ij}
(u_i^{\alpha-1}-u_j^{\alpha-1})(u_i-u_j)\ge0 .
$$

对正向流量 $\pi_i C_{ij}$ 用 Hölder 不等式，

$$
X_m+Y_m\le\langle u_m^{\alpha-1},Cu_{m-1}\rangle
\le X_m^{1-1/\alpha}Y_{m-1}^{1/\alpha}.
$$

若 $Y_m>0$，取 $z=X_m/Y_m$，得到 $Y_m\le z^{\alpha-1}(1+z)^{-\alpha}Y_{m-1}$。系数的最大值在 $z=\alpha-1$ 达到。若 $Y_m=0$，递推不等式直接成立。因此对任意 $\alpha>1$ 均有

$$
Y_m\le c_\alpha^m A/2,\qquad
c_\alpha=\frac{(\alpha-1)^{\alpha-1}}{\alpha^\alpha}.
\tag{U3}
$$

## U3　第一次计数受时限约束

记 $s(t)=\langle\mathbf1,e^{-tH}\mathbf1\rangle$，$d=s(T)$，$g=\int_0^T e^{-tH}\mathbf1\,dt$。按第一计数的时间、出发点和落点分解，只保留对第一次计数的时限要求。由自伴性及 Hölder 不等式，

$$
P\le\langle g,Cu_{n-1}\rangle,\qquad
P^\alpha\le Y_{n-1}
\left(\sum_i\pi_i a_i g_i^{1+\varepsilon}\right)^{\alpha-1},
\qquad \varepsilon=\frac1{\alpha-1}.
\tag{U4}
$$

把第一计数在时限内且为正的概率记作 $M=\sum_i\pi_i a_i g_i$。第一计数为负的概率是 $\sum_i\pi_i b_i g_i$。总离开率至多 1，因而从任何状态出发，在 $t$ 内完全没有跳的概率至少为 $e^{-t}$，得到 $g_i\ge 1-e^{-T}$。由 $T\ge B\ge np_*$，当 $n$ 充分大时

$$
M\le1-d-A/4.
\tag{U5}
$$

再用一次 Hölder 不等式，结合 $Hg=\mathbf1-e^{-TH}\mathbf1$，

$$
\left(\sum_i\pi_i a_i g_i^{1+\varepsilon}\right)^{\alpha-1}
\le M^{\alpha-2}\sum_i\pi_i a_i g_i^2
\le M^{\alpha-2}\langle g,Hg\rangle
\le M^{\alpha-2}\langle g,\mathbf1\rangle.
$$

由于 $H$ 自伴半正定，$s(t)$ 是有限个 $e^{-\lambda t}$ 的凸组合，$\lambda\ge0$。因此 $s(t)\le d^{t/T}$（对 $x^{t/T}$ 用凹性）。这里 $0<d<1$，因为有限时间内可能完全不动，且任务有正成功率。故

$$
\langle g,\mathbf1\rangle\le T\frac{1-d}{\ln(1/d)}
\le T\min\{1,1/\ln(1/d)\}.
$$

若 $d\le\alpha^{-1/2}$，最后的最小值至多 $2/\ln\alpha$。若 $d>\alpha^{-1/2}$，式 (U5) 提供的因子 $e^{-(\alpha-2)d}$ 已经更小。无论哪一种情况，在充分大的 $\alpha$ 下均有

$$
\boxed{\displaystyle
P^\alpha\le C_0\frac{B\,c_\alpha^{n-1}}{\ln\alpha}
e^{-(\alpha-2)A/4}}
\tag{U6}
$$

其中 $C_0$ 是绝对常数。额外的 $\ln\alpha$ 来自第一次计数未能按时发生的概率。负向首计数的损失还保留在右边的指数因子里。

## U4　把概率界换成两项代价

对 $B$，把式 (U6) 中最后的指数上界为 1。对 $T$，代入 $B=AT$，再用 $A e^{-(\alpha-2)A/4}\le4/[e(\alpha-2)]$。取 $\alpha=n/K_*$，有

$$
\ln\!\left(p_*^\alpha c_\alpha^{-(n-1)}\right)
=-n+(n-1)\left[\ln\alpha+(\alpha-1)\ln(1+1/(\alpha-1))\right]
=(n-1)\ln(n/K_*)+O(1).
$$

于是计数下界多出 $\ln\ln n$，时间下界还需增加 $\ln n$，即式 (U1) 的两个下界。

和[预定时变程序](ladder.md)对照，即便同相跳跃全部免计，自治平衡系统也需要多付与 $\ln n$ 同阶的计数倍数、与 $n\ln n$ 同阶的时间倍数。这一差距以整台机器处于详细平衡为前提。若另有外部时序，或控制器自身有不可逆动力学，式 (U2) 与谱估计都需重新验证。

## U5　保留未计数概率，求出计数下界的前因子

上面把 $\langle g,Hg\rangle$ 换成 $\langle g,\mathbf1\rangle$ 损失了一项。现在用 $H$ 的谱分解保留它。令随机变量 $\Lambda$ 以相应的谱权重取 $H$ 的各个特征值，权重为常数向量在该特征空间的投影长度平方。记 $V=e^{-T\Lambda}$，则 $\mathbb E V=d$ 且

$$
\langle g,Hg\rangle=T\mathbb E f(V),\qquad
f(y)=\frac{(1-y)^2}{\ln(1/y)}
=(1-y)\int_0^1 y^s\,ds,\qquad f(1)=0.
$$

对 $0\le s\le1$，$(1-y)y^s$ 的二阶导数为 $s(s-1)(1-y)y^{s-2}-2sy^{s-1}\le0$。所以 $f$ 凹，得到

$$
\langle g,Hg\rangle\le T\frac{(1-d)^2}{\ln(1/d)} .
\tag{U7}
$$

在式 (U4) 后用 $M\le1-d$、式 (U7) 和式 (U3)，得到对任意 $n\ge1$、$\alpha\ge2$ 成立的有限样本界

$$
P^\alpha\le \frac B2 c_\alpha^{n-1}\frac{(1-d)^\alpha}{\ln(1/d)},\qquad
B\ge\frac{2p_*^\alpha c_\alpha^{1-n}}{m(\alpha)},\qquad
m(\alpha)=\max_{x>0}\frac{(1-e^{-x})^\alpha}{x}.
\tag{U8}
$$

当 $\alpha=2$ 时，式 (U4) 后的第一次幂估计直接取二阶矩，无需再做插值。式 (U8) 对计数预算本身无需规定速率上限。

最大点 $x_\alpha$ 是 $e^x-1=\alpha x$ 唯一的正根。当 $\alpha$ 充分大，根在 $\ln\alpha$ 和 $2\ln\alpha$ 之间，代回方程得 $x_\alpha=\ln\alpha+O(\ln\ln\alpha)$ 及 $\alpha e^{-x_\alpha}\to0$。于是 $m(\alpha)\sim1/\ln\alpha$。取 $\alpha=n/K_*$ 代入，并保留 U4 展开的常数项，

$$
(\alpha-1)\ln(1+1/(\alpha-1))=1-\frac{1}{2\alpha}+O(\alpha^{-2}),
\qquad
\liminf_{n\to\infty}\frac{B}{2 e^{-1-K_*/2}(n/K_*)^{n-1}\ln n}\ge1 .
\tag{U9}
$$

[全计数自治构造](auto.md)给出匹配的上界，所以允许隐藏跃迁仍无法改善这个前因子。式 (U7) 也保留了首次计数时间的有限样本信息，可进一步用于时间预算。
