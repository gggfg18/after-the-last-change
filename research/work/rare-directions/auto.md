# P　自治平衡装置，前 n 步全对的代价

## P1　这次改了什么条件

沿用[梯形链第 1 节与第 5 节](ladder.md)的目标。要求固定截止时间 $T$ 前至少走完 $n$ 步，且最初 $n$ 步全得正分，成功概率至少为固定的 $p_*\in(0,1)$。所有设备都一直运行到 $T$，记 $B$ 为累计期望计数。本节取时间齐次的有限状态连续时间马尔可夫链，初始分布 $\pi$ 满足每条边详细平衡。所有跳都计数，分数为固定反对称的 $\pm1$，总离开率至多为 1。允许为不同的 $n$ 选择不同设备。另见[允许不计数的内部跳跃](hidden.md)。

时间表预先规定但可随时间改变的模型已有式 (L13)。这里去掉时间表，求两个独立下确界的等价式。置

$$
K_*=\ln(1/p_*),\qquad a_n=n/K_*,\qquad
C_n=2e^{-1-K_*/2}a_n^{n-1}\ln n .
$$

则

$$
\boxed{B_{\min}\sim C_n,\qquad T_{\min}\sim e\,a_n C_n.}
\tag{P1}
$$

符号 $\sim$ 表示比值趋于 1。**两个最优常数通常需要两种设计。** 更具体地，对任何成功概率合格的设备序列，若 $a_n B/T\to b\in[0,\infty)$，则

$$
\liminf B/C_n\ge e^b .
\tag{P2}
$$

对每个固定的 $b$ 都有一条只用 $n+1$ 个状态的链达到这个极限。取 $b=0$ 使计数最省，取 $b=1$ 使时间最省。第 P5 节另给出百步例子的非渐近证明。

## P2　嵌入跳链给出的精确不等式

只考虑 $\pi_i>0$ 的状态。记 $\lambda_i$ 为离开率，$A=\sum_i\pi_i\lambda_i=B/T>0$，$\mu_i=\pi_i\lambda_i/A$。在有跳跃的状态上用 $G_{ij}$ 表示下一跳为正且落到 $j$ 的条件概率。置 $u=G\mathbf 1$，$x_j=G^j\mathbf 1$，则 $x_j(i)$ 是从 $i$ 起接下来 $j$ 步全对、不限制用时的概率。无跳跃的状态以 $u=x_j=0$ 处理，$j\ge1$。由详细平衡和反对称评分，负分跳对应的核是关于 $\mu$ 的伴随 $G^*$，故

$$
G^*\mathbf 1=1-u\quad(\mu\text{ 几乎处处}),\qquad
\sum_i\mu_i u_i=1/2 .
$$

给定任意 $\alpha>1$，定义

$$
h(\alpha)=\max_{0\le x\le1}(1-x)x^{\alpha-1}
=\frac{(1-1/\alpha)^{\alpha-1}}{\alpha},\qquad
m(\alpha)=\max_{t>0}\frac{(1-e^{-t})^\alpha}{t}.
$$

对 $G$ 的每一非零行先归一化，再用 Jensen 不等式。设 $D_j=\sum_i\mu_i x_j(i)^\alpha/u_i^{\alpha-1}$，分母为零处该项取零。则 $D_1=1/2$，且

$$
D_j\le\sum_i\mu_i(G x_{j-1}^\alpha)_i
=\sum_i\mu_i(1-u_i)x_{j-1}(i)^\alpha
\le h(\alpha)D_{j-1}\quad (j\ge2).
$$

故 $D_n\le h(\alpha)^{n-1}/2$。单取 $\alpha=2$ 并用柯西不等式，即得

$$
\sum_i\mu_i x_n(i)\le\sqrt{D_n\sum_i\mu_i u_i}\le 2^{-n}.
\tag{P3}
$$

这里的起点分布按跳跃率加权，与随机时刻的平衡分布 $\pi$ 不同。

在 $i$ 处首跳等待时间和下一跳的方向相互独立，记 $t_i=\lambda_i T$。按时成功率至多为 $\sum_i\pi_i(1-e^{-t_i})x_n(i)$。对 $0\le d_i\le1$，用 Hölder 不等式分离 $D_n$，得到

$$
\begin{aligned}
\left[\sum_i\pi_i d_i(1-e^{-t_i})x_n(i)\right]^\alpha
&\le B D_n
\left[\sum_{t_i>0}\pi_i d_i^{\alpha/(\alpha-1)}u_i
\left(\frac{(1-e^{-t_i})^\alpha}{t_i}\right)^{1/(\alpha-1)}\right]^{\alpha-1}\\
&\le \tfrac B2 h(\alpha)^{n-1}m(\alpha)
\left(\sum_i\pi_i d_i\right)^{\alpha-1}.
\end{aligned}
$$

先取 $d_i=1$。再取 $d_i=1-\lambda_i$，由式 (P3) 知扣掉的成功质量至多为 $A2^{-n}$。于是

$$
\boxed{\begin{aligned}
B &\ge \frac{2p_*^\alpha}{m(\alpha)h(\alpha)^{n-1}},\\
B(1-A)^{\alpha-1}
&\ge\frac{2(p_*-A2^{-n})_+^\alpha}{m(\alpha)h(\alpha)^{n-1}},\\
T &\ge \frac{2(p_*-2^{-n})_+^\alpha}{m(\alpha)h(\alpha)^n}.
\end{aligned}}
\tag{P4}
$$

末行使用 $B=AT$ 和 $A(1-A)^{\alpha-1}\le h(\alpha)$。前两行使用同一设备的 $A$，不能把两个独立最优值之比代入。

## P3　常数从哪里来

函数 $(1-e^{-t})^\alpha/t$ 的唯一正极大点 $t_\alpha$ 满足 $e^{t_\alpha}=1+\alpha t_\alpha$，这由求导和指数函数严格凸性得到。对任意固定 $\varepsilon>0$，当 $\alpha$ 充分大时，根在 $\ln\alpha$ 与 $(1+\varepsilon)\ln\alpha$ 之间。因此 $t_\alpha\sim\ln\alpha$ 且 $\alpha e^{-t_\alpha}\to0$，给出 $m(\alpha)\sim1/\ln\alpha$。

选 $\alpha=a_n$，则 $p_*^{a_n}=e^{-n}$ 且

$$
\ln h(a_n)=-\ln a_n-1+\frac1{2a_n}+O(a_n^{-2}).
$$

代入式 (P4) 首行，右边为 $(1+o(1))C_n$。又因 $(1-2^{-n}/p_*)^{a_n}\to1$，末行下界为 $(1+o(1))e\,a_n C_n$。若 $a_n A\to b$，中间一行再给出式 (P2)。以上误差只依赖 $n,p_*$，不要求状态数一致有界。

## P4　只有最后两格一样重的链

状态为 $0,1,\ldots,n$，相位为格号模 3，每次向右得正分。取 $n\ge2$，$r\in(0,1)$，$\rho>1$。设

$$
Z=\sum_{i=0}^{n-2}\rho^i+\rho^{n-2},\quad
c=(1-r)/Z,\quad
\pi_0=r,\quad \pi_i=c\rho^{\min(i-1,n-2)}\quad(1\le i\le n).
$$

第 1 到第 $n-1$ 格向左率 $q=1/(1+\rho)$，向右率 $p=1-q$。第 0 格只向右，率 $k=qc/r$。第 $n$ 格只向左，率为 $p$。所有边详细平衡。下列设计均有 $k\le1$，故所有总离开率不超过 1。与[第 5.4 节的链](ladder.md)相比，最后一格回跳更快，允许倒数第二格有更大的质量。第 $n$ 次跳后再返回已不影响成绩。

取 $T=t/k+2n$，$W=\sum_{i=0}^{n-1}\rho^i$。用所有负分流量之和的两倍计算活动，得到

$$
A=2qcW,\qquad B=2rtW+2nA .
\tag{P5}
$$

只计最初位于第 0 格，首跳在 $t/k$ 前发生，后面连续 $n-1$ 次向右的成功轨迹。给定这些跳向，后面等待是 $n-1$ 个独立单位率指数变量。其和超过 $2n$ 的概率至多 $\epsilon_n=2^{n-1}e^{-n}$，用指数矩参数 $1/2$ 即得。成功概率因此至少为

$$
r(1-e^{-t})\,p^{n-1}(1-\epsilon_n).
\tag{P6}
$$

给定任意固定 $b\ge0$，取充分大的 $n$，置

$$
r=1-b/a_n-n^{-2},\qquad
t=\ln n+2\ln\ln n,\qquad
D=K_*+\ln[r(1-e^{-t})(1-\epsilon_n)],\qquad
\rho=(e^{D/(n-1)}-1)^{-1}.
$$

此时 $D=K_*-b/a_n+o(n^{-1})$，所以 $\rho>1$ 且式 (P6) 严格等于目标下限。由 $W\sim\rho^{n-1}$、$Z\sim2\rho^{n-2}$ 得 $A\sim1-r$，故 $a_n A\to b$。另由 $\ln(e^x-1)=\ln x+x/2+O(x^2)$，

$$
(n-1)\ln\rho=(n-1)\ln a_n-1+b-K_*/2+o(1).
$$

式 (P5) 给出 $B/C_n\to e^b$。当 $b>0$，还有 $T/(a_n C_n)\to e^b/b$。分别取 $b=0,1$ 即完成式 (P1) 的两个上界。一次实验的参数都固定，只有设计不同的实验时才改变它们。

## P5　最初一百步全对，成功率至少 95%

现在仅用有限数值。取 $n=100$，$p_*=19/20$。在上述自治全计数类内，

$$
\boxed{\begin{aligned}
3.976\times10^{326}&< B_{\min}<3.979\times10^{326},\\
2.098\times10^{330}&< T_{\min}<2.101\times10^{330}.
\end{aligned}}
\tag{P7}
$$

对计数和时间，上下界相对间隙分别小于 0.08% 和 0.15%。[允许未计数跃迁的联合下界式 (V2)](sharp.md)说明，自治平衡系统即使隐藏任意多内部跳跃，这两个区间仍然成立。[早先的百步例子](hundred.md)还讨论了更宽的含外部时序的设备类，不能把这里的自治下界直接移给那一类。

**下界的有理数证书。** 对式 (P4) 首行取 $\alpha=1933$，末行取 $\alpha=1952$。分别取 $s=9.8548,9.8657$，则 $1<s<t_\alpha$。只需检查 $e^s<1+\alpha s$，用指数级数加到第 64 项，再以上界 $s^{65}/[65!(1-s/66)]$ 覆盖余项。由极大点方程和 $x>1$ 时函数 $(1-1/(1+\alpha x))^\alpha/x$ 单调递减，

$$
m(\alpha)<\frac{(1-1/(1+\alpha s))^\alpha}{s}.
$$

将这个有理数代入式 (P4)，交叉相乘即可核验式 (P7) 左侧。

**两个上界的有理数证书。** 同用第 P4 节的 101 格路径。分别给出 $r,\rho,t$，以及通过指数级数前 65 项验证的 $e^t$ 下界。

| 优化量 | $r$ | $\rho$ | $t$ | $e^t$ 大于 |
|---|---|---|---|---|
| $B$ | $1-10^{-8}$ | 1931.556 | 9.855 | 19053 |
| $T$ | $1951/1952$ | 1951.052 | 9.865 | 19244 |

用 $\epsilon_{100}<10^{-8}$ 配合最后一列代入式 (P6)，两条链成功概率分别超过 0.950000034 和 0.950000033。用式 (P5) 及 $T=t/k+200$ 即得右侧界。整数运算和每条边的平衡检查见 [auto.py](auto.py)。这里的时间单位由速率上限定义，式 (P7) 没有给实际宇宙的年龄或设备制造所需的能量。
