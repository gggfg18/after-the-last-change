# P　两次投影检验的误差能被后续操作放大多少？

## P1　比较的误差与慢相位例子

沿用 [D1–D2](depth.md) 的闭系统、固定的可访问代数和定态。允许最多 $k\ge1$ 段等待，首个操作与末次读出都在内，共至多 $k+1$ 个操作位置。每条记录路径上的总等待至多 $B$，比较同一协议把每段等待都改成零的输出。记两种完整记录分布的总变差为 $\mathrm{TV}$。读者不直接获得时间戳。

在 $\rho,H$ 的共同本征基下，写 $\rho_j$ 为初始权重，$E_j$ 为能量，$P$ 遍历可访问代数中的全部正交投影。设 $\varphi=(1+\sqrt5)/2$，$p>0$，记

$$
q(P,t)=\|[U_t,P]\sqrt\rho\|_2^2
 =4\sum_{i,j}\rho_j\sin^2((E_i-E_j)t/2)|P_{ij}|^2 ,
$$

$$
\epsilon=\max_{t\in\{1,\varphi\}}\sup_P q(P,t),\qquad
M=\sup_P\sum_{i,j}\rho_j |E_i-E_j|^p |P_{ij}|^2,\qquad
L_p=M^{2/(p+2)}\epsilon^{p/(p+2)} .
$$

本节检验 [H3–H4 的式 (H6)](bounds.md) 所给上界 $\mathrm{TV}\le C[B\sqrt{d\epsilon}+k^2d L_p]$ 的量级。这里 $\mathrm{TV}$ 是该式的 $\mathcal D$，$F=2^{p/(p+2)}L_p$，$d$ 是总维数。两个例子都允许把已知的控制施加在系统上。无论初态如何平稳，控制本身可以改变它。以下 $\asymp$ 表示两侧比值有正的常数上下界，常数可依赖 $p$。

**一个缓慢转动的相位。** 取 $d\ge2$，$\rho=I/d$，全矩阵代数，$H=\lambda|d\rangle\langle d|$，$0<\lambda\le1$。若 $u=\langle d|P|d\rangle$，跨越能隙的总权重为

$$
\frac{2}{d}\sum_{j<d}|P_{dj}|^2=\frac{2u(1-u)}{d}\le\frac1{2d}.
$$

投到 $|+\rangle=(|1\rangle+|d\rangle)/\sqrt2$ 取等。因此

$$
\epsilon=\frac2d\sin^2(\lambda\varphi/2)\asymp\lambda^2/d,
\qquad M=\frac{\lambda^p}{2d}.
$$

先用局域分支 $|+\rangle\langle j|$ 重置为 $|+\rangle$，再等 $B$ 后测量。分支标签可忽略。等待前后两个纯态之差的密度矩阵有本征值 $\pm|\sin(\lambda B/2)|$，投到正本征子空间就得到

$$
\mathrm{TV}=|\sin(\lambda B/2)|\asymp B\sqrt{d\epsilon},
\qquad 0<\lambda B\le1.
\tag{P1}
$$

一段就够，不必把 $B$ 乘以段数。若要单独看清第一项的必要性，取 $k=1$，令 $\lambda\downarrow0$、$\lambda B=\lambda^{2p/(p+2)}$。此时 $dL_p\asymp\lambda^{4p/(p+2)}$，仅为第一项的平方量级。另固定 $\lambda=B=1$、让 $d\to\infty$，两次校准的翻转率和能隙矩都趋零，重置后的可辨别度却保持正值。

## P2　两个检验时刻都几乎绕回原位的快相位

取 $r=d-2\ge1$，正交基为 $|1\rangle,\ldots,|r\rangle,|a\rangle,|b\rangle$。前 $r+1$ 维允许任意操作，最后的 $|b\rangle$ 只允许标量块，即 $\mathcal A=M_{r+1}\oplus\mathbb C$。初态在前 $r$ 个基向量上均匀混合。令

$$
|v\rangle=\sin\theta\,|a\rangle+\cos\theta\,|b\rangle,\qquad
H=\Omega |v\rangle\langle v|,\quad
0<\theta\le\pi/4,\qquad \Omega=2\pi F_n ,
$$

其中 $F_1=F_2=1$、$F_{n+1}=F_n+F_{n-1}$，取 $n\ge2$。初态完全位于零能量空间。对任意允许的投影，令 $u=\langle a|P|a\rangle$。从有初始权重的态通向非零能态的总权重为

$$
\frac1r\sum_{j=1}^r|\langle v|P|j\rangle|^2
=\frac{\sin^2\theta}{r}u(1-u)\le w,\qquad
w=\frac{\sin^2\theta}{4r}.
$$

取投影到 $(|a\rangle+|1\rangle)/\sqrt2$ 达到上限。故两项校准对**所有**局部投影成立，且其精确最坏值为

$$
q(P,1)=0,\qquad
\epsilon=4w\sin^2(\pi F_n\varphi),\qquad M=w\Omega^p .
$$

用 $|F_n\varphi-F_{n+1}|=\varphi^{-n}$ 和 $1/3\le F_n\varphi^{-n}\le1/2$，由 $2x\le\sin(\pi x)\le\pi x$（$0\le x\le1/2$）得

$$
4\pi/3\le\Omega|\sin(\pi F_n\varphi)|\le\pi^2,
\qquad
\epsilon\asymp w/\Omega^2,\qquad L_p\asymp w .
\tag{P2}
$$

**连续施加反射。** 先把前 $r+1$ 维重置到 $|a\rangle$，对 $|b\rangle$ 另留一个不变分支，使仪器完整。每段等待 $\tau=\pi/\Omega$，随后施加 $R=I-2|b\rangle\langle b|$。在 $(|a\rangle,|b\rangle)$ 的平面上，

$$
 R U_\tau=R(I-2|v\rangle\langle v|)
 =\begin{pmatrix}\cos(2\theta)&-\sin(2\theta)\\
                   \sin(2\theta)&\cos(2\theta)\end{pmatrix}.
$$

共做 $k$ 段，末次读 $|b\rangle$。最后的 $R$ 不改变测量概率，可省去，所以仍只有 $k+1$ 个操作位置。零等待版本里所有反射保持 $|a\rangle$。当 $B\ge k\pi/\Omega$ 时，

$$
\mathrm{TV}=\sin^2(2k\theta)\asymp k^2\theta^2
\asymp k^2 d L_p,\qquad 0<k\theta\le\pi/4 .
\tag{P3}
$$

到 $k\theta=\pi/4$ 时已能完美区分。第一项与第二项之比为 $O(B/(k^2\theta\Omega))$。例如固定 $B>0$，令 $k$ 增大，取 $\theta=1/k^2$（$k\ge2$），再令 $\Omega/k$ 趋无穷。两项中第二项占主导，且差别尚未饱和。这个例子中 $M$ 可以随参数改变，固定矩上限的情形见 P3。若改为保持 $k=1$，$d$ 也可任意增大，取 $\theta\to0,\ \theta\Omega\to\infty$，同样能单独看见 $d L_p$ 的量级。于是对整个允许类，第二项中的段数平方和维数一次方不能统一降低。

**只操作一个张量因子也能做到。** 可用可读的 $r+1$ 维系统和隐藏的二能级构造同一例子。取 $|j\rangle=|j,0\rangle$（$1\le j\le r$），$|a\rangle=|r+1,0\rangle$，$|b\rangle=|1,1\rangle$，$H$ 和初态仍按上述公式，局部代数改为 $M_{r+1}\otimes I_2$。任意局域投影从初始支撑到 $|b\rangle$ 的矩阵元仍为零，权重公式不变。局部重置到可读标号 $r+1$，每段后翻转可读标号 1 的相位，末次只测是否为标号 1。重置之后全程只用 $a,b$ 平面，因此等式仍成立。此时总维数 $2(r+1)$，量级不变。

## P3　固定能隙矩上限后，误差指数怎样变？

固定 $d\ge3,\ k\ge1,\ B>0,\ M_0>0,\ p>0$。在所有满足 $M\le M_0,\ \epsilon\le\epsilon_0$ 的模型和协议中取最坏总变差，记作 $D_*(\epsilon_0)$。允许的模型包括 P1、P2 的代数。则

$$
\boxed{\qquad D_*(\epsilon_0)\asymp
\epsilon_0^{\min\{1/2,\ p/(p+2)\}},\qquad\epsilon_0\downarrow0 .\qquad}
\tag{P4}
$$

此处常数还可依赖以上固定的条件。不要求同一台仪器随 $\epsilon_0$ 取各个极值。上界由本节开头所引估计直接给出。

* 若 $p\ge2$，在 P1 取 $\lambda=\sqrt{d\epsilon_0}/\varphi$。足够小的 $\epsilon_0$ 下满足两项限制，且 $B$ 固定，(P1) 给出所需的平方根下界。
* 若 $0<p<2$，在 P2 取首个不小于 $(4\pi^4 M_0/\epsilon_0)^{1/(p+2)}$ 的允许频率 $\Omega=2\pi F_n$，它至多是该数的两倍。取 $\sin^2\theta=4r M_0\Omega^{-p}$。于是 $M=M_0$ 且由 (P2) 得 $\epsilon\le\epsilon_0$。对足够小的 $\epsilon_0$，$k\pi/\Omega\le B$ 且 $k\theta\le\pi/4$。由 (P3) 得所需下界。相邻频率的比值有界，所以不是只沿一条精度子列成立。

在 $p>2$ 且其余参数固定时，第二项通常被第一项的上界掩盖。P2 关于段数和维数的必要性是对参数可以变化的统一估计而言。

## P4　维数可以只算可控制的矩阵块

设有限维局部代数写成直和 $\bigoplus_\ell (M_{r_\ell}\otimes I_{m_\ell})$，令 $r_*=\max_\ell r_\ell$。只要实验树的分支都在这个代数中，式 (H6) 里用来定义 $a_0,R,b_0$ 的 $d$ 可换成

$$
 d_{\rm eff}=\min\{d,1+r_*\}.
\tag{P5}
$$

这里改进的是**经过一个固定希尔伯特空间值线性映射以后的平方和**。式 (H7) 中的 $\sum_i\|K_i\|_\infty^2$ 本身不能普遍限为 $1+r_*$。例如可交换对角代数有 $d$ 个互斥坐标投影，算子范数平方和为 $d$。

设 $T:\mathcal A\to\mathcal K$ 线性，$\mathcal K$ 为 Hilbert 空间。以算子范数度量输入。若 $K_i\in\mathcal A$、$\sum_i K_i^\dagger K_i\le I$，则

$$
 \sum_i\|T(K_i)\|_{\mathcal K}^2\le (1+r_*)\|T\|^2.
\tag{P6}
$$

这是非交换小 Grothendieck 定理的一种有限维应用，背景见 [Lust-Piquard 与 Xu 的论文引言](https://arxiv.org/pdf/math/0609356#page=1)。这里给出自足证明。

每个收缩在代数内都是两个幺正元的平均。逐块作极分解，把部分等距补成幺正元，再对正收缩 $C$ 用 $C\pm i(I-C^2)^{1/2}$ 这对幺正元即可。故紧性给出一个幺正元 $V$ 使 $\|T(V)\|=\|T\|$。令 $G(X)=T(VX)$，对自伴元 $Y$ 定义实线性泛函 $f(Y)=\operatorname{Re}\langle G(I),G(Y)\rangle$。对每个自伴 $X$，$\|G(e^{itX})\|^2$ 在 $t=0$ 取最大值。二阶项非正，即

$$
\|G(X)\|^2\le f(X^2).
$$

故 $f$ 在正元上非负，且 $f(I)=\|T\|^2$。一般 $X=A+iB$，$A,B$ 自伴，由平方和不等式得

$$
\|G(X)\|^2\le2[f(A^2)+f(B^2)]=f(X^\dagger X+XX^\dagger).
$$

取 $X_i=V^\dagger K_i$。有 $\sum_i X_i^\dagger X_i\le I$。再在每块的 $r_\ell$ 阶矩阵上取迹，得 $\sum_i X_i X_i^\dagger\le r_* I$，因为每块正矩阵的最大本征值不超过其迹。求和即得 (P6)。

**代回协议。** 用 (H5) 的低频和高频筛选器，取以下两个固定线性映射

$$
T_l(K)=\mathcal L\Pi_l(K\sqrt\rho),\qquad
T_h(K)=\Pi_h(K\sqrt\rho).
$$

低频时间积分中随各分支变化的自由演化是等距的，高频差分算子的范数至多 2，故两者都可先移到固定映射的估计之外。对同一层的不同前缀乘积 $K_i$，或者同一实际时刻正在等待的互不延续的前缀，都有 $\sum_i K_i^\dagger K_i\le I$。这是因为各前缀所含的完整记录互斥。反向估计中若要换成余下事件的无等待效应 $F_i$ 乘此前的 $K_i$，仍有 $\sum_i K_i^\dagger F_i^2 K_i\le I$，因为 $0\le F_i\le I$。所以这些平方和均可用 (P6)，也可保留原来按 $d$ 估计的界，合起来得到 (P5)。

原始的 $d$ 可以包括大量不可操作的重复维数。P1 的 $r_*=d$，P2 的两种实现都有 $r_*=r+1$。由这些例子，(P5) 中对最大矩阵块阶数的线性依赖仍不能统一改成更低的量级。这里没有证明加法常数 1 最优。

[数值核验](pulse.py)逐项复核任意秩随机投影、达到上界的指定投影、两种局部代数、不同等待预算以及 (P6) 前后的平方和。
