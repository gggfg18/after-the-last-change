# C　封闭装置自己写下一位，能保留多久？

假设有一张起初完全空白的纸。给装置输入 0 或 1，此后不再操作。允许到期以后任挑一刻看一眼，要求那一刻写对的概率足够高。把保留期限延长一倍，需要把装置也放大一倍吗？

关键是给装置留下多大的能量范围。在刚好足够永久写入的谱宽上，有限期限需要的能级数随期限**线性增长**。放宽任意一个固定的正量，增长就只剩**对数级**。这两个结论都要求整个实时间区间可查，且没有持续监视纸面。

## C1　旧结果和这一次增加的限制

沿用 [R26 的两种输入与三位指针](../one-record/record.html#p2)。用同一固定自伴哈密顿量 $H$，把来源位、指针、辅助装置全计入。两份初态 $\rho_b$ 只有被保存的来源位 $b\in\{0,1\}$ 不同。三位指针的三个互斥结果是空白、0、1，实验者不能读取来源。初始指针必为空白。要求对每个 $b$ 和每个实数 $t\in[T_0,R]$，自由演化到 $t$ 后读到 $b$ 的概率至少为 $1-\epsilon$，$0<\epsilon<1$。留白和写错都算失败。没有外部逐步开关，也没有外部写入命令。起点准备和可选的一次查询是给定条件。并未要求在起点以前长期空白或翻转时刻精确到一瞬。

用 $T_0$ 作时间单位，以下 $t$ 表示无量纲时间，令 $r=R/T_0$。两份初态占据的全部能量必须落在同一宽度不超过 $2\hbar B/T_0$ 的区间，$B>0$。记 $s$ 为所占不同能级数，$d$ 为整体维数。定义

$$
a=\sqrt\epsilon,\qquad B_*=\operatorname{arcosh}(1/a).
$$

[R26](../one-record/record.html#p3) 已给出允许连续谱、要求永久保留时的精确门槛 $B_*$。[R28 的原文](../one-record/resources.html#p9) 也已经把固定误差的随机相位方法从离散时刻扩展到整段实时间，但可用的半谱宽取到了 $4/\sqrt\epsilon$。这次固定半谱宽上限，特别研究只给临界值时的代价。[U12–U16](../silent-time/capacity.md) 另要求能经受多次主动干预，这一项在本篇撤去。

**结论。** 对固定 $B,\epsilon$，当 $r\to\infty$，最少所占能级数和最少整体维数分别满足同一张表。

| 半谱宽上限 | 维数与所占能级数 |
|---|---|
| $B<B_*$ | 足够长后无解，连续谱也无解 |
| $B=B_*$ | $\Theta(r)$ |
| $B>B_*$ | $\Theta(\ln r)$ |

上下界常数可随固定参数改变，不保证在 $B\downarrow B_*$ 时一致。下面还给出有限期限能节约多少谱宽的估计。

## C2　从记录概率转到能量分布，再把构造装回指针

固定一个输入，取无量纲生成元 $K=T_0(H-E_{\rm mid}I)/\hbar$，其中 $E_{\rm mid}$ 是允许能区间的中心。在初态中其概率谱 $\mu$ 支撑在 $[-B,B]$。令

$$
 f(t)=\operatorname{tr}\rho_b e^{-itK},\qquad
 g(t)=\operatorname{Re}f(t)=\int\cos(\omega t)\,d\mu(\omega).
$$

若 $P$ 是空白投影，则 $P\sqrt{\rho_b}=\sqrt{\rho_b}$。由希尔伯特–施密特内积的柯西不等式，$|f(t)|^2\le\|P e^{-itK}\sqrt{\rho_b}\|_2^2$，故

$$
 |g(t)|\le |f(t)|\le a,\qquad 1\le t\le r.
\tag{C1}
$$

反过来，若一个 $s$ 点概率谱给出 $|f(t)|\le a$，在辅助空间中令 $V_t$ 为对角相位，单位向量 $e$ 的分量取各概率的平方根。对每个来源位 $b$，将辅助向量 $\alpha e+y$（$y\perp e$）等距嵌入为

$$
 |b\rangle\otimes\big(\alpha|\text{空白}\rangle\otimes e+|b\rangle_{\rm 指针}\otimes y\big).
$$

在两个互相正交的像空间上分别搬入同一个 $V_t$ 的生成元，余下空间取常数，本征值均可平移至 $[0,2B]$。这就是 R26 的固定装置。它只会留白或写对，留白概率恰为 $|f(t)|^2$，总维数至多 $6s$，两输入共用同样的能级。取对称概率谱时，平移后的平均能量不超过 $\hbar B/T_0$。以下构造均可取对称。

## C3　两个可实现的上界

**格点谱。** 取整数 $m\ge B(r+1)/\pi$，$r>1$。直接用 [R26 第 4 页](../one-record/record.html#p4) 的切比雪夫构造

$$
 g_m(t)=\frac{T_m(\cos(Bt/m)/\cos(B/m))}
 {T_m(1/\cos(B/m))}.
$$

分子有非负的离散谱系数。确实，令 $\alpha=\sec(B/m)$，$\beta=\sqrt{\alpha^2-1}$，将 $\operatorname{diag}(e^{iu},e^{-iu})$ 左乘到两行为 $(\alpha,\beta),(\beta,\alpha)$ 的矩阵上。所得矩阵行列式为 1，其 $m$ 次幂的半迹由递推为 $T_m(\alpha\cos u)$。按路径展开，各频率系数非负。取 $u=Bt/m$，归一化后至多 $m+1$ 个频率，均在 $[-B,B]$。这类格点构造亦见 [Dolph 的原始论文](https://doi.org/10.1109/JRPROC.1946.225956)。

在 $[1,r]$ 内分子绝对值至多 1，左端等号成立。因而最坏错率为

$$
 \operatorname{sech}^2\!\big(m\operatorname{arcosh}\sec(B/m)\big),
\quad
 m\operatorname{arcosh}\sec(B/m)=B+\frac{B^3}{6m^2}+O_B(m^{-4}).
\tag{C2}
$$

展开可由 $(\operatorname{arcosh}\sec x)'=\sec x$（$0<x<\pi/2$）积分得到。括号内严格大于 $B$。取 $m=\lceil B(r+1)/\pi\rceil$ 即得临界宽度下的线性上界。

**略宽的谱。** 若 $B>B_*$，记 $\delta=a-\operatorname{sech}B>0$。从上述格点谱按概率独立抽 $m'$ 个频率 $\omega_j$，每个连同其反号都取权重 $1/(2m')$。每次抽样只用来设计装置，运行时谱固定。经验余弦平均的期望即 $g_m$。经验曲线及其期望的导数绝对值都不超过 $B$。取覆盖半径 $\delta/(4B)$ 的网格，点数 $J\le 2+4B(r-1)/\delta$。每点偏差超过 $\delta/2$ 的概率至多 $2e^{-m'\delta^2/8}$，用的是 $[-1,1]$ 有界独立量的 [Hoeffding 不等式](https://doi.org/10.1080/01621459.1963.10500830)。取

$$
 m'\ge8\delta^{-2}\ln(4J)
$$

即存在一次选择，在全部网格点同时达标，再由导数界覆盖整个区间。至多 $2m'$ 个能级。这里让随机法直接服从接近最优的半谱宽。有关离散相位方法可参阅 [Ambainis 与 Nahimovs](https://arxiv.org/abs/0805.1686)。

**任意谱宽的对数下界。** 沿用 R28 的同时逼近。取整数 $Q$ 足够大，使 $\cos(2\pi/Q)>a$ 且 $Q\ge4$。消去一个公共相位，剩 $s-1$ 个相位差。在整数 $0,\ldots,\lfloor r\rfloor$ 所给的点中，若多于 $Q^{s-1}$ 个，就有两个落入同一等分小格。它们的正整数时差处，回归振幅至少为 $\cos(2\pi/Q)$，违反 (C1)。这给出表中第三行的下界。


## C4　临界处，多占一点谱宽为什么会改变答案？

以下是用于下界的新估计。把实余弦表达式按同一积分延拓为整函数，定义

$$
 G(z)=g(\sqrt{1+z^2}),\qquad
 x_n=n\pi/B,\quad F_n=(-1)^n g(\sqrt{1+x_n^2}),\quad
 c_n=(-1)^n g(x_n).
$$

$g$ 是偶函数，故 $G$ 单值整，$G(i)=1$。又 $|\operatorname{Im}\sqrt{1+z^2}|\le|\operatorname{Im}z|$，这是由 $|1+z^2|\le1+|z|^2$ 平方后比较虚部大小所得。故 $|G(z)|\le e^{B|\operatorname{Im}z|}$。取

$$
 A_0=\frac{\sinh B}{B},\qquad
 A_n=\frac{2B\sinh B}{B^2+n^2\pi^2}\quad(n\ge1).
$$

有两个插值恒等式

$$
 1=\sum_{n\ge0} A_n F_n,\qquad
 \cosh B=\sum_{n\ge0} A_n .
\tag{C3}
$$

证明可把 $G(z)/[(1+z^2)\sin(Bz)]$ 沿正方形积分。四条边的实部或虚部固定为 $\pm(m+1/2)\pi/B$。边界上分子除以正弦一致有界，整圈积分为 $O_B(1/m)$。在 $i,-i$ 的留数和为 $-G(i)/\sinh B$，在 $n\pi/B$ 的留数为 $(-1)^nG(n\pi/B)/(B(1+x_n^2))$。令 $m\to\infty$ 得首式。改用 $G(z)=\cos(Bz)$ 得次式。

取 $N=\lfloor B\sqrt{r^2-1}/\pi\rfloor$。对 $n\le N$，有 $F_n\le a$。若把以后各项都用 1 粗估，尾部会留有 $O_B(1/N)$ 的误差，无法直接得到线性下界。下面证明更强的式子

$$
 \boxed{\quad
 0\le\sum_{0\le n\le N/2} A_n(a-F_n)
 \ \le\ a\cosh B-1+\frac{C_B}{N^2}.\quad}
\tag{C4}
$$

只考虑足够大的 $N$。常数对任意给定的 $0<B_1\le B\le B_2<\infty$ 可一致选取。

**将尾部改写成非负谱的低次平均。** 设 $\chi(x)$ 在 $x\le1/2$ 取 0，在 $x\ge1$ 取 1，中间线性。令 $w_n=A_n\chi(n/N)$，$S_N=\sum_n w_n\asymp_B 1/N$。正权只出现在 $n>N/2$，而 $|F_n-c_n|\le B(\sqrt{1+x_n^2}-x_n)\le C_B/n$。

将频率 $\omega$ 映到圆周角 $\theta=\pi+\pi\omega/B$，取模 $2\pi$ 后由 $\mu$ 得概率测度 $\nu$。于是 $c_n=\int\cos(n\theta)\,d\nu$。下一节证明存在一个三角多项式 $L_N$ 满足

$$
 K_N(\theta):=S_N^{-1}\sum_n w_n\cos(n\theta)\le L_N(\theta)
 =\sum_{j=0}^{m} q_j\cos(j\theta),\quad
 m\le N,\quad q_j\ge0,\quad \sum q_j=1,\quad \max q_j\le C_B/N .
\tag{C5}
$$

只要 $B/\pi\le j\le N$ 就有 $x_j\in[1,r]$，所以 $c_j\le a$。不受此限制的低次项个数有界。利用 $\nu$ 非负，得到

$$
 S_N^{-1}\sum_n w_n F_n
 \le\int L_N\,d\nu+C_B/N
 \le a+C'_B/N .
$$

因此 $\sum w_n(F_n-a)\le C_B''/N^2$。由 (C3)，

$$
 \sum_{n\ge0}(A_n-w_n)(a-F_n)
 = a\cosh B-1+\sum_{n\ge0}w_n(F_n-a).
$$

左边每项非负，且前半段等于 (C4) 要估计的和，证毕。这里使用了能量分布是概率测度这一物理条件。

## C5　尾部余弦和的控制

给出 (C5) 的证明，所有角度取代表 $\theta\in[-\pi,\pi]$。先证存在 $\gamma>0$ 使

$$
 K_N(\theta)\le\frac1{1+\gamma N^2\theta^2}.
\tag{C6}
$$

1. **大角度。** 把 $w_n$ 在负整数上补零。它的二阶差分绝对值之和为 $O_B(N^{-3})$。的确，$A_n$ 及其一、二阶差分在相关范围分别是 $O_B(n^{-2}),O_B(n^{-3}),O_B(n^{-4})$。截断因子的一阶差分至多 $2/N$，二阶差分只在两个折点的至多常数个邻近位置非零，大小至多 $4/N$。逐项展开乘积的差分即得。把复指数和乘 $(1-e^{i\theta})^2$ 再取绝对值，除以 $S_N$，便有 $|K_N(\theta)|\le C_B/(N\theta)^2$。当 $N|\theta|$ 大于某个固定 $D$ 时，这已推出 (C6)，例如取 $D^2\ge2C_B$，$\gamma\le1/(2C_B)$。
2. **小角度。** 在 $N\le n\le2N$，$w_n/S_N\ge c_B/N$。若 $N|\theta|\le1$，只用这些项及 $1-\cos(n\theta)\ge c(n\theta)^2$，得 $1-K_N(\theta)\ge c'_B N^2\theta^2$。取更小的 $\gamma$ 即可。
3. **中间部分。** 若 $1\le u=N|\theta|\le D$，仍只用上述一段。$N^{-1}\sum_{n=N}^{2N}(1-\cos(un/N))$ 一致趋于 $\int_1^2(1-\cos(ux))dx$，因为被积函数对 $x$ 的导数在此范围一致有界。该积分在 $[1,D]$ 上有严格正的最小值。故 $K_N$ 一致小于 1，再减小 $\gamma$ 得 (C6)。

取 $m=\lfloor cN\rfloor$，其中 $0<c<\min(1,\sqrt\gamma)$，令 $v=e^{-1/m}$，并置

$$
 L_N(\theta)=
 \left|\frac{\sum_{j=0}^{m}v^j e^{ij\theta}}{\sum_{j=0}^{m}v^j}\right|^2 .
$$

将平方展开，余弦系数非负、和为 1，每项至多 $2/\sum v^j=O_B(1/N)$。由等比求和及 $|1-v^{m+1}e^{i(m+1)\theta}|\ge1-v^{m+1}$，

$$
 L_N(\theta)\ge
 \frac{(1-v)^2}{(1-v)^2+2v(1-\cos\theta)}
 \ge\frac1{1+m^2\theta^2}\ge K_N(\theta).
$$

中间一步用 $(1-v)/\sqrt v=2\sinh(1/(2m))\ge1/m$。这就完成了 (C5)。


## C6　去掉恒定部分以后，为什么秩至少是线性的？

首先，若 $a\cosh B<1$，(C4) 在 $r$ 足够大时不可能成立，已经证明表中第一行。现在取临界值 $a\cosh B=1$，或更一般地允许它与 1 接近。记

$$
 \xi=(a\cosh B-1)_++N^{-2},
 \qquad L=\left\lfloor\frac1{2\sqrt\xi}\right\rfloor .
$$

当 $\xi$ 足够小时 $1\le L\le N/2$。前 $L$ 项上 $A_n\ge c_B/L^2$，所以 (C4) 给出

$$
 \sum_{n<L}(a-F_n)\le C_B L^2\xi=O_B(1).
$$

又 $0\le a-F_n\le2$，且 $|F_n-c_n|\le C_B/n$ 对 $n\ge1$ 成立。平方求和后得 $\sum_{n<L}|c_n-a|^2=O_B(1)$。

作 $L$ 阶实对称矩阵 $D_{ij}=c_{|i-j|}-a$，$0\le i,j<L$。若能量分布仅由 $s$ 个原子组成，则每个频率贡献的 $\cos((i-j)\theta)$ 可以按和角公式拆成两个秩一矩阵，减去常数矩阵至多再增加一维。因此

$$
 2s+1\ge\operatorname{rank}D
 \ge\frac{|\operatorname{tr}D|^2}{\|D\|_F^2}
 \ge c_B L(1-a)^2.
\tag{C7}
$$

第二步是对非零本征值用柯西不等式，末步用 $\operatorname{tr}D=L(1-a)$、$\|D\|_F^2\le2L\sum_{n<L}|c_n-a|^2$。这里减去常数只是秩估计，没有假设原分布必定在端点含有指定的原子。

临界处 $L=\lfloor N/2\rfloor$，所以 $s=\Omega_B(r)$。结合 C3 得表中第二行。对固定 $a$、$B=B_*+\Delta$ 且 $\Delta>0$ 足够小，还有

$$
 s\ge c_a\min\{r,\Delta^{-1/2}\}.
$$

这与 C3 对数下界可以同时使用。这里没有给出 $\Delta$ 和 $r$ 同时变化时所有中间区域的最佳维数。

## C7　有限期限究竟能少用多少谱宽？

记 $e_*(B,r)$ 为半谱宽上限 $B$ 下，所有装置在窗口 $[1,r]$ 上最坏错误率的下确界。允许连续谱，或者单独要求有限维但不设维数上限，以下结论都成立。固定 $B>0$，有

$$
\boxed{\qquad
 \operatorname{sech}^2 B-e_*(B,r)=\Theta_B(r^{-2}).
 \qquad}
\tag{C8}
$$

由 (C4) 得 $a\ge\operatorname{sech}B-O_B(r^{-2})$，平方即得节约上限。C3 的 (C2) 给出相反方向，因为 $\operatorname{sech}^2 x$ 在 $x=B>0$ 处导数严格负，且 $m$ 与 $r$ 同阶。常数在 $B_*$ 的固定小邻域内可一致选取。反过来，若固定误差，有限期限所需半谱宽下确界记为 $B_{\min}(\epsilon,r)$，则

$$
 B_*-B_{\min}(\epsilon,r)=\Theta_\epsilon(r^{-2}).
$$

的确，C6 先排除 $B\le B_*/2$（允许的谱宽越小，任务不会变得更容易）。再在紧区间 $[B_*/2,B_*]$ 上用上述一致误差界和均值定理。用临界宽度缩减一个足够小的正常数乘 $r^{-2}$，(C2) 仍能写成。结论讨论的是量级，没有断言格点谱在任意频率布局中逐项最优。

**触发和能量。** 由 (C1) 及 [U09 的泊松积分方法](../silent-time/optimal.md)，若 $E$ 为初始平均能量减总谱底，把回归振幅的界保留在 $[1,r]$ 及其镜像就得到

$$
 E T_0/\hbar\ge(1-r^{-1})\ln(1/\epsilon)/\pi .
$$

对负虚时间 $-iy$，平移谱底后的振幅绝对值的对数至少为 $-y E T_0/\hbar$。下半平面泊松上界只取上述两段，再除以 $y$ 令 $y\downarrow0$ 即得。上界构造可取 $E T_0/\hbar\le B$。这与 [L23](../inside-time/zero.html#p29) 一致，完全处于基态不能启动装置。已经给来源位和起始制备，仍须有不同能级间的相对演化，才能把这位传到指针。若不保留任何一次可供读取的差异，本篇并未给出一个独立计时者。

[数值复核](hold.py)检查谱系数、有限窗节约量、插值和秩估计，以及一组可重现的随机频谱。数学保证来自以上推导。相关文献和旧稿提供方法及比较基准，这里不主张文献优先权。
