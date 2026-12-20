# H　同时开启的连续信号，和依次使用的门

**重返 [B、F 的重叠问题](phase-gates.md) 与 [D1 的费用](cubic-limit.md)。** 这次直接规定每条相干分支随物理时间取什么源强，允许任意长的平滑开关、任意密集的重叠。分支基底在实验中固定，控制算符彼此对易。不能借此覆盖所有非对易的实时反馈。主结果是 D1 的三次方判据在这个新实验中仍成立。下文单独证明上界，不把连续曲线误当成逐格独立读数。

## H1　哪些按序门能改写成同时施加的控制？

先看一个能直接否定等价性的例子。[F3](phase-gates.md) 里第 $i$ 个发生器是 $T_i$，窗为三个基础脉冲相加。如果同一时刻作用的驱动直接相加，换序得到
$$
 \sum_{i=0}^{n-1}T_i f(t-id)=
 \sum_{j=0}^{n+1}(T_j+T_{j-1}+T_{j-2})g(t-jd),
$$
右边约定定义域外的 $T$ 为零。每个内部脉冲的系数严格为零。只剩头尾最多四个脉冲。若用同一空间正则化，这种相消在任何极限之前就成立。因此 F3 大小随 $n$ 增长的内部二次项没有出现在这种同时施加的哈密顿量里。换成另有存储、延迟再访问场的设备，还要另算这种装置的物理代价。

现在固定一组仪器方向 $|j\rangle$。给定方向后，控制是实光滑紧支函数 $g_j(x)$，$x$ 为自开机起的固有时，负半轴为零。允许任意有限个方向及其任意相干叠加，先验与仪器初态独立。记初态为 $\sum_j|j\rangle\psi_j$，其中 $\psi_j$ 包含辅助记忆，$\pi_j=\|\psi_j\|^2$。最终场与仪器的联合态为
$$
 \sum_j |j\rangle\psi_j\otimes e^{-i X_s(g_j)}\Omega,\qquad
 B=\sum_j\pi_j\int |g_j'(x)|^2dx . \tag{H1}
$$
只测仪器和记忆，读数规则对所有日期相同。各 $g_j$ 可以是许多同时开启的控制之和，费用按合并后的曲线计。在按序的同方向 Weyl 操作中，乘积的额外相位仅含 [Q02](../future-information/worldline.md) 的公共对易型，可以吸收到初态里。本篇直接以 (H1) 为实验定义。若从连续时间哈密顿量导出它，还要求正则化后额外自相位相同或与起始日无关。对不交的实开关配合彼此独立的二能级符号，开关上的符号平方为一，且不同窗对易，给出了没有分支额外相位问题的下界子类。尚未把任意紫外正则化的自能当成可忽略项。

若 $H\downarrow h>0$ 且读者只有上述场输入，则对每个正预算
$$
 \boxed{\sup I(\text{开机日};\text{答案})<\infty
 \quad\Longleftrightarrow\quad \int_0^\infty\delta(x)^3dx<\infty,\qquad \delta=H-h.} \tag{H2}
$$
必要性直接取 [C4](slow-pulses.md) 各位的 $Z$ 基底作为方向。下面处理曲线重叠的充分性。坐标已无量纲化。方向数、所有曲线的支撑长度、形状和二范数均不要求统一有界。

## H2　同一份场的局部表示

沿用 [C1 的逆视界半径](slow-pulses.md)。记 $k_s(x)=K(s+x)$，$a_s(x)=\sqrt{k_s(x)}$，$Y_s(x)=\int_0^x k_s$，负半轴令 $k_s=h$。这个延拓仅用于表示，$g$ 在那里恒为零。由 $x_\infty-x(t)$ 的对数导数，正半轴的共形坐标是 $-e^{-Y_s}$ 的正仿射变换。因而在 $Y_s$ 坐标里，场是 [B1](shifted-gates.md) 中膨胀率取一的平稳场。取单位化傅里叶变换，约定指数为 $e^{-i\omega y}$，令
$$
 m(\omega)=\sqrt{\frac{\omega}{1-e^{-2\pi\omega}}},\qquad m_0=m(0)=1/\sqrt{2\pi}.
$$
把实函数 $g$ 送到复 Hilbert 空间的向量
$$
 v_s(g)(x)=a_s(x)[m(D)(g\circ Y_s^{-1})](Y_s(x)),\qquad D=-i\partial_y.
$$
由 B1 的谱密度，复内积 $\langle v_s(g),v_s(f)\rangle/(2\pi)$ 就是对应的复二点函数。这同时确定 Weyl 态之间的内积，固定的 $1/\sqrt{2\pi}$ 因子下文并入常数。可在同一复空间的玻色 Fock 表示比较各起点。采用标准归一化时，真空位移向量内积为
$$
 \langle W(v)\Omega,W(w)\Omega\rangle
 =\exp[-\|v-w\|^2/2+i\operatorname{Im}\langle v,w\rangle].
$$
此式由相干态的幂级数直接相乘得到。若采用共轭相位约定，后面的绝对值界相同。

写 $\ell(\omega)=(m(\omega)-m_0)/(i\omega)$，分母在零点可去。记它的卷积核为 $L$，则
$$
 v_s(g)=m_0 a_s g+d_s,\qquad
 d_s(x)=a_s(x)\int L(Y_s(x)-Y_s(u))g'(u)\,du. \tag{H3}
$$
这里 $L$ 与 C1 的对数函数无关。存在 $c,C>0$，使
$$
 |L(r)|+|r L'(r)|\le C e^{-c|r|}|r|^{-1/2},\quad r\ne0.
$$
**核的估计。** 在 $|\operatorname{Im}\omega|<1$ 内，平方根内函数全纯无零，取实轴为正的分支。闭子带 $|\operatorname{Im}\omega|\le1/2$ 内，$\ell$ 的第 $j$ 阶导数至多为 $C_j(1+|\omega|)^{-1/2-j}$，在两侧无穷分别展开正频率幂和负频率指数即可。小 $|r|$ 时，用一个光滑单位分割把实频轴按大小 $2^l$ 分环，核及其第 $b=0,1$ 阶导数每环至多 $C_N 2^{l(b+1/2)}(1+2^l |r|)^{-N}$，由缩放后分部积分得出。按 $2^l|r|=1$ 拆开求和。各环的核一范数按 $2^{-l/2}$ 可和，所以无额外点质量。大 $|r|$ 时对 $(i\omega)^b\ell$ 取三次频率导数，它在子带每条水平线上绝对可积。逆变换乘 $r^3$ 后可把积分线移到虚部 $\pm1/2$，取指数衰减的一侧即得。

## H3　控制变换后的余项与其原函数

对 $s<t$ 置 $D_{st}(x)=k_s(x)-k_t(x)\ge0$，在 $x$ 与 $u$ 间的均值记为 $\overline D_{st}(x,u)$。取一个固定可积函数
$$
 M(r)=C e^{-c|r|}(|r|^{-1/2}+|r|^{1/2}).
$$
设 $Q=M*|g'|$，$R_{st}(x)=\int M(x-u)[D_{st}(x)+\overline D_{st}(x,u)]|g'(u)|du$。由 H2 的核界和正上下界 $h\le k_s\le H(0)$，有
$$
 |d_s|\le Q,\quad |d_s-d_t|\le R_{st},\quad
 \left|\int_{-\infty}^x(a_s\operatorname{Im}d_s-a_t\operatorname{Im}d_t)\right|\le R_{st}(x). \tag{H4}
$$
第二式对两个核自变量用均值定理，它们的距离为 $|x-u|\overline D_{st}$。第三式先在单个日期换元，积分后核为 $\Phi(Y_s(x)-Y_s(u))$，其中 $\Phi(v)=\int_{-\infty}^v\operatorname{Im}L$。两个日期相减只剩 $\Phi$ 的差，仍由上面的均值估计控制。不能要求 $\int\operatorname{Im}L$ 本身为零。

以下所有日期对均按 [Q50](../future-information/adaptive.md) 的先验分位数排序。简记
$$
 \int_\Lambda F(s,t)=\int_{0<\xi<\zeta<1}
 \frac{F(s(\xi),s(\zeta))}{\zeta-\xi}\,d\xi d\zeta .
$$
相同日期时被积函数取零。对每个固定 $x$，由 Q50 的分割界，$\int_\Lambda D_{st}(x)\le C\delta(0)$，在正半轴甚至至多 $C\delta(x)$。因而
$$
 \|Q\|_2\le C\|g'\|_2,\quad
 \int_\Lambda R_{st}(x)\le C\delta(0)Q(x),\quad
 \int_\Lambda R_{st}(x)^2\le C\delta(0)^2Q(x)^2 . \tag{H5}
$$
这里没有对无限量的核 $1/(\zeta-\xi)$ 积分常数，先对每个单调差积分是必要的。

## H4　每段只校正一个实方向

若 $\delta$ 恒为零，结论已经成立。否则从 $u_0=0$ 起依次切出区间 $I=[u_i,u_{i+1})$，长 $l_i=1/\delta(u_i)$，记 $a_i^*=\delta(u_i)$。遇到偏差为零就不再切。覆盖整个正半轴，且
$$
 \sum_i(a_i^*)^2\le \tfrac32\delta(0)^2+ \int_0^\infty \delta(x)^3 dx .
$$
确实 $l_i\delta(u_{i+1})^3\le\int_I\delta^3$，而 $(a_i^*)^2-l_i\delta(u_{i+1})^3\le\frac32[(a_i^*)^2-\delta(u_{i+1})^2]$。按 $i$ 相加即得。

对日期对 $s<t$，在每段设 $a=a_s|_I,b=a_t|_I$，以实向量作变换
$$
 T=I_{\rm op}+(a-b)\otimes b/\|b\|^2,\qquad
 S=T^{-\top}=I_{\rm op}-b\otimes(a-b)/\langle a,b\rangle .
$$
$Tb=a$，$T,S$ 及逆均一致有界。定义 $\rho_i=\|a-b\|/\sqrt{l_i}$，则 $T-I_{\rm op},S-I_{\rm op}$ 的 Hilbert–Schmidt 范数均至多 $C\rho_i$。以各段直和定义变换，其他地方取恒等。对正长度段有
$$
 \int_\Lambda \rho_i^2\le C(a_i^*)^2,\qquad
 \int_\Lambda \rho_i\le C a_i^* . \tag{H6}
$$
因为 $\rho_i^2$ 至多为常数乘 $a_i^*$ 再乘以 $D_{st}$ 在该段的平均。这个平均是非增标量函数之差，振幅至多 $a_i^*$，可在 Q50 中分别取指数一和二分之一。

把位移的实部乘 $T$、虚部乘 $S$，记为 $\mathcal S$。因为 $T^\top S=I_{\rm op}$，所以它保持虚内积。对任意有限个段同时作这件事，可以把第二份实验的场向量整体幺正变换成 $W(\mathcal S v_t)$ 作用在同一个变换后的真空上。该真空与原真空距离平方至多 $C\sum_i\rho_i^2$。理由是变换只在各段内至多两个实方向上非平凡。在这些方向取振子坐标，正交变换保持标准高斯真空。单个奇异值 $\lambda$ 对实坐标作伸缩、对共轭坐标作相反伸缩，由波函数变量替换直接实现，真空重叠为 $\sqrt{2\lambda/(1+\lambda^2)}$。对奇异值分解逐个相乘，损失由 $\sum(\lambda-1)^2\le\|T-I_{\rm op}\|_{\rm HS}^2$ 控制，最后一个不等式来自正交变换取恒等时的上界。无限段只须取有限截断得到比较不等式，再由一致有界性和强收敛取极限，无需额外假定无限乘积态存在。

## H5　相位也必须控制

写 $q_s=m_0 a_s g+\operatorname{Re}d_s$，$p_s=\operatorname{Im}d_s$。置 $\Delta q=Tq_t-q_s,\ \Delta p=Sp_t-p_s$。在每段使用下标 $I$ 表示该段的二范数。则
$$
 \begin{aligned}
 \|\Delta q\|_I&\le C\rho_i(l_i\|g'\|_I+\|Q\|_I)+\|R_{st}\|_I,\\
 \|\Delta p\|_I&\le C\rho_i\|Q\|_I+\|R_{st}\|_I .
 \end{aligned} \tag{H7}
$$
只须注意 $T(bg)-ag=(a-b)(\langle b,bg\rangle/\|b\|^2-g)$，括号由 $\sqrt{l_i}\|g'\|_I$ 控制。未切分的两侧取恒等，那里只需 $R_{st}$。按 (H5)、(H6) 积分，$l_i a_i^*=1$，所以
$$
 \int_\Lambda(\|\Delta q\|^2+\|\Delta p\|^2)\le C\|g'\|^2 .
$$

还要控制 $\langle q_s,\Delta p\rangle-\langle p_s,\Delta q\rangle$。若直接用 $\|g\|$，可能引入没有计入预算的量。来自 $d_s$ 的项，用 $|d_s|\le Q$。含 $R_{st}$ 的乘积先逐点按 (H5) 的一次界积分，其余用每段 $\int_\Lambda\rho_i\le C a_i^*$，得到总绝对值积分至多 $C\|g'\|^2$。

只剩 $\int g a_s\Delta p$。分部积分把导数放到 $g$ 上。$a_s\Delta p$ 的原函数分两项。第一项是 $a_t p_t-a_s p_s$ 从负无穷起的积分，由 (H4) 控制。第二项在每一整段的积分为零，因为 $S^\top a=b$，在段内任一点的原函数值至多
$$
 \left|\int_{u_i}^x(a Sp_t-b p_t)\right|\le
 2\|a-b\|_I\|Q\|_I .
$$
这由 H4 中 $S$ 的秩一公式直接得到。故这段对相位绝对值的贡献至多 $C l_i\rho_i\|Q\|_I\|g'\|_I$。再次用 (H5)、(H6)、段间 Cauchy 不等式，
$$
 \int_\Lambda\left|\operatorname{Im}\langle v_s,\mathcal S v_t\rangle\right|
 \le C\|g'\|^2. \tag{H8}
$$
上式的虚内积是不可省略的。曲线不同但共享一个相干寄存器时，分支间相位会影响实际读数。

## H6　任意重叠数的结论

对 (H1) 的第二个起点施加 H4 的场幺正，不改变仪器读数。先以原真空替换变换后的真空，再比较两份位移向量。分支在仪器空间正交，因此纯态距离平方按 $\pi_j$ 逐项相加。任一终测产生的概率平方根距离至多为纯向量距离。由相干向量内积公式和 $1-\cos u\le 2|u|$，有
$$
 D^2(P_s,P_t)\le C\sum_i\rho_i^2
 +C\sum_j\pi_j\big[\|\Delta q_j\|^2+\|\Delta p_j\|^2+
 |\operatorname{Im}\langle v_s(g_j),\mathcal S v_t(g_j)\rangle|\big].
$$
对固定日期对取 H4 的截断极限后，按 Q50 的分位数不等式积分。由 (H5)–(H8) 得
$$
 \boxed{I\le C\left[\delta(0)^2+\int_0^\infty\delta(x)^3dx+B\right].} \tag{H9}
$$
所有常数可取只依赖 $h,H_0$ 和归一化约定。实际上可将所有段长改为 $l_i=\lambda/a_i^*$，则 (H9) 右端可换为
$$
 C\left[\delta(0)^2+\lambda^{-1}\int\delta^3+
  (\lambda^2+\lambda+\delta(0)^2+\delta(0))B\right].
$$
因为 H4 的求和估计只在积分前产生 $\lambda^{-1}$，而 H5 的 $l_i a_i^*$ 只会出现一次或两次。由此完成 (H2)。这给了连续时间曲线及任意多同时通道的一项界。没有要求曲线集存在共同的最小网格。控制方向随时间非对易旋转、连续测量中途根据结果改变控制基底、不同场分量及引力反作用均不在 (H1) 的证明之内。
