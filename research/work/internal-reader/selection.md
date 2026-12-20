# J 续　外部给出日期时，能把误报压到多小？

沿用 [J1–J4](lastreport.md)。给定报告比例 $0<p<1$，制备 $\rho$ 固定。每次从一份未读的纯化辅助系统选择一种读法。每个备选 $S$ 的质量为 $p$，条件错误率为 $r_S(t)$。这里从外面告知截点 $t$，不把按日期挑读法当成内部钟自己完成的工作。若 $p=1$，只有 $S=\rho$，直接由 J3 得到对数积分限制。

## J5　固定制备的速度上限

定义
$$
 b_p(\rho)=\sup\{b\ge0:\ \exists S\in\mathcal S_p,\
         S=\mathbf1_{[b,\infty)}(H) S\mathbf1_{[b,\infty)}(H)\}.
$$
它衡量能否从这份制备中选出占比 $p$、完全不含低能分量的一部分。即使平均能量无穷，$b_p$ 仍有限，因为 $\operatorname{tr}(\rho\,\mathbf1_{[b,\infty)}(H))\to0$。由 J2 的紧性和能谱投影的单调性，上确界能取到。若 $\bar\omega=\operatorname{tr}(H\rho)$ 有限，$b_p<\bar\omega/p$。否则这份子制备的全部权重必须落在单点 $b_p$ 上，但 J1 排除了能量本征向量。

真正有用的是一个对**所有**读法一致的积分界
$$
 \boxed{\quad \limsup_{R\to\infty}
 \sup_{S\in\mathcal S_p}\int_R^\infty\frac{-\ln r_S(t)}{t^2}dt
 \le 2\pi b_p(\rho).\quad}
\tag{J5}
$$
先固定 $\eta>0$，记 $b=b_p+\eta$。紧性给出 $c=\min_S\operatorname{tr}(\mathbf1_{[0,b)}(H)S)/p>0$。对任一 $S$ 作解析向量
$$
 A_S(z)=F^{1/2}e^{-izH}\sqrt{S/p},\qquad \operatorname{Im}z<0 .
$$
实轴上的范数平方为 $r_S(t)$。取固定 $y>0$，$x=-\sqrt R$，这里已用无量纲数值。内点有
$$
 \begin{aligned}
 \|A_S(x-iy)\|_2^2
 &=p^{-1}\operatorname{tr}(F_x e^{-yH}S e^{-yH})\\
 &\ge c e^{-2yb}-p^{-1}\operatorname{tr}((I-F_x)e^{-yH}\rho e^{-yH}).
 \end{aligned}
$$
最后一项由 (J1) 趋零，且与 $S$ 无关。右半轴 $t\ge R$ 上 $(t-x)^2+y^2\le t^2[(1+R^{-1/2})^2+y^2/R^2]$。由 [式 (A3) 的泊松估计](../silent-time/disappear.md)，固定 $y$ 后先让 $R\to\infty$，(J5) 左边不超过 $2\pi b-\pi\ln c/y$。再令 $y\to\infty$ 和 $\eta\downarrow0$。注意如果先在固定 $R$ 下让 $x\to-\infty$，这个尾部权重就不能这样控制。

因每个 $r_S$ 都非增，$[-\ln r_S(t)]/t$ 不超过其从 $t$ 开始的积分。即便每个时刻都另选最好的 $S$，也有
$$
 \limsup_{t\to\infty}\frac{-\ln r_p(t)}{t}\le 2\pi b_p(\rho).
\tag{J6}
$$
同一 $S$ 自己的尾积分总趋于零，(J5) 却先允许按 $R$ 换成另一个 $S$，这两个次序不能互换。

## J6　整段都要达到指数精度，最少需要几种读法？

给定目标指数 $\beta>0$，要求每个年龄 $t$ 的条件误报不超过 $e^{-\beta t}$。定义一种读法为一个固定子制备 $S$，即纯化上一个固定的报告效应。即使有一台仪器可以执行多种读法，这里也按不同的报告效应分别计数。若 $M$ 个效应覆盖晚期 $[R,L]$，则对每个效应，令 $J_S$ 是它达标的时刻集合与此区间的交。它是闭集。若非空，取 $t_*=\max J_S$。之后即使不再达标，也有 $-\ln r_S(t)\ge\beta t_*$ 对所有 $t\ge t_*$ 成立。因此
$$
 \int_R^\infty\frac{-\ln r_S(t)}{t^2}dt
 \ \ge\ \beta\left(1+\int_{J_S}\frac{dt}{t}\right).
\tag{J7}
$$
右边的 1 就是最后一次达标后还要保留的那一段。即使 $J_S$ 有许多断口，这一项仍然存在。

写 $M(L)$ 为从某个固定起点 $t_0>0$ 到 $L$ 全程达标所需的最少固定报告效应数，无法覆盖时取无穷。每个 $L$ 可重新挑，制备和动力学在所有 $L$ 下都固定。若 $\beta<2\pi b_p(\rho)$，用 (J5)–(J7) 先把固定的 $R\ge t_0$ 取充分大，再对所有效应求和、让 $L\to\infty$，得
$$
 \boxed{\quad \liminf_{L\to\infty}\frac{M(L)}{\ln(L/t_0)}
 \ge \frac{1}{2\pi b_p(\rho)/\beta-1} .\quad}
\tag{J8}
$$
分母为零时下极限无穷，分母为负时最终完全不可行。式 (J8) **按不同的固定报告效应计数**。若一个母测量可以提供多个不同经典筛选，不直接把它们合计为一个效应。J4 说明固定有限个母测量各自再任意筛选，也不可能覆盖无限晚的年龄，因为任一母测量连无界的达标子列都没有。要对母测量本身计数需要一致估计，见 [K3–K4](calendar.md)。

## J7　反向构造　用同一份制备覆盖整条未来

给定频率预算 $B>0$，报告比例 $0<p<1$，选择
$$
 0<\beta<2\pi B/p,\qquad
 1<c<\exp(2\pi B/(p\beta)-1).
$$
以下在 (J4) 的时间表象构造单一的 $\rho$ 和一列可选子制备。要求每种读法能覆盖一段 $[R,cR]$。频率采用 $e^{-i\omega s}$ 的符号。

**第一步，设计每段的衰减曲线。** 置 $a=\beta/(2\pi)$。在正半轴取非负光滑紧支撑函数 $h$，使
$$
 H_1(u)=\int_0^u h(v)dv\ge u\quad(1\le u\le c),
 \qquad \kappa=\int h(v)/v\,dv
$$
任意接近 $1+\ln c$。具体把在 1 的单位原子加 $[1,c]$ 上密度 1 的测度整体往左平移一个小量 $\delta$，再与支撑在 $[-\delta/2,\delta/2]$ 的光滑概率密度卷积。所有原来的质量只向左挪，支撑与 0 有正距离。故 $H_1(u)\ge u$ 且 $\kappa\to1+\ln c$。选到 $pa\kappa<B$ 即可。

**第二步，做出一列非常相近的正常态。** 在下半平面取
$$
 m_R(z)=\exp\left(iaR\int h(v)\log(1-z/(Rv))\,dv\right).
\tag{J9}
$$
对数的辐角取 $(0,\pi)$。模不超过 1，在实轴上从下方取界值，对 $s\ge0$ 有 $|m_R(s)|^2=e^{-\beta R H_1(s/R)}$，对 $s<0$ 模为 1。取归一化 $f$，其频域为支撑在 $(0,\xi)$ 的光滑紧支撑函数，其中 $\xi$ 可任意小。于是
$$
 g_R=m_R f/\|m_R f\|,\qquad
 u(s)=e^{-ia\kappa s} f(s),\qquad
 \|g_R-u\|+\|H(g_R-u)\|=O(R^{-1}).
\tag{J10}
$$
$u$ 的平均频率至多 $a\kappa+\xi$。$m_R f$ 仍只有非负频率。确实，对负的候选频率 $\omega$，将傅里叶积分中的 $s$ 向下平移到 $s-iy$。$e^{i\omega(s-iy)}$ 带来 $e^{\omega y}$，$m_R$ 有界，$f(s-iy)$ 由光滑频谱分部积分沿 $s$ 迅速下降，在 $y$ 方向还有正的频率下界带来的指数衰减。矩形移线并令 $y\to\infty$ 即得零。

验证 (J10) 时，在 $|s|\le R\min(\operatorname{supp}h)/2$，展开对数，指数与 $-ia\kappa s$ 之差为 $O(s^2/R)$，导数之差为 $O(|s|/R)$。在其余区域用 $f,f'$ 的快速下降。这里 $m_R'$ 在全实线有一致上界，因为对数导数为 $-ia\int h(v)/(v-z/R)\,dv$。在距离实部 1 以内减去中心的 $h$ 值，差商由光滑性控制，剩余常数的对称积分模至多 $\pi$，远处直接可积。故函数及其一阶导数都满足所述二范数估计，归一化不改阶数。在该表象 $H=i\,d/ds$。

由 (J4) 对 $R\le t\le cR$，
$$
 \int_t^\infty |g_R(s)|^2ds
 \le e^{-\beta t}\,\frac{\int_t^\infty |f(s)|^2ds}{\|m_R f\|^2}
 \le e^{-\beta t}
\tag{J11}
$$
对充分大 $R$ 一致成立。第一步用了 $H_1$ 单调，第二步用分母趋于 1，分子趋于 0。

**第三步，把所有选择装入同一份制备。** 取 $R_j=R_0 c^j,\ j\ge0$，$w_j=g_{R_j}-u$。选 $\zeta>0$，$p+\zeta<1$，置
$$
 D=(p+\zeta)|u\rangle\langle u|
   +\frac{p(p+\zeta)}{\zeta}\sum_j |w_j\rangle\langle w_j|.
\tag{J12}
$$
由带权平方和不等式，$D\ge p|g_{R_j}\rangle\langle g_{R_j}|$ 对所有 $j$ 同时成立。式 (J10) 使级数的迹和平均能量补项均为 $O(\sum R_j^{-2})$。先选 $\zeta,\xi$ 小，使 $(p+\zeta)a\kappa+\xi<B$，再选 $R_0$ 大，使迹小于 1 且补项足够小。将差额补到 $|f\rangle$ 上，得到一份固定正常态 $\rho$，平均频率不超过 $B$。每个 $S_j=p|g_{R_j}\rangle\langle g_{R_j}|$ 都是可选的一部分。它们彼此并不排斥，不可把这些分解当作一次同时读到的许多经典标签。由 J4，它们甚至不可能全由同一个母测量提供。

## J8　最优指数与固定读法数的联合结论

对 $E=\hbar B$，跨所有 (J1) 的系统、固定制备及有利的外部选择，
$$
 \boxed{\quad
 \sup\liminf_{t\to\infty}\frac{-\ln r_p(t)}t
 =\sup\limsup_{t\to\infty}\frac{-\ln r_p(t)}t
 =\frac{2\pi E}{\hbar p}.
 \quad}
\tag{J13}
$$
任何一份固定制备达不到最右端，由 J5 的严格不等式可知。上确界由 J7 令 $\beta$ 从下方逼近取得。对任一指定的 $0<\beta<2\pi E/(\hbar p)$，还得到
$$
 \boxed{\quad
 \inf \liminf_{L\to\infty}\frac{M(L)}{\ln(L/t_0)}
 =\inf \limsup_{L\to\infty}\frac{M(L)}{\ln(L/t_0)}
 =\left(\frac{2\pi E}{\hbar p\beta}-1\right)^{-1}.
 \quad}
\tag{J14}
$$
下确界同时允许选择足够晚但固定的 $t_0$。下界由 J6 给出。上界因为 J7 取 $t_0=R_0$，前 $1+\lfloor\ln(L/t_0)/\ln c\rfloor$ 种读法足够，再让 $c$ 逼近其允许的上限。这里的数量是固定报告效应数。[K1–K4](calendar.md) 给出按母测量计数的结果，不推断硬件台数。

**代价与适用范围。** 同一时刻只做一个二值测量。要求外面先知道落在哪个时间窗，能够保存无限秩的量子相关，并按该信息挑测量。$E$ 只计被判断系统的初始平均能量。对纯化端可选零哈密顿量，但其无界容量、测量控制和取得时间窗的成本没有计入。固定内部装置若要靠自己的正能量演化完成同样的事，并让联合误报仍由固定正效应给出，就要回到 J3。这是“已经写下的事实”和“给出年龄以后可以做的试验”之间的可计算差别。

[数值核验](selection.py)独立检查同一份有限混合态的多种子制备、相位边值、误差包络、积分的末端项与能量尺度。连续谱及无穷多窗口由解析推导保证。
