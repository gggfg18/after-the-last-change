# D　任意窗形、任意宽度时，按耦合变化的平方计费

**重返 [Q51、Q52](../future-information/adaptive.md)、[Q59](../future-information/resolution.md) 和 [C4](slow-pulses.md)。** C 篇的长窗构造只用了新探头。现在撤掉窗形、宽度、格距、探头独立性限制。让读者保留相干记忆并反馈。这里仍要求各窗内只有一次指定的耦合，窗口内部互不交叠。证明上界时须防止读者把能量挪到一个极窄的脉冲，或在很大的一批互斥分支中按先前读数选择下一次作用。

沿用 C1，$H$ 光滑非增，$H(t)\to h>0$，$\delta=H-h$。只用无质量共形自由标量的共形真空。选有序窗 $I_i=[p_i,p_i+w_i]$，$p_i+w_i\le p_{i+1}$。窗形和位置以开机为零点统一给定，$f_i$ 为支撑于窗内的实光滑函数，正负皆可，归一化 $\|f_i\|_2=1$，振幅并入仪器算符。读者允许 [Q48](../future-information/adaptive.md) 的整个电路。每步耦合 $e^{-iX_iA_i}$，$X_i=X_s(f_i)$，$A_i$ 是仪器上的厄米矩阵，$b_i(s)$ 是这一步前 $A_i^2$ 的期望。费用取
$$
 e_i=\|f_i'\|_2^2,\qquad B_s=\sum_i e_i b_i(s),\qquad B=\mathbb E_\pi B_s .
$$
由 G1，$B/(4\pi)$ 是给每次正的位移二次项按发生时的频率核算、不作红移折减所得的量。这里直接定义这个正费用。反馈带来的干涉、窗口内维持仪器的功、制备和记录没有折算进来。它不能自动等同于前后两次场能之差。[E 篇](end-price.md) 另证净能量的结论。

**本篇主结论。** 对任何固定 $B_0>0$，遍历所有有限实验、任意有限日期表与先验、所有满足 $B\le B_0$ 的上述电路，则
$$
 \boxed{\sup I(\text{开机日};\text{答案})<\infty
 \quad\Longleftrightarrow\quad \int_0^\infty\delta(u)^3du<\infty .} \tag{D1}
$$
发散时用同一个相对程序的有限前缀即可达到任意多的精选日期，每日正确率可要求九成。收敛时甚至允许平均预算。先用三个引理证明上界。字母 $C,c$ 是与表、窗数、窗形、仪器维数无关的正数，可随行改变。

## D1　先控制完整协方差差值，包含贴近对角线的部分

按 C1 的式 (C2)，将全部 $X_i$ 乘 $2\pi$，对应 $A_i$ 除 $2\pi$。后文的 $b_i$ 仍按原算符计，固定倍数并入常数。归一后的实协方差矩阵为
$$
 M_s=\operatorname{diag}(d_i(s))+R_s,\quad
 d_i(s)=\int f_i(x)^2K(s+x)dx,\quad h\le d_i(s)\le H(0),\quad R_s\ge0 .
$$
$K$ 是 C1 的逆视界半径。各窗因支撑分离而对易，恰好首尾相接时边界处的测试函数及各阶导数都为零。读数由经典高斯输入的量子电路精确表示。

取 $s<t$，差值核在 $x<y$ 时由 [Q02](../future-information/worldline.md) 给出，为下列两个核之差取负号
$$
 P_s(x,y)=\frac{\exp(-\int_x^y H(s+u)du)}{\big[\int_x^y\exp(-\int_x^v H(s+u)du)dv\big]^2}.
$$
对角线上没有漏掉的接触项。两点分布取差后等于对两个共形坐标差之比的对数取混合导数，该比值在对角线上光滑且正。下文将 $P_s-P_t$ 对称延拓，绝对值记为 $J(x,y)$。

用正测度 $\mu(dq)=-H'(q)dq$，总质量 $\delta(0)$。设 $a=q-t,\ b=q-s,\ d=t-s,\ r=|y-x|$，点 $v$ 在 $x,y$ 之间记作 $v\in[x:y]$。有
$$
 J(x,y)\le C\int j_{a,b}(x,y)\mu(dq),\qquad
 j_{a,b}=e^{-cr}\left(\mathbf1_{a<x<b}+
 \sum_{v=a,b}\frac{\mathbf1_{v\in[x:y]}}r\min(1,d/r)\right). \tag{D2}
$$
这里第一项中的 $x$ 可为任意一端。为证此式，沿两条膨胀史的直线插值，令 $l=\min(x,y), m=\max(x,y)$。核的对数变分 $d\ln P$，沿方向 $H(s+\cdot)-H(t+\cdot)$ 为
$$
 \int_l^m(2Q(u)-1)[H(s+u)-H(t+u)]du,\qquad
 Q(u)=\frac{\int_u^m e^{-\int_l^v H_{\rm int}}dv}{\int_l^m e^{-\int_l^v H_{\rm int}}dv}.
$$
$H_{\rm int}$ 为插值曲线。方括号等于 $\int\mathbf1_{a<u<b}\mu(dq)$。若整个小区间都在指示区间内，$r\le1$ 时 $Q(u)=(m-u)/r+O(r)$，一次项积分抵消，余下为 $O(r^2)$。$r>1$ 时直接用 $r$。截到端点时使用 $\min(d,r)$。乘 $P\le C e^{-cr}/r^2$ 即得。积分、换序对固定分离点没有奇异问题。

每个 $j$ 的 $L^2$ 算子范数一致有界。第一项为可积卷积的截断，第二项由 [Q50 的跨分割点积分](../future-information/adaptive.md) 控制。对一个半轴上的函数和另一半轴上的函数分别归一化即可得到双线性范数。仅保留某一三角，或仅保留任意部分的非负核，也保留范数上界。把 $s,t$ 限于 $[p,\infty)$ 后 $\|J\|_{\rm op}\le C\delta(p)$。还有
$$
 \|J\|_{\rm op}\le C\int_0^\infty|H'(s+u)-H'(t+u)|du .
$$
后式将方向改写为这两个平移导数之差的尾积分，使用单个半轴指示函数重复上述证明即可。因 $H'\in L^1$，平移在一范数下连续。故可把日期半轴预先分成有限个区间，使每组内的这个范数任意小。最后一组可取整条晚期尾段。

把绝对核压缩到各 $|f_i|$，它们为标准正交系。由此 $M_s-M_t$ 连同上三角部分的绝对值矩阵范数，都受该小量控制。以下只在这样一个组内证明。最终由组号熵加上组内互信息即可，上界只增加有限常数。对 $d_i$ 及其差也有同样的小量控制，因 $\sup_u|K(s+u)-K(t+u)|\le C\sup_u|H(s+u)-H(t+u)|$，可直接在 C1 的指数积分下估计。

## D2　一个允许按需公开部分高斯输入的比较

写 $P_s^{\rm out}$ 为最终答案律。记 $D^2(P,Q)=\sum_y(\sqrt{P_y}-\sqrt{Q_y})^2$。考虑带统一正下界的两输入矩阵 $M,N$，其差的上三角绝对值矩阵范数足够小。令 $T$ 为 $N-M$ 的严格上三角加一半对角。若非负数 $l_i$ 满足
$$
 \|\operatorname{diag}(l_i^{-1/2})T\|_{\rm op}\le C_1,
$$
则
$$
 D^2(P_M^{\rm out},P_N^{\rm out})\le
 C\sum_i l_i\sqrt{b_i(M)b_i(N)}. \tag{D3}
$$
零权重要求对应行是零。为证此式，用 [Q49](../future-information/adaptive.md) 的高斯耦合，$R=\operatorname{diag}(r_i)$，$r_i=\min(C_2l_i,r_*)$，$U=T-R/2$。增大 $C_2$、缩小 $r_*$，再把组内绝对范数取得足够小，
$$
 \|R^{-1/2}U\|\le C_1/\sqrt{C_2}+\|T\|/\sqrt{r_*}+\sqrt{r_*}/2<\sqrt{\lambda_{\min}(M)}.
$$
这里把达到上限的行与其余行分别估计。故 $UM^{-1}U^\top\le R$，可取差向量协方差 $R$，与第一份输入的交叉协方差 $U$。每步差值独立于双方过去，Q49 的内积证明给 (D3)。这一步不需原始协方差对角占优。

还可同时给两边的电路输入一个辅助变量 $Z$，按各自密度 $p(z),q(z)$ 抽取。给定它，电路中的额外平移相同，剩下的两个高斯协方差与 $z$ 无关。即使把 $Z$ 也交给读者，平方根距离满足
$$
 D^2(P_M^{\rm out},P_N^{\rm out})
 \le D^2(p,q)+
 C\sum_i l_i\sqrt{b_i(M)b_i(N)}.
$$
这是先展开联合分布的平方根距离，条件差异乘 $\sqrt{pq}$ 积分，再对两边条件成本用 Cauchy 不等式。右侧是各自真实的无条件成本。

现在对 $M_s,M_t$ 的每对日期作如下选择。写 $\theta_i=d_i(s)-d_i(t)\ge0$，$\beta_i=\sqrt{b_i(s)b_i(t)}$。在 $\beta_i\ge1$ 的每个位置揭示一份独立高斯偏移，方差分别为 $d_i(s)-h/2$ 和 $d_i(t)-h/2$。其余位置不揭示。剩余协方差至少为 $hI/2$，且其差仍在组内足够小。由一维高斯相对熵公式和 $D^2\le D_{\rm KL}$，这些辅助量至多贡献 $C\sum_{\beta_i\ge1}\theta_i^2$。未揭示位置的对角差按 (D3) 取 $l_i=\theta_i^2$。如果 $R_s-R_t$ 另有合格行权重 $l_i^{\,R}$，两权相加仍是合格权重，故
$$
 D^2(P_s^{\rm out},P_t^{\rm out})\le
 C\sum_i\left[\theta_i^2\min(1,\beta_i)+l_i^{\,R}\beta_i\right]. \tag{D4}
$$
谁被揭示只用于每对概率律的数学比较。实际设备没有真日期输入。

## D3　剩下的相关性怎样计费

记 $W(u)= H(s+u)-H(t+u)+K(s+u)-K(t+u)$。以下给出 D2 中可用的行权重
$$
 l_i^{\,R}=\int |f_i'(x)|^2 \int_0^\infty e^{-c|y-x|}
 \left[W(x)^2+W(y)^2+\frac1{|y-x|}\int_{[x:y]}W(v)^2dv\right]dy\,dx . \tag{D5}
$$
$e_i$ 是 $|f_i'|^2$ 的积分。因而 (D5) 是 $e_i$ 乘若干平移差的平方平均，平均测度总量一致有界，与所比日期无关。

为证它合格，写 $r=|y-x|$、$\bar K_s$ 为 $K(s+\cdot)$ 在两点间均值。C1 的 $L(J_s)$ 对 $y$ 的导数去掉公共符号是
$$
 \frac{K(s+y)}{e^{r\bar K_s}-1}.
$$
当 $r\le1$，减去两份共同的 $1/r$。余下第一部分是 $(K(s+y)-\bar K_s)/(r\bar K_s)$，另一部分是 $K(s+y)$ 乘一个在有界区间上光滑的函数。由 $K'=K(K-H)$，有 $|K'(s+u)-K'(t+u)|\le C W(u)$。故第一部分取两日期差，分子的差可用 $C\int_{[x:y]}W$ 控制，分母的变化也只给常数乘区间平均。大距离直接用指数分母。得到导数差至多
$$
 C e^{-cr}\bigg[W(y)+\frac1r\int_{[x:y]}W\bigg].
$$
两份对数之差在对角连续，一次分部积分没有边界项。因此 $R_s-R_t$ 可按行用 $|f_i'(x)|$、列用 $|f_j(y)|$，中间用上述正核控制。给定列向量 $v$，置 $g(y)=\sum_j|v_j||f_j(y)|$。先对 $y$ 再对 $x$ 用 Cauchy 不等式，得到第 $i$ 行绝对值之和按 $|v_j|$ 加权的平方至多
$$
 C l_i^{\,R}\int_{I_i}\int e^{-c|y-x|}g(y)^2dy\,dx .
$$
除以权重，对 $i$ 求和，因窗互不重叠且 $\int g^2=\|v\|^2$ 即证。减去任意条目亦可。核中 $c>0$ 必要时缩小一次。

## D4　对先验平均，得到三次方积分

组内取任意先验，$s(x)$ 是它的分位数，$0<x<1$，$\bar b_i=\mathbb E b_i(s)$。用 [Q50 的 (H3)、(H4)](../future-information/adaptive.md)。若 $F$ 是任意非负非增函数，振幅至多 $A$，则对 $x<y$，
$$
 \int_{x<y}\frac{[F(s(x))-F(s(y))]^2\sqrt{b_i(s(x))b_i(s(y))}}{y-x}dxdy
 \le C A^2\bar b_i .
$$
换成 $b_i^{1/3}$ 仍成立，并有 $\mathbb E b_i^{1/3}\le\bar b_i^{1/3}$。将 (D5) 逐个平移使用此式，得到总贡献至多 $C\delta(0)^2 B$。而 (D4) 第一项，用 $\min(1,\beta_i)\le\beta_i^{1/3}$，贡献至多 $C\sum_i m_i^2\bar b_i^{1/3}$，其中 $m_i=\int f_i^2\delta$。关键的估计只有两步
$$
 \begin{aligned}
 m_i^3&\le\int f_i^2\delta^3\le 2\sqrt{e_i}\int_{I_i}\delta^3,\\
 \sum_i m_i^2\bar b_i^{1/3}
 &\le\left(\sum_i m_i^3/\sqrt{e_i}\right)^{2/3}
      \left(\sum_i e_i\bar b_i\right)^{1/3}.
 \end{aligned}
$$
第一行是 Jensen 不等式以及从左端积分 $(f_i^2)'=2f_i f_i'$。第二行用 Hölder 不等式。恢复组号，先验平均预算仍为 $B$，再对三分之一次幂用凹性。若组数为 $m$，得到
$$
 \boxed{I\le\ln m+C\delta(0)^2 B+
 C B^{1/3}\left(\int_0^\infty\delta^3\right)^{2/3}.} \tag{D6}
$$
发散时，[C4](slow-pulses.md) 的固定日程可以压到任意正预算。由此 (D1) 得证。若 $H$ 恒定，可取 $m=1$。若 $B=0$，各实际日期的每一步都只作用在 $A_i$ 的零空间，答案与日期无关。

## D5　给定观测时长以后，预算能换来多少个日期？

取 $\delta(u)=b(1+u)^{-\gamma}$，$b,\gamma>0$，$T$ 为相对开机时刻的观测时长，每个候选日 $B_s\le B$。以下 $B,T\ge1$，$N$ 是每个日期都有九成正确率的最大表长，$C_{\rm date}$ 是互信息上确界。上、下界常数依赖固定模型参数。令 $D_0=\min(B,T)$。则
$$
 \boxed{
 N\asymp
 \begin{cases}
 D_0^{1/6}T^{1/3-\gamma},& 0<\gamma<1/3,\\
 D_0^{1/2-\gamma},&1/3<\gamma<1/2,\\
 1+\ln D_0,&\gamma=1/2,\\
 1,&\gamma>1/2 ,
 \end{cases}
 \qquad C_{\rm date}=\ln N+O(1).} \tag{D7}
$$
临界 $\gamma=1/3$ 见 [G 篇](count-pulses.md) 的 G1 和 G12，分别考虑共同分步上限和逐日总费用。若只限制先验平均预算，(D7) 的互信息结论仍成立，九成计数则用均匀先验，理由同 Q52。

**上界。** 设 $z=1+s$，$\Delta=t-s>0$。由 C1 或直接对 $R=1/K$ 的积分求导，$|K'(u)|\le C(1+u)^{-1-\gamma}$。所以
$$
 W(u)\le C[(z+u)^{-\gamma}-(z+\Delta+u)^{-\gamma}]
 \le C\Delta(z+u)^{-1-\gamma}.
$$
在同一日期组内按 (D4)–(D5) 和 D4 的两行估计，变差距离满足
$$
 \|P_s^{\rm out}-P_t^{\rm out}\|_{\rm TV}
 \le C\Delta\left[B^{1/6}\left(\int_0^T(z+u)^{-3-3\gamma}du\right)^{1/3}
                    +\sqrt B z^{-1-\gamma}\right]. \tag{D8}
$$
这里用于 Hölder 的预算为 $\sum_i e_i\sqrt{b_i(s)b_i(t)}\le B$，只依赖两端。另由 [Q03](../future-information/worldline.md) 得全场上界 $C\Delta z^{-1/2-\gamma}$。当 $\Delta\le z$ 时，可把这几项按 $z$ 取值乘 $\Delta$ 换成在两端间的积分，只改固定倍数。每个组中按日期排序，跨越 $z=B,T$ 的配对至多常数个。若某一对很远，不能插入假定也满足预算的中间日。此时直接在 (D8) 的推导中将被积函数换成 $[(z+u)^{-\gamma}-(z+\Delta+u)^{-\gamma}]$ 的三次方，用积分三角不等式。对 $\sqrt B$ 项同样把 $\Delta z^{-1-\gamma}$ 换成两端的幂差。故相邻差可以直接按下面的同一速度积分支付，对很远的一对也成立。

若 $T\le B$，直接用 [Q30](../future-information/duration-law.md)。若 $B<T$，在 $1\le z\le B$ 积全场速度。在 $B\le z\le T$ 积 $CB^{1/6}z^{-2/3-\gamma}$，再向后积 $CB^{1/6}T^{1/3} z^{-1-\gamma}$。后两段都已吸收 $\sqrt B$ 项。用 [Q29 的逐列最大值](../future-information/duration-law.md) 得 (D7) 上界。此法在临界上给 $O(B^{1/6}(1+\ln(T/B)))$ 的计数上界，G12 在低预算一侧给出更紧的结果。

**下界。** $T\le B$ 或 $\gamma>1/3$ 用 [Q47](../future-information/probe-energy.md) 的固定读法，乘固定预算系数即可。对 $1\le B<T$ 且 $0<\gamma<1/3$，用 C 篇中同一归一化窗形的缩放，窗宽 $w=C_1(T/B)^{1/3}$，每隔 $2w$ 读一次。$C_1$ 固定且足够大，窗口数 $n\asymp T/w$，每个代价为常数乘 $w^{-2}$，故总费用不超过 $B$。在 $z\in[T,2T]$ 选等距日期，间隔为 $D T^{1+\gamma}/\sqrt n$。由 C1 的方差导数和 C2，每个坐标的均值差至少是 $cT^{-1-\gamma}$ 乘日期差，故索引相隔 $j$ 的均值向量距离至少为 $cD j$。C2 的指数尾给出九成成功率，并使错误索引的熵有统一上界，后一项可与整数上的双边几何分布作比较。故互信息至少为 $\ln N-O(1)$。有界的小参数区间用一个候选吸收下界常数。

## D6　同样的计算还给出晚期两日的能量门槛

仍取两端各自预算至多 $B$，观测期限可任选。把较早日期固定在 $s$，$z=1+s$。若 $1/3<\gamma\le1/2$，则
$$
 B\le c z^{6\gamma-2}\ \Longrightarrow\ \text{不存在九成可靠的第二个日期},
$$
而当 $B\ge C z^{6\gamma-2}$，九成可靠所需的最小间距下确界满足
$$
 \Delta_*(s;B)\asymp
 \frac{z^{2/3+\gamma}}{\min(B,z)^{1/6}} . \tag{D9}
$$
这是对 Q59 的重返，窗口允许变宽。由 D5 的速度从 $z$ 积到无穷，在 $B\le z$ 时总变差至多 $C B^{1/6}z^{1/3-\gamma}$，并且在长 $\Delta$ 的区间内至多 $C B^{1/6}z^{-2/3-\gamma}\Delta$。再合并 Q58，即得两个必要界。足够晚的日期都在最后一组。达到时若 $\gamma<1/2$，把 D5 下界中的观测时长改成 $z$，预算用 $\min(B,z)$，从 $z$ 起安排两个点，间距选 (D9) 右侧的大固定倍数。将预算前的常数取得足够大，便有间距不超过 $z$，C1、C2 正好适用。$\gamma=1/2$ 直接用 Q59 的固定窗。两常数之间不主张精确临界系数。若 $\gamma>1/2$，Q58 已给出无论如何拉开也不够的结论。

## D7　较慢衰减时，小预算能否靠拉开日期弥补？

设 $0<\gamma<1/3$，$\lambda=2-6\gamma>0$。允许任意长的有限观测。足够晚时，
$$
 \boxed{\Delta_*(s;B)\asymp
 \begin{cases}
 B^{-1/\lambda}, &0<B\le z^{-\lambda},\\
 z^{2/3+\gamma}/\min(B,z)^{1/6},&B\ge z^{-\lambda}.
 \end{cases}} \tag{D10}
$$
两个真日期都只准花 $B$。极小的正预算仍然能完成选择，代价是另一个日期可能远得多。$\gamma=1/3$ 的指数级间距见 [G5](count-pulses.md)。

**证明。** 对大于分界常数倍的预算，沿用 D6 的局部上界和构造，两者都只需长度 $\asymp z$ 的观测。对小预算，使用 D5 中积分三角不等式之前的端点差。换元 $u=\Delta v$，得
$$
 \int_0^\infty[(z+u)^{-\gamma}-(z+u+\Delta)^{-\gamma}]^3du
 \le C_\gamma\Delta^{1-3\gamma}.
$$
常数来自将 $z$ 降至零，原点处 $3\gamma<1$，无穷处按 $v^{-3-3\gamma}$ 收敛。于是总变差至多 $C B^{1/6}\Delta^{1/3-\gamma}+C\sqrt B z^{-\gamma}$。当 $B\le z^{-\lambda}$ 时第二项一致趋零，这给出间距下界。

取 $T=A B^{-1/\lambda}\ge z$，第二个起点比第一个晚 $T$。只在相对时间 $[T,2T]$ 内用 D5 的宽度和读法。实际年龄为 $T$ 的常数倍，窗数 $\asymp T^{2/3} B^{1/3}$，当 $B$ 趋零时该数趋于无穷，且窗宽除以 $T$ 趋零。两份均值向量距离至少为 $c B^{1/6}T^{1/3-\gamma}=c A^{1/3-\gamma}$，一次选大 $A$ 即可。两种预算区间之间相差固定倍数的过渡段用预算单调性夹住，两端间距均与 $z$ 同阶。
