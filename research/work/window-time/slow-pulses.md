# C　探头开得越久，能否用越来越少的场能读取日期？

**重返 [Q40、Q41、Q46](../future-information/probe-energy.md) 和 [Q51、Q52](../future-information/adaptive.md)。** 这次撤去固定窗宽。探头仍从同一开始信号执行相同的相对程序，每窗用一只新量子位，无需反馈、预存日期或外部绝对日历。只要允许窗口越开越久，便可构造一个事先排定的程序，累计场能任意小，靠越来越长的有限前缀却能可靠分开任意多个精选起点。能否做到，取决于膨胀史和计价方式。

沿用 [Q01、Q02](../future-information/worldline.md) 的四维空间平直 FLRW、共形真空、无质量共形自由标量及共动世界线。$H(t)$ 光滑且非增，$H_0=H(0)$，$H(t)\to h>0$，$\delta(t)=H(t)-h$。所有时间、膨胀率和场能都用预先固定的单位换成数值，所有对数取自然对数。$s\ge0$ 是隐藏的起始日，$u\ge0$ 是经过的固有时。只在每次有限实验中用有限多个探头。

## C1　任意长窗口的精确方差

沿用 [Q34](../future-information/cosmic-source.md) 的事件视界半径，写
$$
 D_t(v)=\exp\!\left[-\int_0^v H(t+r)\,dr\right],\quad
 R(t)=\int_0^\infty D_t(v)\,dv,\quad K(t)=1/R(t).
$$
本篇的 $K$ 指逆半径。$h\le K(t)\le H(t)$，且 $K$ 非增。由 $\int_0^\infty H(t+v)D_t(v)\,dv=1$，
$$
 K(t)-h=K(t)\int_0^\infty D_t(v)\delta(t+v)\,dv
 \ge c_0\delta(t+1),\qquad
 c_0=\frac{h(1-e^{-H_0})}{H_0}>0. \tag{C1}
$$

实光滑紧支函数 $f$ 的读数为 $X_s(f)=\int f(u)\phi(s+u,0)\,du$，方差记为 $V_s(f)$。设 $L(x)=-\ln(1-e^{-x})$ 且 $J_s(u,v)=|\int_u^v K(s+r)\,dr|$。则有
$$
 \boxed{4\pi^2 V_s(f)=
 \int K(s+u)f(u)^2du+
 \iint f'(u)f'(v)L(J_s(u,v))\,du\,dv.} \tag{C2}
$$

取共形时间 $x$，$x'(t)=1/a(t)$，$x_\infty=x(\infty)<\infty$。由 [X01 的模积分](../late-universe/windows.md) 或 Q02 的实二点分布，
$$
 4\pi^2 V_s(f)=-\iint f'(u)f'(v)\ln|x(s+u)-x(s+v)|\,du\,dv .
$$
例如在模积分中先加 $e^{-\epsilon k}$，对涂抹函数分部积分，所得余弦积分核减去常数后为 $-\tfrac12\ln(\epsilon^2+|\Delta x|^2)$。常数项消失，因为 $\int f'=0$。在每个有限窗上取极限即可，对数奇点局部可积。再用
$$
 -\frac{d}{dt}\ln(x_\infty-x(t))=K(t)
$$
把上式中的负对数写成一个常数加 $\int_0^{\min(u,v)} K(s+r)\,dr + L(J_s(u,v))$。第一项积分换序，利用 $\int_r^\infty f'(u)du=-f(r)$，得 (C2)。

记 (C2) 最后一项为 $\mathcal R_s(f)$。它非负，因为 $L(x)=\sum_{m\ge1}e^{-mx}/m$，换坐标 $y(u)=\int_0^u K(s+r)dr$ 后，每个核 $e^{-m|y-y'|}$ 的傅里叶变换为 $2m/(m^2+\omega^2)\ge0$。用 $L(h|u-v|)$ 控制绝对积分可逐项取极限。由非负对称核的行积分界和 $2|pq|\le p^2+q^2$，
$$
 0\le\mathcal R_s(f)\le\frac{\pi^2}{3h}\|f'\|_2^2,\qquad
 |\mathcal R_s(f)-\mathcal R_\infty(f)|
 \le \frac{\pi^2}{3h^2}\,\delta(s+p)\|f'\|_2^2 \tag{C3}
$$
只要支撑在 $[p,\infty)$。下标 $\infty$ 表示 $H\equiv h$ 的参考场。第二式利用两核差的绝对值至多为 $\delta(s+p)r/(e^{hr}-1)$，其中 $r=|u-v|$。两项行积分分别由 $2\int_0^\infty L(hr)dr$ 和 $2\int_0^\infty r/(e^{hr}-1)dr$ 给出，展开几何级数即可。所有常数和窗宽无关。

**平移导数。** 若 $H(t)=h+b(1+t)^{-\gamma}$，$b,\gamma>0$，则
$$
 -K'(t)=K(t)^2\int_0^\infty D_t(v)\int_0^v[-H'(t+r)]\,dr\,dv
 \asymp(1+t)^{-1-\gamma}.
$$
上界用 $D_t(v)\le e^{-hv}$，下界只取 $1\le v\le2$。和 (C3) 同样估计可得 $|\partial_s\mathcal R_s(f)|\le C(1+s+p)^{-1-\gamma}\|f'\|_2^2$。对 $\|f\|_2=1$、$\|f'\|_2^2\le D/w^2$、支撑在 $[p,p+w]$ 的窗，只要 $w$ 足够大且 $w\le 1+s+p$，便有 $-\partial_s V_s(f)\asymp(1+s+p)^{-1-\gamma}$。这给出了不依赖固定窗宽的日期灵敏度。

## C2　一次只保留一个正负号

给定有限常数 $D>0$。相对起点为 $p_i$ 的窗口宽 $w_i$，$p_1\ge0$，$p_{i+1}\ge p_i+w_i+1$，$w_i\ge W\ge1$。耦合函数 $f_i$ 支撑在该窗，$\|f_i\|_2=1$，$\|f_i'\|_2^2\le D/w_i^2$。以下选 $W$ 足够大，所需大小只依赖背景界和 $D$。例如把任一固定的光滑实窗 $\psi$ 缩放为
$$
 f_i(u)=w_i^{-1/2}\psi((u-p_i)/w_i),\qquad
 \operatorname{supp}\psi\subset[0,1],\quad\|\psi\|_2=1
$$
就有 $D=\|\psi'\|_2^2$。以下的存在性结论允许选择某个有限的 $D$，不要求任意小的 $D$ 都能容纳所需窗形。

按 Q40，在第 $i$ 格对初始态 $|+\rangle$ 的量子位用 $\exp[-\mathrm i Z_i X_s(f_i)]$，耦合强度已包含在 $f_i$ 中。测 Pauli $X$，输出 $Y_i=\pm1$。所有场窗对易，可用联合高斯样本 $X_i$ 表示。给定样本，输出条件独立且均值为 $\cos(2X_i)$。故
$$
 \mu_i(s)=\mathbb E_sY_i=e^{-2V_s(f_i)},\qquad
 \mu_i(\infty)=e^{-2V_\infty(f_i)}.
$$
对任一有限列，写 $M_s$ 为 $X_i$ 的协方差矩阵。把 (C2) 用在 $\sum v_i f_i$ 上，利用函数和导数的各自支撑不重叠，
$$
 m I\le M_s\le M I,\qquad
 m=\frac{h}{4\pi^2},\quad M=\frac{H_0+\pi^2 D/(3h W^2)}{4\pi^2}. \tag{C4}
$$
不需要假设各窗的场读数独立。

令 $q=M/m$。对任意实权向量 $v$，
$$
 \mathbb E_s e^{t\langle v,Y-\mu(s)\rangle}
 \le \exp(qt^2\|v\|_2^2/2). \tag{C5}
$$
标准化协方差至多 $q I$，因此 [Q42 的高斯乘积界](../future-information/probe-energy.md) 可以用指数 $q$。具体地，把 G3 热方程证明中的 $\tfrac12\ln P_t(F_i^2)$ 改为 $q^{-1}\ln P_t(F_i^q)$，求导余项变成 $\tfrac12\nabla U^\top(qI-\Gamma)\nabla U\ge0$。对给定 $X_i$ 的条件矩母函数应用此界，再按条件 Jensen 不等式把 $q$ 次幂放进期望即可。最后一个符号的对数矩母函数二阶导是倾斜后的方差，至多一。以最近均值向量判别时，真起点 $s$ 被另一点 $s'$ 击败的概率至多为 $\exp[-\|\mu(s)-\mu(s')\|_2^2/(8q)]$。

## C3　给定一个相对日程，何时能辨认任意多的日期？

对 C2 的任一个无限日程，只取任意长的有限前缀。有如下等价关系。

1. $\sum_i\delta(p_i)^2=\infty$。
2. 对任意有限个数目和任意小的正错误率，可以选出相应数目的起点，只读每只探头的符号就能达到逐项错误率要求。
3. 在所有有限候选表、先验和探头联合测量下，起始日期互信息没有统一上限。

**由第一项到第二项。** 写 $d_i=\delta(s+p_i)$，$\Delta_i=d_i-\delta(s+p_i+w_i+1)$。单调性给出 $\sum_i\Delta_i\le\delta(0)$。由 (C1)–(C3)，
$$
 c_0(d_i-\Delta_i)-\frac{\pi^2D}{3h^2 w_i^2}d_i
 \le4\pi^2(V_s(f_i)-V_\infty(f_i))
 \le\left(1+\frac{\pi^2D}{3h^2 w_i^2}\right)d_i .
$$
取 $W$ 使 $\pi^2D/(3h^2W^2)\le c_0/2$，就有 $d_i\le C(|\mu_i(s)-\mu_i(\infty)|+\Delta_i)$，因为指数函数的导数绝对值在 (C4) 的方差区间有正下界。对每个固定 $s$，有 $s+p_i\le p_{i+\lceil s\rceil}$，故 $\sum_i d_i^2=\infty$。于是每个起点的均值向量离参考均值的平方距离无界，然而对每个固定有限前缀，均值向量在 $s\to\infty$ 时收敛到参考。

给定所需日期数 $J$，先取一个起点。对所有已选起点，把前缀加长到它们都离参考超过 $2R$，再把下一个起点推到在此前缀离参考小于 $R$ 的位置。反复进行即可在最后一个公共前缀上使所有点对相距至少 $R$。用 (C5)，任一真起点的误判率都至多 $(J-1)e^{-R^2/(8q)}$。均匀先验上对是否命中作二元分组，若成功率至少 $p$，互信息至少为 $p\ln J-\ln 2$，所以第二项蕴含第三项。这里可以把最早的候选也选在任意晚的时间。实验没有分辨所有相邻日期的保证。

**第三项蕴含第一项。** 若平方和收敛，则即使直接交出高斯样本，也有统一上界。对角元差由上式得 $\lvert(M_s-M_\infty)_{ii}\rvert\le C d_i$。在 $j>i$ 的交叉元中，(C2) 的局部项消失，另一个核的差由 $d_i r/(e^{hr}-1)$ 控制。支撑间距至少 $j-i$，将此核截到 $r\ge j-i$ 后的行列积分至多 $C d_i e^{-h(j-i)/2}$，再乘两窗导数的二范数，得到相同形式的上界。因此
$$
 \|M_s-M_\infty\|_{\rm HS}^2\le C\sum_i d_i^2\le C\sum_i\delta(p_i)^2.
$$
高斯样本对参考样本的相对熵为 $\tfrac12\sum_\ell(\lambda_\ell-1-\ln\lambda_\ell)$，$\lambda_\ell$ 是 $M_\infty^{-1/2}M_s M_\infty^{-1/2}$ 的本征值。由 (C4)，它们在固定正紧区间内，上式至多为常数乘刚得到的平方范数。探头任意联合测量都是从这些样本经同一条件分布得到，故按 Q03 所用的共同参考分解，所有先验的互信息一致有界。这与第三项矛盾。

## C4　先按各时刻的尺度计价，分界是三次方

把 [Q40](../future-information/probe-energy.md) 的每窗共形激发能写成 $\int a(s+u)|f_i'(u)|^2du/(4\pi)$。先在被积式中除以各自的 $a(s+u)$，再相加，定义
$$
 E_i^{\rm loc}=\frac1{4\pi}\int|f_i'(u)|^2du.
$$
这是按各时刻的尺度换算正的梯度项，计价严于窗末统一换算。它是明确规定的预算，没有把它认作任意控制电路的瞬时功率积分。$Z_i$ 的符号独立且等权，忽略结果后各次位移的能量交叉项均值为零。耦合期间的近场能、维持仪器的功和时序资源没有从此式推出。

在 C2 的窗族内存在一套相对日程，使 $\sum E_i^{\rm loc}$ 不超过任意预定的正数且 C3 的可靠日期数无界，当且仅当
$$
 \boxed{\int_0^\infty\delta(t)^3dt=\infty .} \tag{C6}
$$
若收敛，则在给定预算和固定 C2 常数下，全部合格日程有统一信息界。

**必要性。** 零边界的 Poincaré 不等式给 $E_i^{\rm loc}\ge \pi/(4w_i^2)$。用 $\delta^2$ 递减和各窗不交，
$$
 \begin{aligned}
 \sum_i\delta(p_i)^2
 &\le\delta(0)^2+\sum_i\delta(p_i+w_i)^2\\
 &\le\delta(0)^2+
 \left(\sum_i w_i^{-2}\right)^{1/3}
 \left(\sum_i w_i\,\delta(p_i+w_i)^3\right)^{2/3}\\
 &\le\delta(0)^2+
 \left(\sum_i w_i^{-2}\right)^{1/3}
 \left(\int_0^\infty\delta(t)^3dt\right)^{2/3}.
 \end{aligned}
$$
套用 C3 的高斯上界。

**充分性。** 任取一个固定的归一化光滑窗形。设 $a_j=2^{-j}\delta(0)$，$j=0,1,\ldots$。发散时 $\delta(0)>0$，每个带 $a_j/2<\delta(u)\le a_j$ 是有限长区间，记长度为 $\ell_j$。它们仅用于设计相对于开始信号的日程，程序不读取真实的 $\delta(s+u)$。令
$$
 U_{-1}=1,\qquad U_j=1+\sum_{k=0}^j \ell_k a_k^3,\qquad
 w^{(j)}=A\sqrt{U_j}/a_j .
$$
此时 $U_j\to\infty$。每个带只取能放得下的 $n_j=\lfloor\ell_j/(2w^{(j)})\rfloor$ 个完整格。格长为两倍窗宽，前半格开窗。$A$ 足够大时所有窗宽至少为 $W$。总预算
$$
 \sum_i E_i^{\rm loc}
 \le\frac{D}{8\pi A^3}\sum_{j\ge0}\frac{U_j-U_{j-1}}{U_j^{3/2}}
 \le\frac{D}{4\pi A^3},
$$
最后一步把每项和 $\int_{U_{j-1}}^{U_j}x^{-3/2}dx$ 比较。与此同时
$$
 \sum_i\delta(p_i)^2\ge \sum_j n_j a_j^2/4
 \ge\frac1{8A}\sum_j\frac{U_j-U_{j-1}}{\sqrt{U_j}}
 -\tfrac14\sum_j a_j^2=\infty .
$$
因为中间的每项分式至少为 $\sqrt{U_j}-\sqrt{U_{j-1}}$。增大 $A$ 可以把预算压到任意小。由 C3，一份事先规定的相对日程已经足够。

## C5　如果按每个窗结束时的频率计价

恢复 Q40 的字面定义。窗末按实际支撑终点 $p_i+w_i$ 计算，
$$
 E_i^{\rm end}(s)=\frac1{4\pi}
 \int\frac{a(s+u)}{a(s+p_i+w_i)}|f_i'(u)|^2du,\qquad
 e^{-H_0w_i}E_i^{\rm loc}\le E_i^{\rm end}(s)\le E_i^{\rm loc}.
$$
在 C2 的窗族内，能使所有起点都满足任意预定的正累计预算且 C3 的可靠日期数无界，当且仅当
$$
 \boxed{\int_0^\infty\frac{\delta(t)^2}{\ln(2+t)}dt=\infty .} \tag{C7}
$$

**必要性。** 若总预算至多 $B$，前 $n$ 窗的平均宽度为 $\bar w_n$，则由 Poincaré 不等式和 $e^{-H_0 w}/w^2$ 的凸性，
$$
 B\ge\frac{\pi n}{4}\frac{e^{-H_0\bar w_n}}{\bar w_n^2}.
$$
故 $\bar w_n\ge\ln n/(2H_0)$ 对足够大的 $n$ 成立，否则右端至少按 $\sqrt n/(\ln n)^2$ 发散。于是 $p_{n+1}\ge c n\ln n$。对任意常数 $c>0$，在尾部用 $t=c x\ln x$ 换元，$dt/\ln(2+t)$ 与 $dx$ 之比在固定正数之间。单调积分判别表明 (C7) 收敛时 $\sum_i\delta(p_i)^2$ 统一受限。此结论只需预算对某一个起点成立。

**充分性。** 令 $w_i=A\ln(i+2)$，$p_1=0$，$p_{i+1}=p_i+2w_i$。有 $p_i\asymp i\ln i$，同一积分判别给出 C3 的发散条件。选非负光滑归一化窗形 $\psi_0,\psi_1$。前者支撑在 $[1/4,3/4]$，后者支撑在 $[0,1]$ 且内部严格正。对宽度 $w$ 用
$$
 \psi_w=\frac{\psi_0+e^{-h w}\psi_1}{\|\psi_0+e^{-h w}\psi_1\|_2}.
$$
归一化分母至少为一，导数平方积分一致有界。将它按 C2 缩放，实际支撑到窗末，未在关机之后另加一段空白。主项的导数在最后四分之一段为零，尾部项系数很小，所以
$$
 \sup_s E_i^{\rm end}(s)\le C w_i^{-2}(e^{-h w_i/4}+e^{-2h w_i}).
$$
先取 $A$ 使 $h A/4>1$，再让 $A$ 增大，整个可和上界趋零。这样的极弱尾部清楚显示窗末计价对脉冲形状的敏感性。大部分位移造成的激发到关窗时已经红移，不能把这个预算当成早先器件所付出的全部代价。

## C6　临界幂律下，连形状也可以固定

若 $\delta(t)=b(1+t)^{-\gamma}$ 且 $b,\gamma>0$，C4 的无界条件是 $\gamma\le1/3$，C5 是 $\gamma\le1/2$。后一条在临界点仍为发散的对数积分。以下构造只伸缩同一条在内部严格正的窗形，避免依赖 C5 中随宽度调节的尾部系数。

在 $0<x<1$ 取 $\psi(x)=c\exp[-1/x-\exp(1/(1-x))]$，其余为零，$c$ 使二范数为一。它处处光滑，支撑是整个 $[0,1]$。在 $x\ge1/2$ 有 $|\psi'(x)|^2\le C\exp[-\exp(1/(1-x))]$，因为双指数衰减吸收了导数因子。对足够大的 $w$，在 $1-x\ge1/\ln w$ 的部分，按窗末换算的权重至多 $e^{-hw/\ln w}$。在其余部分，窗形导数平方至多 $C e^{-w}$。所以
$$
 \sup_s E^{\rm end}(s)\le Cw^{-2}(e^{-hw/\ln w}+e^{-w}).
$$
取 $w_i=A\ln(i+2)\ln\ln(i+e^e)$，仍用两倍宽度的格长。固定 $A$ 时 $(w_i/\ln w_i)/\ln i\to A$，先选 $A$ 足够大使上界可和。再增大 $A$，由可和控制，总预算趋零。此时 $p_i\asymp i\ln i\ln\ln i$。即使 $\gamma=1/2$，也有 $\sum_i\delta(p_i)^2=\infty$，由 C3 得到任意多个可靠日期。

以上反例只动了探头的开窗规律。它没有让一台有限硬件的仪器永远运转，也没有保证能分开任意晚的两个相邻日期。[Q57](../future-information/resolution.md) 在相同场模型下仍给出相邻日期辨别优势趋零的上界。
