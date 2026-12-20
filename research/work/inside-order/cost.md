# E　同一台读者，能否从头到尾几乎不打扰它？

**重返 [A9–A11](arrow.md)、[R27](../one-record/direction.html#p5)、[V40](../internal-reader/phasecost.md)。** A9 问全部允许准备中的最坏损失，A11 将一条特定轨道的损失压得很小，却把平均能量抬高了。现在给这条轨道固定的平均能量，研究成功幅度、读一下离开准备空间的风险，以及写入发生在多宽的时间段里。与 V40 不同，这里不提供离散梯子上的独立参照。

## E1　把单向记录化成波形

沿用 A1 的全体输入单调假设，恢复 $\hbar$。令 $A_\pm$ 为两个强极限，$D=A_+-A_-$。本篇对具体归一初态 $\psi$ 写
$$
 p(t)=\langle\psi,A_t\psi\rangle,\quad
 c_\psi=\langle\psi,D\psi\rangle,\quad E=\langle H\rangle_\psi .
$$
取 $0<c_\psi\le1$，$0<E<\infty$。能量从谱底计，允许无穷方差。相同方法适用于混态，只要给它附加惰性纯化。在不同日期各做一次 A9 意义下的诊断，
$$
 l_\psi(t)=2\langle\psi,(A_t-A_t^2)\psi\rangle,\qquad
 \mathcal L=\int_{\mathbb R} l_\psi(t)\,dt .
$$
$\mathcal L$ 的单位是时间。它表示如果选在不同阶段读一次，所有风险随时间积分的面积。不能当成同一份宇宙内实际发生的累计错误次数，更不能当成散热量。装置在自然运行时没有按外部日历读表。

下面给出适用于非归一增量的波形表示。协变时间测量及其能量界的背景见 [Brunetti 与 Fredenhagen](https://arxiv.org/pdf/quant-ph/0207048#page=2)。在 $\operatorname{Dom}H$ 上，取半正定型
$$
 b(\xi,\eta)=\tfrac i\hbar(\langle H\xi,A\eta\rangle-\langle\xi,AH\eta\rangle).
$$
半正性来自单调性。除去零范数向量再完备化得辅助空间，记商映射为 $J$。它在 $H$ 的图范数下连续。取 $(W\xi)(t)=JU_t\xi$，对定义域中的向量积分便有
$$
 \int_s^u\|(W\xi)(t)\|^2dt=\langle\xi,(A_u-A_s)\xi\rangle .
$$
让两端走到无穷，$W$ 便可延拓成到向量值 $L^2(\mathbb R)$ 的收缩，并满足
$$
 W^\dagger W=D,\qquad A_t=A_-+W^\dagger \mathbf1_{(-\infty,t]} W,\qquad
 (WU_s\psi)(t)=(W\psi)(t+s).
$$
把 $W\psi$ 写成
$$
 (W\psi)(t)=\frac{1}{\sqrt{2\pi\hbar}}\int_0^\infty e^{-itu/\hbar} f(u)\,du
$$
（按平方平均理解）。最后一个平移恒等式说明，傅里叶变换后的 $W$ 交织两组按能量的谱投影。确实可对所有矩阵元用有限测度傅里叶变换的唯一性。故 $f$ 没有负频率，
$$
 \int\|f(u)\|^2du=c_\psi,\qquad
 \int u\|f(u)\|^2du=\langle H^{1/2}\psi,D H^{1/2}\psi\rangle\le E .
$$
这也给出 A3 的另一种证明。每份准备的 $p$ 都绝对连续，几乎处处有 $p'(t)=\|(W\psi)(t)\|^2$。

## E2　风险面积必有一个正下界

将原空间等距嵌入三份空间的直和，
$$
 V\xi=(A_-^{1/2}\xi,\ W\xi,\ (I-A_+)^{1/2}\xi),\qquad
 Q_t=\operatorname{diag}(I,\mathbf1_{(-\infty,t]},0).
$$
则 $A_t=V^\dagger Q_tV$，$l_\psi(t)=2\|(I-VV^\dagger)Q_tV\psi\|^2$。第二个分量中，负能量部分与整个 $V$ 的像正交。只计算这部分便得下界。

截断时间波形以后，输出能量 $-v<0$ 上，除模长为一的因子及常相位外，振幅为
$$
 \frac1{2\pi}\int_0^\infty\frac{e^{-itu/\hbar}f(u)}{u+v}\,du .
$$
可先在半轴上插入 $e^{\eta(s-t)}$，$\eta>0,\ s\le t$，再取极限。对 $v$ 远离零的有界区间，核在 $u$ 上平方可积，逼近先得该段公式。对 $t$ 取平方积分用 Plancherel，对 $v$ 放宽到全部正半轴用单调收敛。由于 $\int_0^\infty (u+v)^{-2}dv=1/u$，得到
$$
 \boxed{\mathcal L\ge\frac{\hbar}{\pi}\int_0^\infty
 \frac{\|f(u)\|^2}{u}\,du\ \ge\ \frac{\hbar c_\psi^2}{\pi E}.} \tag{E1}
$$
右侧用加权柯西不等式。只要 $c_\psi>0$，最后一步就不能精确取等，因为可积能量密度不能集中在一个单点。

若整个允许空间只含 $[0,B]$ 的能量，$B$ 在本节是能量单位，则还要加上输出能量超过 $B$ 的部分。积分的权改成 $1/u+1/(B-u)$，从而 $\mathcal L\ge4\hbar c_\psi/(\pi B)$。仅限制初始波包的谱支撑不够，证明需要在整个允许空间之外计算。

## E3　不可能同时把写入压得很窄、把风险面积压到最低

取正能量半轴上的完整 $L^2$ 空间，$H$ 乘以 $u$。使用 A7 的傅里叶半轴效应，方向与 E1 一致。在这个实现中，$W$ 是从正能量子空间到时间波形的等距映射，没有其他损失。(E1) 第一个下界精确取等。$c_\psi<1$ 时额外加一条能量零、永远空白的分支，按 $1-c_\psi$ 权重制备。把活动分量的能量密度集中到 $E/c_\psi$ 附近，同时保持均值，该式最后的界可任意逼近。

为衡量写入持续多久，取归一密度 $p'(t)/c_\psi$ 的标准差 $\sigma$。它表示写好概率发生变化的时间宽度，未假定每轮都存在一个无人观察的跳变时刻。若方差无穷，以下下界仍然成立。使用两个无量纲数
$$
 R=\frac{\pi E\mathcal L}{\hbar c_\psi^2},\qquad
 S=\frac{E\sigma}{\hbar c_\psi}.
$$
给定上限 $R\le r$，$r>1$。对所有 A1 装置取最小 $S$，得精确的一维问题
$$
 \boxed{S_{\min}(r)^2=
 \min_{\substack{g\in H_0^1(0,\infty),\ g\ge0,\ \int g^2=1\\
 \int xg^2=1,\ \int g^2/x\le r}}
 \int |g'|^2 .} \tag{E2}
$$
$H_0^1$ 指波形有平方可积弱导数且在零点的边界值为零。

证明中先乘一个线性相位把时间均值移到零。令 $x=u/(E/c_\psi)$，将 $f$ 缩放为归一向量波形，再逐点取向量范数得到 $g$。时间二阶矩经 Plancherel 变成导数平方积分，取范数不会增加该积分。有限方差保证零延拓属于一阶 Sobolev 空间，因而在零点取零。E1 给 $\int xg^2\le1$，E2 的 (E1) 给 $\int g^2/x\le r$。若第一项小于一，伸长能量轴到均值一，导数项和倒数项都只会减少。反过来，任意这样的实波形放在上段的半轴装置上，时间均值为零，使所有约束和导数值同时实现。这一步改了装置与输入的设计，没有改变实验中途的控制。

## E4　风险预算足够大时，最短宽度是多少？

记 $g_s$ 为半直线狄利克雷算子
$$
 L_s=-\frac{d^2}{dx^2}+x+\frac{s}{x},\qquad s\ge0
$$
的正、归一化基态。写
$$
 M_s=\int xg_s^2,\quad B_s=\int g_s^2/x,\quad K_s=\int |g_s'|^2,
 \quad r_s=M_sB_s,\quad S_s=M_s\sqrt{K_s}.
$$
则 $1<r\le r_0$ 时找任一 $s\ge0$ 使 $r_s=r$，便有 $S_{\min}(r)=S_s$。$r\ge r_0$ 时最优值恒为 $S_0$。这里 $s$ 是计算参数，运行中无需外部调参。

**变分下界。** 波形 $\sqrt{M_s}\,g_s(M_s x)$ 的均值为一、倒数矩为 $r_s$。它在势 $M_s^3 x+sM_s/x$ 下为基态。任一其他满足均值一、倒数矩不大于 $r_s$ 的波形，其导数能量都不能更小，否则总能量低于基态。$s=0$ 时对倒数矩不必设限制，证明了预算充足的情形。

**覆盖全部中间预算。** 归一序列若 $\int(|g'|^2+xg^2)$ 有界，则在有限区间紧嵌入，远端质量至多为常数除以截断位置。靠近零有 $\int_0^\delta g^2/x\le\delta\int|g'|^2$。这些估计给基态存在，取绝对值并用开半轴上常微分方程的唯一性可选严格正解，两个归一正基态必相同（不同则有变号的基态线性组合，其绝对值在内部有零点）。同样的紧性、基态试函数的上下比较与各项下半连续性给出 $M_s,B_s,K_s$ 在每个有限 $s$ 连续，倒数项的远端由 $1/x$ 控制。$s$ 大时在 $\sqrt s$ 附近平移一个固定光滑窗，变分值至多 $2\sqrt s+O(1)$。又 $M_s+sB_s\ge2\sqrt{sM_sB_s}$，故 $r_s\to1$。连续性足以覆盖所需区间，无需预设严格单调。

**无额外限制的一端。** 若 $z_1$ 为 $\operatorname{Ai}(-z)$ 的首个正根，则 $g_0$ 正比于 $\operatorname{Ai}(x-z_1)$。对试函数作尺度变化取驻值，得 $2K_s=M_s-sB_s$。故
$$
 S_0=2(z_1/3)^{3/2}\simeq1.376,\qquad
 r_0=(2z_1/3)\int g_0^2/x .
$$
只限平均能量时的这个常数是 [Brunetti 与 Fredenhagen 的时间测量界](https://arxiv.org/pdf/quant-ph/0207048#page=6)。本篇又限制对整条准备轨道的投影读取损失。

## E5　逼近最低风险所付出的时间

对 (E2) 的任一可行波形，令 $w(x)=(x-1)/\sqrt x$。有 $\int w^2 g^2\le r-1$，且 $w'=(x^{-1/2}+x^{-3/2})/2$。由均值条件与 Jensen 不等式，
$$
 1\le\int w'g^2=-2\int wgg'\le 2\sqrt{r-1}\left(\int |g'|^2\right)^{1/2}.
$$
分部积分时零端的边界项由 $g^2(x)\le x\int_0^x|g'|^2$ 控制，远端可沿使 $\sqrt x g^2$ 趋零的子列，余项由柯西不等式控制。

反向取 $k=r/(r-1)>2$，概率密度 $g^2$ 为形状参数 $k$、速率 $k$ 的伽马密度。其均值一，倒数矩为 $k/(k-1)=r$，由对数导数直接算得 $\int |g'|^2=k^2/[4(k-2)]$。因此
$$
 \frac1{2\sqrt{r-1}}\le S_{\min}(r)\le
 \frac{r}{2\sqrt{(r-1)(2-r)}}\quad(1<r<2),
 \qquad
 \boxed{S_{\min}(r)\sim\frac1{2\sqrt{r-1}}\quad(r\downarrow1).}
$$
例如满幅变化且给定平均能量，把风险面积的预算收紧到下确界的 $1.01$ 倍，必有 $\sigma\ge5\hbar/E$，明确波形可做到不超过 $5.076\hbar/E$。若收紧到 $1.0001$ 倍，必有 $\sigma\ge50\hbar/E$。小风险面积的极限同时使这份记录失去局部定位“何时写好”的能力。

[复算程序](cost.py) 用积分与半直线差分独立检查常数、若干中间点及靠近端点的双边界。
