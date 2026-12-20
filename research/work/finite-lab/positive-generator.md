# A　总能量有下界时，未来区域还能只进不退吗

## A1　先确定在哪个系统里说热平衡

**重返 EQ61–EQ69。** 这次增加一个条件，平移这些读数的同一个时间，可以在某个希尔伯特空间上由有下界的总能量实现。先说明热态和这个实现各需覆盖多大范围。时间用 $\beta\hbar$ 作单位，$0<\beta<\infty$。把能量零点下移后，正能实现写成 $U_t=e^{itH}$，$H\ge0$，此处 $H$ 已乘 $\beta$。

设 $\alpha$ 是逐点超弱连续的冯诺依曼代数自同构群，$M_0$ 是共用单位的冯诺依曼子代数，$\alpha_t(M_0)\subseteq M_0$ 对 $t\ge0$ 成立。令
$$
 \mathcal D=\bigcup_{r\ge0}\alpha_{-r}(M_0),\qquad N_0=\mathcal D'' .
$$
这是递增并及其弱闭包。$N_0$ 是包含 $M_0$ 的最小双向不变冯诺依曼代数。只在 $N_0$ 上要求 $\omega_0$ 为相对 $\alpha$ 的正规 KMS 态。更大系统有同一时间的正规 KMS 态时，限制到 $N_0$ 即可。仅知道某一时刻一间实验室的密度矩阵呈 Gibbs 形式，尚未给出这一条件。

在 $\omega_0$ 的 GNS 表示 $\pi$ 中写 $N=\pi(N_0)$、$M=\pi(M_0)$，记像上的向量态为 $\omega$。正规表示的核是中心投影生成的理想，像是冯诺依曼代数，见 [Pillet 的量子动力系统讲义第 2 节](https://pillet.univ-tln.fr/data/pdf/qds.pdf)。由 [Pillet 的模理论讲义定理 4](https://pillet.univ-tln.fr/data/pdf/Tomita-Takesaki_theory.pdf)，KMS 向量在 $N$ 上分离，所以 $\omega$ 忠实。若 $\ker\pi=(1-c)N_0$，则 $c$ 恰是 $\omega_0$ 的支撑。确实，$\omega_0(X^*X)=0$ 等价于 $\pi(X)=0$，也等价于 $Xc=0$。平稳性使 $c$ 固定。由此在像上仍有同一时间的 KMS 条件，仍记其动作为 $\alpha$，且 $N=\bigvee_{r\ge0}\alpha_{-r}(M)$。此处没有假设 $c\in M_0$。

对原来的每个分支 $0\le\phi_i\le\omega_0|_{M_0}$，支配关系和 Cauchy 不等式使它在 $\ker(\pi|_{M_0})$ 上为零。故它唯一地降为 $M$ 上的 $\bar\phi_i$，由正规态支配故正规。正效应 $A_i$ 同时降为 $\pi(A_i)$。商映射不改变对偶范数，因此原误读率 $\epsilon$ 和等待差别满足
$$
 1-\epsilon=\sum_i\bar\phi_i(\pi(A_i)),\qquad
 T(t)=\frac12\sum_i\|\bar\phi_i\circ\alpha_t-\bar\phi_i\|_{M_*}\quad(t\ge0).
$$
原来的 $T$ 在这里是严格相等的量。以下总取有限个分支且其和为相应的热态限制。

## A2　所有不随时间改变的量都在未来区域里

**新增方法。** 用不动元和最小双向包络检验单向性。只要 $\omega$ 在 $N$ 上忠实、正规、平稳，便有
$$
 N^\alpha=\{X\in N:\ \alpha_t(X)=X\ \text{对所有 }t\}\ \subseteq M .
$$
对这样的 $X$，用上引量子动力系统讲义的 Kaplansky 稠密定理取一致有界的网 $Y_j\in\alpha_{-r_j}(M)$，使 $\|(Y_j-X)\Omega\|\to0$，其中 $\Omega$ 表示 $\omega$。移回未来，$Z_j=\alpha_{r_j}(Y_j)\in M$，由平稳性 $\|(Z_j-X)\Omega\|\to0$。取超弱聚点 $Z\in M$。向量矩阵元表明 $Z\Omega=X\Omega$，分离性给 $Z=X$。

在 A1 的有限正温条件下，$N$ 的中心逐点固定。理由是中心元与任何量交换，沿用 EQ12 的 KMS 条带周期延拓论证即可。于是 $Z(N)\subseteq M$。令
$$
 z=\bigvee\{e\in Z(N):\ e=e^*=e^2,\ eM=eN\}.
$$
有 $z\in M$ 且 $zM=zN$。事实上有限个合格投影的并仍合格，对每个 $X\in N$ 取这些并乘 $X$ 的强极限便得 $zX\in M$。在 $z$ 这一部分，未来可用的量已覆盖双向包络。因子即中心只有标量的代数，若 $N$ 是因子且 $M\ne N$，则 $z=0$。

## A3　同一个时间若在包络上有正能实现

**重返 EQ24、EQ64。** 先假设 $N_0$ 在其原表示上由强连续正能酉群实现时间平移。由 [Neeb 定理 2.2 所述的 Borchers–Arveson 定理](https://doi.org/10.1017/S0017089513000268)，在双向不变的 $N_0$ 内可以选到实现同一动作的酉群。取它的 $\pi$ 像 $V_t\in N$。由于同一群的各元彼此交换，$\alpha_t(V_s)=V_s$。A2 给出 $V_s\in M$。于是 $V_s M V_s^*=M$ 对所有实数 $s$ 成立，最小性给出
$$
 \boxed{M=N.}
$$
更一般地，若一个中心投影 $e$ 上的时间可由 $eN$ 内的酉群实现，则把这些酉在补块上置零，仍得到不动元。同理有 $eM=eN$，故 $e\le z$。这里使用 Borchers–Arveson 定理的对象始终是双向不变代数。

在 $M=N$ 时，A1 的分支已经给出包络热态的分解。拉回 $N_0$ 可得和为 $\omega_0$ 的唯一正延拓，因为任何这种延拓都受 $\omega_0$ 支配。EQ24 立即适用。譬如取其变分上界中的 $\delta=1/2$，以 $|\sin(tu)|\le tu$ 控制 $0<u\le1$，并用 $1-e^{-2u}\ge(1-e^{-2})\min(u,1)$，得
$$
 \sup_{0\le t\le S}T(t)\ \le\
 \frac{4\max(1,S)}{1-e^{-2}}\sqrt{\epsilon}.
$$
这一步无须任何读数带宽或热态平均能量上限。由 EQ64，在所述模型中若误读率趋零，读数的折叠频谱也必一致紧。KMS 表示中固定热向量的标准时间生成元本身可以有双向谱，A3 只要求存在正能实现。

## A4　只在未来区域给出正能实现

**重返 A3，撤去对包络表示的要求。** 令 $\mathcal B=M_0$，或者取 $M_0$ 中含单位、超弱稠密、对正时刻封闭的 $C^*$ 子代数，并在后一情形要求每个元素的时间轨道范数连续。仅给保幺 $*$ 表示 $\theta:\mathcal B\to B(\mathcal K)$，允许有核，定义在整个 $M_0$ 时也允许不正规。要求强连续 $U_t=e^{itH}$ 满足 $H\ge0$ 及
$$
 U_t\theta(X)U_t^*=\theta(\alpha_t X)
 \qquad(t\ge0,\ X\in\mathcal B).
$$
任取 $B(\mathcal K)$ 上的态 $\rho$，允许不平稳。定义
$$
 P_R=1_{[0,R]}(H),\qquad
 \delta=\lim_{R\to\infty}\rho(P_R),\qquad
 D=\tfrac12\|\rho\circ\theta-\omega_0|_{\mathcal B}\|.
$$
极限由单调性存在。正规 $\rho$ 一定给 $\delta=1$，即使平均能量无穷。对任意态，若 $\sup_R\rho(\min(H,R))$ 有限，也有 $\delta=1$。以下证明
$$
 \boxed{D\ \ge\ \max(0,\delta-\omega(z)).} \tag{A1}
$$
先将 $\theta$ 代数地延到 $\mathcal D_{\mathcal B}=\bigcup_{r\ge0}\alpha_{-r}(\mathcal B)$，规定
$$
 j(\alpha_{-r}X)=U_{-r}\theta(X)U_{-r}^*\qquad(r\ge0,\ X\in\mathcal B).
$$
用更大的 $r$ 写同一元素时，$X$ 相应向前移动，协变性保证右边不变。故 $j$ 是收缩的保幺 $*$ 表示，并对所有实时间协变。

取 $\rho\circ\operatorname{Ad}U_s$ 沿 $s\to+\infty$ 的任一弱星聚点 $\lambda$，这里 $\operatorname{Ad}U_s(Y)=U_sYU_s^*$。对固定 $X\in\mathcal D_{\mathcal B}$，只要 $s$ 足够大，$\alpha_sX$ 就在 $\mathcal B$ 内。由热态平稳性，
$$
 |\lambda(j(X))-\omega_0(X)|\le 2D\|X\|,\qquad
 \lambda(P_R)=\rho(P_R).
$$
聚点可能失去正规性。下一步单独找出仍有强连续正能实现的部分。

## A5　取聚点后如何保住正能量

以 $(\sigma,\mathcal H_\lambda,\xi)$ 表示 $\lambda$ 的 GNS 三元组，令
$$
 \mathcal L=\overline{\bigcup_{R>0}\sigma(P_R)\mathcal H_\lambda},\qquad
 Q=\operatorname{proj}_{\mathcal L}.
$$
则 $\|Q\xi\|^2=\delta$。在每个 $\sigma(P_R)$ 的像上，$\sigma(U_t)$ 由有界正算符 $\sigma(HP_R)$ 实现。这些子空间约化该群，故在 $\mathcal L$ 上由稠密性得到强连续群，生成元谱包含于 $[0,\infty)$。证明只用各个有限窗，不需要把 $\sigma$ 与无穷谱积分交换。

取 $\mathcal D_{\mathcal B}$ 内时间轨道范数可微的元素，令 $\mathcal A$ 为它们的范数闭包。这些元素组成双向不变的 $*$ 代数，且 $\pi(\mathcal A)''=N$。确实，对 $\mathcal D_{\mathcal B}$ 的元素用紧支光滑近似单位沿时间卷积。在 $\mathcal B=M_0$ 时用超弱积分，卷积落在包含整段轨道的某个 $\alpha_{-r}(M_0)$ 内。在较小的 $\mathcal B$ 情形用范数积分，同样落在某个 $\alpha_{-r}(\mathcal B)$ 内。平移卷积核在 $L^1$ 中可微，故卷积的时间轨道范数可微。近似单位给出超弱收敛，结合 $\pi$ 正规即得所称稠密性。$j$ 也按范数延拓到 $\mathcal A$。

若 $Y=j(X)$ 且 $X$ 时间范数可微，则 $i[H,Y]$ 有界。具体地，对 $\psi\in\operatorname{Dom}H$ 微分 $U_tY\psi=(U_tYU_t^*)U_t\psi$，得 $Y\psi\in\operatorname{Dom}H$ 及交换子公式。因此对 $S>0$ 有
$$
 \|(I-P_S)YP_R\|\le\frac{\|HYP_R\|}{S}
 \le\frac{R\|Y\|+\|[H,Y]\|}{S}.
$$
施加收缩表示 $\sigma$，让 $S\to\infty$，便得 $\sigma(Y)$ 保持 $\mathcal L$。对伴随同理，再取范数闭包，故 $\mathcal L$ 约化 $\sigma(j(\mathcal A))$。这一段处理了聚点表示中高频会不会破坏正能实现的问题。

## A6　正能表示与热态之间的距离

**完成 A4。** 若 $\mathcal L=0$，式 A1 立即成立。否则在两个 GNS 空间的直和上写
$$
 \Pi(X)=\pi(X)\oplus\sigma(j(X)),\qquad
 \mathcal R=\Pi(\mathcal A)''.
$$
记 $p$ 为压到第一空间的正规表示，$q$ 为压到第二空间中 $\mathcal L$ 的正规表示。A5 保证压缩确为表示，且 $p(\mathcal R)=N$。取中心投影 $E\in Z(\mathcal R)$ 使 $\ker q=(1-E)\mathcal R$。于是 $q$ 在 $E\mathcal R$ 上到 $q(\mathcal R)$ 为同构，$E$ 在 $\mathcal L$ 上作用为单位。这里使用的基本事实是超弱闭双侧理想由中心投影生成，取理想中所有投影的上确界即可。该上确界属于理想，受酉共轭不变，并支撑理想中每个元素。

由 A5 和协变性，$q(\mathcal R)$ 在 $\sigma(U_t)|_{\mathcal L}$ 的共轭下双向不变。在这里应用 A3 所引的 Borchers–Arveson 定理。把得到的内实现酉群经 $q$ 提回 $E\mathcal R$，记为 $W_t$。对 $X\in\mathcal A$，有
$$
 W_t\Pi(X)W_t^*=E\Pi(\alpha_tX).
$$
两边都在 $E\mathcal R$，经 $q$ 后相等，故原式成立。令 $e=p(E)$，它在 $N$ 的中心。作用 $p$ 后，用 $\pi(\mathcal A)$ 的超弱稠密性延拓，得到 $p(W_t)$ 在 $eN$ 上实现 $\alpha_t$。A3 给 $e\le z$。

最后，在 $\mathcal R$ 上比较向量 $\Omega\oplus0$ 和 $0\oplus\xi$ 的态。前者给 $E$ 的概率为 $\omega(e)\le\omega(z)$，后者给 $E$ 的概率至少为 $\|Q\xi\|^2=\delta$。A4 的差值界由范数连续性传到 $\mathcal A$，再由商范数传到 $\Pi(\mathcal A)$，由 Kaplansky 稠密性传到 $\mathcal R$ 的单位球。在 $2E-I$ 上应用即得式 A1。$E$ 只用于证明范数界，无须假设它是手头的一只具体读头。

## A7　逼近整个未来与逼近有限次实验

**重返 EQ66。** 若 $\delta=1$ 且 $D=0$，则 $\omega(z)=1$。由忠实性得 $z=I$，A3 的等待界成立。若 $N$ 是因子且 $M\ne N$，则每个正规正能态都给 $D=1$。这允许任意平均能量。该距离取遍整套未来可用的测量，未声称一张事先指定的有限实验表就能达到它。

若固定 $\theta,H$，有一列态 $\rho_n\circ\theta$ 在 $\mathcal B$ 上逐点趋于热态限制，则对每个有限 $R$，
$$
 \limsup_n\rho_n(P_R)\le\omega(z).
$$
取达到上极限的子列，再在 $B(\mathcal K)$ 的态空间取弱星聚点。这个聚点满足 $D=0$，将式 A1 用于它即可。特别在 $z=0$ 时，能量在每个固定有限窗中的概率都趋零。一般只要 $z\ne I$，由 $H\ge R(I-P_R)$ 可知这些态的平均能量必趋于无穷。平均值可按截断期望上确界解释。

EQ66 的整条线由右半轴反向平移生成。取 $\mathcal B$ 为右半轴的费米正则反对易代数，波包平移在二范数连续，因而产生、湮灭算符及其生成代数的时间轨道范数连续。全线热表示为因子，见 [Pillet 的 Araki–Wyss 讲义定理 2](https://pillet.univ-tln.fr/data/pdf/Araki-Wyss_representation.pdf)。左半轴中任一单位模式的占据投影与右半轴全部生成元对易，但与自身模式的产生算符不对易，故 $M\ne N$。由此 $z=0$。把单粒子谱重新解释成正能粒子与空穴时，若仍要求同一平移，就无法用正规态保留这份完整半轴热分布。

## A8　全域真空能否同时给出同一时间的热态

**重返 EQ63，新增基态谱条件。** 假定 A4 的 $\rho$ 来自 $H\Omega_+=0$ 的单位向量，且 $D=0$。对任意自伴 $X\in\mathcal B$，在 $t\ge0$ 时有
$$
 \omega_0(X\alpha_tX)
 =\langle\theta(X)\Omega_+,e^{itH}\theta(X)\Omega_+\rangle .
$$
两边的负时值均为正时值的复共轭，故整个相关谱都相同。右边仅有非负频率，左边据 EQ63 满足有限正温详细平衡，故谱只能集中于零。由此 $\alpha_t(\pi(X))\Omega=\pi(X)\Omega$。用分离性与稠密性得 $M$ 上的时间动作平凡，最小性给 $M=N$。KMS 条件还表明此时 $\omega$ 是迹态。这个结论要求两边使用同一时间，无法套到用另一种运动定义的局部热性。

## A9　去掉有限温条件，读前能量为零也不够

**重返 EQ66–EQ70、EQ75–EQ76。** 在 EQ66 的全线平移模型中只换参考态。此节设 $\hbar=1$，时间用任意固定单位，$h=i\partial_x$。取 $C_\infty=1_{(-\infty,0)}(h)$，即 Fourier 变量 $k>0$ 的投影。令 $\mathfrak h_-$、$\mathfrak h_+$ 为 $h$ 的负、非负谱空间，$h_\pm$ 为相应限制。在 $\mathfrak h_+\oplus\overline{\mathfrak h_-}$ 的反对称 Fock 空间表示
$$
 a(f)=b(f_+\oplus0)+b^*(0\oplus\overline{f_-}),\qquad
 H=d\Gamma(h_+\oplus(-\overline{h_-}))\ge0 .
$$
这里 $b$ 为 Fock 湮灭算符。由反对易关系，真空的协方差为 $C_\infty$。共轭空间上负号使第二项的波包变为 $\overline{e^{ith_-}f_-}$，故实现的恰是同一右移。真空满足 $H\Omega_+=0$。这是上引 Araki–Wyss 讲义第 3 节的投影情形。

直接使用 EQ66 的实波包、EQ68 的双份分解和半轴占据读头。辅助模式仅定义半轴上的正分解，分支由该限制态支配，故在半轴弱闭包上有正规延拓。EQ67 里热乘子替换为阶跃的误差现为零，EQ70 的对数坐标直接取 $u=\ln x$。因此同样的压缩算符和积分给出
$$
 n^2\epsilon_n\longrightarrow\frac{\pi^4}{2},\qquad
 \liminf_{n\to\infty}T_n(t)\ge\frac12\quad(t>0\text{ 固定}).
$$
预读总能量的所有正阶矩都为零。若连有限正温条件一起撤去，单凭这份预读能量信息就不能控制误读趋零的极限。

若限制指定平方根测量后留在系统里的能量，基态下仍可控制。EQ62 的估计只用平稳性。EQ63 中的正弦积分因单边谱可把 $\tanh(x/2)$ 换成 $1$，EQ64 的证明相应取常数 $c=1$。此时平方根读头 $K_i=\sqrt{A_i}$ 的读后平均能量正是 $\sum_i\|H^{1/2}K_i\Omega_+\|^2$，允许无穷。EQ75 的尾界也取 $c=1$，故当误读率趋零时，一致有界的读后能量保证一致谱紧和有界时间内 $T\to0$。这说明上面的真空例子中读后平均能量必发散。例子没有给出任何能够免费保留分支标签的实体装置。

附带程序 positive_generator.py 在有限矩阵中核查 A1、A3 和 A5 的估计，并对本节波包的自相关与 EQ70 的两个卷积核做双网格积分。$n=2048$ 时算得 $n^2\epsilon_n\approx48.607$，在波包支撑错开后 $T$ 的下界约为 $0.49998$。数值只核对这些算式，A4–A6 的无限维结论由上述证明给出。
