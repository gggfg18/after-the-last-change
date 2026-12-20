# F　当电荷也留下来，电场能不能和宇宙一起停住

## F1　撤掉无源假设，保留封闭空间与严格正曲率

**重返 HT53–55、HT67–69。** 封闭空间中，无源静电势满足齐次椭圆方程。带电物质会改变这个方程。这里先造一个单场静态解，再用两份有固定标号的场造一段真正经历变化的历史。两种模型分别规定物质律，各自全程不换方程。

取 $8\pi G=c=1$，$\Lambda=3/2$，$\nabla_a F^{ba}=J^b$，电荷 $q$ 所受四力为 $qF^a{}_b U^b$。在单位圆三球面 $(S^3,\gamma)$ 上令 $z$ 为嵌入四维欧氏空间后的最后一个坐标。固定 $a=1/100$，记
$$
 x=az,\quad D=a^2-x^2,\quad C=\cos x,\quad S=\sin x .
$$
在整个 $\mathbb R\times S^3$ 上取
$$
 g=-ds^2+h,\quad h=C^{-2}\gamma,\quad U=\partial_s,\quad
 F=-ds\wedge dx .
$$
这里 $x$ 仅用来写出解，物质律里没有位置输入。电场一形式 $dx$ 在两极为零，其余处非零。磁场为零。高度函数全局光滑，两极无需放置点电荷。已有带电 Einstein 静态宇宙的相关研究见 [Böhmer 与 Mussa](https://arxiv.org/abs/1010.1367)。以下特定度规、双流体闭合和有限停止构造均在这里单独检验。

## F2　把曲率、电荷和应力逐项对齐

用 $|\nabla x|_\gamma^2=D$、$\nabla^2_\gamma x=-x\gamma$。外微分给出 $dF=0$，Gauss 方程及电场能量给出
$$
 J=\rho_q U,\qquad
 \rho_q=\Delta_h x=-3xC^2+DCS,\qquad
 u=\tfrac12 DC^2 .
$$
空间电流恒为零。积分散度得全空间总电荷为零。静态电势方程乘 $x$ 积分得 $\int x\rho_q\,dV_h=-\int |dx|_h^2\,dV_h<0$。这正是 HT53 中失去的零右端。

用三维共形变换公式
$$
 \operatorname{Ric}_h=2\gamma+C^{-1}\nabla^2_\gamma C+
 (C^{-1}\Delta_\gamma C-2C^{-2}|\nabla C|_\gamma^2)\gamma
 =r_t h-dx\otimes dx ,
$$
$$
 r_t=2C^2+4xCS-D(C^2+2S^2),\qquad R=3r_t-2u .
$$
电场的空间应力是 $uh-dx\otimes dx$。因此只需给两种静止流体合计的密度与压力
$$
 \rho=R/2-\Lambda-u,\qquad
 p=\Lambda-R/6-u/3 .
$$
这些等式分别满足 $G+\Lambda g=T$ 的时间分量、空间迹与无迹部分，混合分量全为零。径向 Ricci 本征值 $r_t-2u$ 和两个切向本征值 $r_t$ 全都大于 $1.99$。任一非零零向量 $k$ 都有 $\operatorname{Ric}_g(k,k)>0$。$H^1(S^3;\mathbb R)=0$ 也照旧成立。这里用到了源，未利用磁通拓扑或零方向曲率取等。

## F3　没有环流，也没有外部支架

令 $\epsilon=\pm1$ 为每粒子电荷，两个组分都取四速 $U$。各自的粒子数密度、能量密度和压强取
$$
 n_\epsilon=(1+\epsilon\rho_q)/2,\qquad
 \rho_\epsilon=\rho/2,\qquad p_\epsilon=(p+\epsilon x)/2 .
$$
两种流体彼此无热交换、无摩擦、无粒子转化，只通过引力和电磁场耦合。直接求导得
$$
 p'=\rho_q,\qquad
 \rho'=11xC^2-DCS,\qquad
 dp_\epsilon=\epsilon n_\epsilon\,dx .
$$
末式表示两种压强梯度各自抵住电力。因 $U$ 平行，粒子数流散度为零，且
$$
 \nabla_a[(\rho_\epsilon+p_\epsilon)U^a U^b+p_\epsilon g^{ab}]
 =\epsilon n_\epsilon F^b{}_cU^c .
$$
每种物质分别正焓，满足 $\rho_\epsilon>p_\epsilon>0$，电磁场满足主导能量条件。每一条流线都固定在本来的空间点上。电荷分布虽然不均匀，电力不做功。这个结论到所写的连续介质为止，未把有正温度的物质说成微观粒子全停。

## F4　用同一条有正温和有限声速的状态方程闭合

不能只调几条随地点变化的压强曲线。用抽象参数 $\xi\in[-a,a]$，把 F3 的正组分函数记成 $n(\xi),r(\xi),P(\xi)$，分别对应粒子数密度、能量密度和压强。负组分按 $\xi=-x$ 取同一条曲线，因为 $\rho_q$ 为奇函数而 $\rho,p$ 为偶函数。写
$$
 V_*=1/n,\quad W=r+P,\quad T_*=1+2\xi,\qquad
 \sigma_*(0)=3,\qquad
 \sigma_*'=\frac{V_*r'+W V_*'}{T_*} .
$$
由 $|\xi|\le0.01$、$0\le D\le10^{-4}$、$|S|\le0.01$ 得
$$
 |\rho_q|<0.031,\quad |\rho_q'+3|<0.001,\quad
 1.93<V_*<2.07,\quad 5.6<V_*'<6.5,
$$
$$
 0.98<W<1.02,\quad |r'|<0.056,\quad
 P'=n<0.516,\quad \sigma_*'>5 .
$$
反解 $\xi=\xi(\sigma)$。把右边所有带星号的函数及 $r,P$ 都在这个参数上求值，定义邻域内每粒子内能
$$
 \mathcal E(V,\sigma)=V_*r-P(V-V_*)+\tfrac18(V-V_*)^2 .
$$
曲线上 $-\mathcal E_V=P$，$\mathcal E_\sigma=T_*>0$。在基底 $(1,0),(V_*',\sigma_*')$ 中，Hessian 的矩阵为
$$
 \begin{pmatrix}1/4&-P'\\-P'&2\sigma_*'-P'V_*'\end{pmatrix}.
$$
行列式大于 $1$，故严格凸。固定熵的声速平方 $c_s^2=V_*\mathcal E_{VV}/W<0.54$ 且为正。全曲线紧，严格不等式在一个开邻域中仍成立，端点可依同一公式延伸一点。两种比熵分别取 $\sigma_*(\epsilon x)$，熵流散度均为零。此构造证明局部热力学条件，未证明引力扰动稳定。

## F5　哪一种额外平衡能排除这个解

回到单份 Maxwell 场。设空间连通、紧致且无边界。唯一电荷来源是两个静止组分，粒子电荷分别为 $+1,-1$，共用 $U=N^{-1}\partial_s$，$J=(n_+-n_-)U$。没有外加电荷、极化源或其他带电物种。两种物质在每个位置温度相同，具有同一单调密度响应 $n_\epsilon=n(T,\mu_\epsilon)$，且在各处满足
$$
 g=-N^2 ds^2+h,\quad N>0,\quad F=-ds\wedge d\Phi,\qquad
 NT=\text{常数},\qquad N\mu_\epsilon-\epsilon\Phi=b_\epsilon ,
$$
则电场必为零。这里 $b_\epsilon$ 各为常数，单调指固定 $T$ 时密度随化学势非减。红移温度与电化学平衡的物理背景见 [Rueda、Ruffini 与 Xue](https://arxiv.org/abs/1104.4062)，这里的势号随 $F$ 约定。

令 $\Phi_0=(b_--b_+)/2$。由 $\mu_+-\mu_-=2(\Phi-\Phi_0)/N$，可得
$$
 0\le\int(\Phi-\Phi_0)(n_+-n_-)\,dV_h
 =\int(\Phi-\Phi_0)\operatorname{div}_h(N^{-1}\nabla\Phi)\,dV_h
 =-\int N^{-1}|d\Phi|_h^2\,dV_h .
$$
故 $d\Phi=0$。F4 的温度为 $1\pm2x$。各熵梯度能留下来，是因为模型没有传热和扩散。零产熵本身没有强迫两种物质达到共同热平衡。把此定理外推到响应函数不同的物质也缺少上面的符号条件。

## F6　让场本身在有限日期停下来

F1–F4 的单场光滑理想流体方程有双向局部唯一性，见 F8，不能从另一段光滑历史首次抵达这个静态解。再改一项物理假设。取两份有独立势的 Abel 场，组分 $\epsilon$ 对每份各带 $\epsilon/\sqrt2$ 单位电荷。正组分允许一个内部反应变量 $|y|<3/2$。用 $i=\pm1$ 标场，定
$$
 \kappa_i=(1+i y/2)^{-1},\quad
 dF_i=0,\quad \nabla_a(\kappa_i F_i^{ba})=J^b/\sqrt2,\qquad
 J^b=\sum_\epsilon\epsilon n_\epsilon U_\epsilon^b .
$$
这里 $i$ 为正负号。场的应力取 $\kappa_i T[F_i]$，对应动能项 $-\kappa_i F_{i\,ab}F_i^{ab}/4$。标量耦合 Maxwell 方程可对照 [Xiong 等的式 (1)–(3)](https://arxiv.org/pdf/2205.07538)。本例的 $y$ 属于流体，动力学在下文指定。

定义 $I_i=F_{i\,ab}F_i^{ab}$，$Q=\sum_i\kappa_i'(y)I_i/4$。把导数分配到场应力上，利用 $dF_i=0$，得
$$
 \nabla_a\sum_i\kappa_i T[F_i]^{ab}
 =-\sum_i F_i^b{}_c J^c/\sqrt2-Q\nabla^b y .
$$
每种流体的应力散度规定为其所受两份 Lorentz 力之和，正组分再加 $Q\nabla^b y$。这样一般构型中总应力也守恒。两种粒子数仍各自守恒。负组分照 F4 绝热。正组分用
$$
 \widehat{\mathcal E}(V,\sigma,y)=\mathcal E(V,\sigma+y^2),\qquad
 T=\widehat{\mathcal E}_\sigma>0,\qquad
 P=-\widehat{\mathcal E}_V,\qquad \rho_+=\widehat{\mathcal E}/V .
$$
其 Hessian 二次型等于 F4 的正定型作用于 $(\delta V,\delta\sigma+2y\delta y)$ 再加 $2T(\delta y)^2$，仍严格正定。以点号记沿 $U_+$ 的导数，能量方程投影给出
$$
 T\dot\sigma=-(2Ty+VQ)\dot y .
$$
取固定光滑函数 $0\le\chi\le1$，在 $r\le0$ 时为零，在 $r\ge1/2$ 时为一。用下式作为全程同一条局部反应律，时间单位取一，
$$
 \dot y=-y\log^2|y|\ \chi\left(1+\frac{VQ}{2Ty}\right)
 \quad(y\ne0),\qquad \dot y=0\quad(y=0).
$$
当 $y\ne0$，写 $r=1+VQ/(2Ty)$，则 $\dot\sigma=2y^2\log^2|y|\,r\chi(r)\ge0$。在零点速率连续，熵源为零。故全宇宙没有外部调节器，也不必假定所有构型都恰好 $Q=0$。

## F7　有界的耦合，失去反向唯一的反应

在 F1 的几何和 F3 的数密度、四速上取
$$
 y(s)=\begin{cases}\exp(1/s)&s<0,\\0&s\ge0,\end{cases}\qquad
 F_i=(1+i y/2)F/\sqrt2,\qquad
 \sigma_+=\sigma_*(x)-y^2,\quad \sigma_-=\sigma_*(-x).
$$
此处 $F$ 是 F1 已写出的二形式，仅用于给出两份解。直接核对以下事实。

1. $dy\wedge F=0$ 且 $\kappa_i F_i=F/\sqrt2$，所以两份源方程与齐次方程均成立。空间自由电流始终为零。
2. $\sum_i F_i/\sqrt2=F$，$\sum_i\kappa_i T[F_i]=T[F]$，$\sum_i\kappa_i' I_i=0$。两种流体受力和总引力源都与 F3 一致。两份场之间的能量变化逐点抵消，正组分内部反应释放的能量转入热自由度。
3. $Q=0$，故 $y>0$ 时 $\dot y=-y\log^2 y$，$\dot\sigma_+=-2y\dot y$。从任意 $0<y_0<1$ 到零的固有时为 $\int_0^{y_0}dy/(y\log^2 y)=-1/\log y_0$。接合处任意阶导数连续。
4. 在 $dx\ne0$ 处，两份规范不变标量 $\kappa_i I_i=(1+i y/2)F_{ab}F^{ab}/2$ 在负日期严格变化，随后都恒定。正组分的熵在两极也变化。停止后所有基本场沿静止流线不变。变化时刻没有最大的负日期，$s=0$ 是静止区间的起点。

沿解 $2/3\le\kappa_i\le2$。没有欧姆耗散，没有无穷大的电导率。若将耦合移至 Maxwell 方程右边，等效空间电流为 $j_i^{\rm eff}=-\dot b_i E_i/b_i$，其中 $b_i=1+i y/2$。两系数有限且在接合处都趋于零，接合前符号相反，不能解释为两份正电导。代价在于反应速率在原点不满足局部 Lipschitz 条件，$\lvert\dot y/y\rvert$ 沿抵达轨道发散。此例只让两份场的分配停止变化，末态仍有电场。故它不改变固定真空 Maxwell 系数、单纯欧姆电流下对消灭场能量的限制。

## F8　相同数据能否另走一条未来

**限定光滑经典发展，比较完整 Cauchy 数据，按保留场标号的等距同构识别。** 不限制竞争解的空间对称性。先在任意有限负时间闭段比较。这时参考解的 $y$ 远离零。采用以参考度规为背景的波映射规范，把 Einstein 方程化为波方程并把度规一阶导数纳入未知量。取两解相减，将主部系数取在参考解上。系数差乘竞争解的一阶导数，在局部紧柱上由未知量差的常数倍控制。全部以下讨论都针对满足约束的解。

参考解有 $Q=0$、$U_\epsilon=\partial_s$。因此正组分额外力的差只含低阶项。两种流体用 $(P,U^{\rm spatial},\sigma)$，正组分再加 $y$。粒子数守恒与状态方程给出的压强方程里，沿流线的 $\dot\sigma,\dot y$ 已由代数源替换。记差为 $\delta$，去掉低阶项后每组的主部为
$$
 (W c_s^2)^{-1}\partial_s\delta P+\operatorname{div}_h\delta U=0,\qquad
 W\partial_s\delta U+\nabla_h\delta P=0,\qquad
 \partial_s\delta\sigma=0,\quad \partial_s\delta y=0 .
$$
这里 $W$ 为该组分焓密度。Maxwell 方程展开后会多出 $(\kappa_i'/\kappa_i)F_i^{ba}\partial_a\delta y$。只用 $b$ 为空间指标的演化方程，因参考磁场为零，便只出现 $\partial_s\delta y$，由反应方程替换后也是低阶。时间分量是约束，竞争解已满足它。故剩余主部为通常的 Maxwell 旋度对。传播速度限于光速、声速与随流输运，以上只断言参考解上的主部性质。

把波能量、每组压强和速度差按上式正权的平方积分、各输运变量与电磁场差的平方积分相加，补上度规差本身的平方积分。空间紧而无边，分部积分消去散度与梯度、两项旋度的配对项，余项均有界，得到 $|{\cal H}'|\le C{\cal H}$。相同数据强迫差为零。单场 F1–F4 直接去掉 $y$ 与相关耦合，也得双向唯一。

**斜切面可能同时经过停止前后。** 要把短时比较推进到全局，需允许从任一严格类空光滑图 $s=\varphi(X)$ 开始，其中 $X\in S^3$。在参考空间用 $\tau=s-\varphi(X)$ 作时间坐标。在竞争解上从匹配图取相同波映射初始值和法向导数。紧致性保证一个完整短领口内 $d\tau,ds$ 对双方均为时间余向量，均在未来向量上取正值。上述参考主部的能流对这两种切面均正定。具体地，声学能流的空间项是 $\delta P\,\delta U$，其模至多为声学能量密度的 $c_s$ 倍。Maxwell 交叉积和波方程的相应上界系数为一，输运项只有时间分量。因 $|d\varphi|_h<1$，倾斜不会破坏能量正性。场方程仍按原 $s$ 标架分解，故替换 $\partial_s\delta y$ 的论证不变。

在此领口先取 $0\le\tau\le t,\ s\le-\eta$，其中 $\eta>0$。上界 $s=-\eta$ 只贡献非负外向通量。丢掉该项，剩余切片能量仍满足零初值的积分 Grönwall 不等式。故双方在这个截段相同。逐次令 $\eta\downarrow0$，由连续性匹配至 $s=0$，无需任意能量常数在此极限下一致有界。对领口内 $s>0$ 的点，沿竞争解的 $U_+$ 往过去追到原图或 $s=0$，两者上 $y$ 均为零。这样的交点存在，因为领口紧且 $d\tau(U_+)>0$。由反应律 $d(y^2)/d\tau\le0$ 沿每条这样的流线成立，故正侧 $y$ 恒为零。此时 $\kappa_i$ 恒定，反应与额外力均为零。在 $s\ge0$ 的剩余区域重复光滑子系统的能量比较，新增下边界 $s=0$ 上的差通量为零。若切面相切，可把积分中的截断改成仅依赖 $s$ 的光滑单调截断取极限。负侧截断导数给出有利符号，正侧截断导数项因差连续且在 $s=0$ 消失而趋零。

**从局部到最大未来。** 取无另设终止条件、允许局部等距拼接的光滑整体双曲发展。给定初始片 $s=s_0$，竞争发展用从该片起算的 Cauchy 时间 $\lambda$。依 NR18，在竞争解中直接沿 $U_+/d\lambda(U_+)$ 的流 $\Psi(\lambda,X)$ 识别空间点。任何保持指定数据和物种的对应都必须给出同一日期
$$
 s(\lambda,X)=s_0+\int_0^\lambda
 \frac{dw}{d\lambda(U_+)(\Psi(w,X))}.
$$
这是因为整条参考历史的 $U_+$ 都是 $\partial_s$。若已匹配时段有有限 $\lambda$ 上确界，紧条带上的流及其逆光滑延至该片，日期也随之延至。该片像为严格类空图，度规、外曲率和物质资料由连续性匹配。上段的斜面比较延过整片，且沿相同流线必与原对应一致，故不可能在有限 $\lambda$ 处分叉。

于是未来像为 $s_0\le s<s_\infty(X)$。各图的斜率上界一给出 NR19 的同一 Lipschitz 估计。若某点上限有限，紧致连通性使全部上限都有限。可取早期一张完整常 $s$ 片，在其下保留旧过去，在其上接入整条显式未来。片附近已有共同开领口，且静止几何贯穿变化期。NR19 的因果曲线论证逐字适用，初始片仍为 Cauchy 面。这样得到严格扩张，与最大性矛盾。故每个同类最大整体双曲发展都包含全部指定未来。结论只涉及这套精确资料，没有断言任意扰动数据的全局适定性。从停面往过去另有 $y$ 永远取零的解，反向唯一确实失效。

显式时空是完整紧致空间与整条时间轴的超静态乘积。因果曲线按 $s$ 参数化时空间速度不超过一，有限日期处必有空间极限，故各切片是 Cauchy 面。测地线分解为仿射时间和完备空间测地线，由 [Galloway、Ling 与 Sbierski 的定理](https://arxiv.org/abs/1704.00353) 得 $C^0$ 不可延拓。静止物质线仍有无限未来固有时。没有引入实验者去读取它。冻结的是这套连续介质的实际历史及其由完整数据允许的后续变化，未解决微观自由度是否也能如此冻结，更未从中推出客观流逝。
