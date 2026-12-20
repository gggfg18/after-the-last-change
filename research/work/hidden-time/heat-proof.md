# A　有热流和黏性，静止还会自行打破吗

## A1　把需要锁定的量真正放进方程

**重返 NR01–09、NR12–19、NR35。** 第二十五版只允许完美流体。现在把热流 $Q^a$、体黏性压强 $\Pi$、剪切应力 $\pi^{ab}$ 都列为有独立初值的物理量。仍比较一份给定的静态完整柯西资料与任何从相同资料出发的经典发展。沿用 NR12 的紧致无边界空间、光滑几何、号差与引力方程。没有空间对称性限制。物质场至少一阶连续可微。

取粒子框架，$U$ 为未来单位四速度，$n=1/V>0$，$E(V,\sigma,z)$ 为每粒子能量，$\sigma$ 为平衡熵变量，$z$ 为有限个反应量。记 $\rho=nE,\ P=-E_V,\ T=E_\sigma>0,\ W=\rho+P>0$。以 $\mathsf T$ 表示应力能量张量。设
$$
 \begin{aligned}
 \Delta^{ab}&=g^{ab}+U^a U^b,\qquad N_{\rm p}^a=nU^a,\\
 \mathsf T^{ab}&=W U^aU^b+Pg^{ab}+U^aQ^b+Q^aU^b+\Pi\Delta^{ab}+\pi^{ab},\\
 S^a&=n\sigma U^a+Q^a/T-\mathcal B U^a/(2T),\\
 \mathcal B&=\beta_0\Pi^2+\beta_1 Q_aQ^a+\beta_2\pi_{ab}\pi^{ab}.
 \end{aligned}\tag{A1}
$$
$Q,\pi$ 与 $U$ 正交，$\pi$ 对称无迹，$\beta_i$ 为光滑正的状态函数。这里把二次熵流作为模型的精确定义，未加入耗散量间的交叉系数。要求两流守恒 $\nabla_a N_{\rm p}^a=0,\ \nabla_a\mathsf T^{ab}=0$，总熵满足 $\mathcal S=\nabla_a S^a\ge0$。不能只检查 $U(\sigma)$ 的符号。有关平衡稳定与信息流的方法见 [Gavassino 的 Gibbs 判据研究](https://arxiv.org/abs/2104.09142) 和[相对论耗散流体综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC10969289/)。下文直接处理两套动力学度规。

## A2　先给出可以逐点核验的充分条件

静态参考取 $\bar g=-N^2 ds^2+\bar h$，$X=\partial_s$，$\bar U=X/N$，$\bar Q=\bar\Pi=\bar\pi=0$，参考反应静止。定义 $\mu=E+PV-T\sigma$。要求参考点 $\bar E_z=0$，$N\bar T$、$N\bar\mu$ 各为空间常数。假设 $E$ 在参考范围有光滑延拓，Hessian $H=E_{(V,\sigma,z)(V,\sigma,z)}$ 严格正定。可保留 $z\ge0$ 等单侧物态约束。以下矩阵均在参考点取值，为节省符号省略横线。
$$
 M=\begin{pmatrix}W&1\\1&\beta_1\end{pmatrix},\qquad
 R=\begin{pmatrix}
 V E_{VV}+1/\beta_0+2/(3\beta_2)&-V E_{V\sigma}/T\\
 -V E_{V\sigma}/T&V E_{\sigma\sigma}/T^2
 \end{pmatrix}.
$$
本篇使用的严格条件是 $M-R>0$，即对每个非零二向量取严格正值。若冻结成分的声速平方 $VE_{VV}/W<1$，先取 $\beta_0,\beta_2$ 足够大，再取 $\beta_1$ 足够大即可。参考范围紧致，所有严格余量可统一。B 篇核对一套具体的输运方程。没有假定一切物质方程都满足此条件。

## A3　用总熵流构造有限偏差的比较量

在 NR13 的波映射规范里，用实际度规定义 $L=\sqrt{-g(X,X)},\ Y=X/L,\ U=\gamma(Y+v)$，其中 $v\perp Y$、$\gamma=(1-|v|^2)^{-1/2}$。设
$$
 J^a=-\mathsf T^a{}_b X^b+\bar P X^a
     -L(\bar\mu N_{\rm p}^a+\bar T S^a).
 \tag{A2}
$$
$\bar\mu,\bar T,\bar P$ 均为给定的空间函数。比较量的精确式由代入 A1 得出。令 $B=n(\bar\mu+\bar T\sigma)$，有
$$
 \begin{aligned}
 J^a/L={}&(W\gamma-B)U^a-(P-\bar P)Y^a
 +(\gamma-\bar T/T)Q^a-(Q\cdot Y)U^a\\
 &+\Pi(\gamma U^a-Y^a)-\pi^{ab}Y_b
 +\bar T\mathcal B U^a/(2T).
 \end{aligned}\tag{A3}
$$
这一步保留有限偏差。阳性检验才使用局部展开。用 $Y$ 的正交标架，$v$ 为三速度，$\mathbf Q$ 与 $\boldsymbol\pi$ 为从流体静止标架经纯推进前的空间分量。在两标架间 $\mathbf Q,\boldsymbol\pi$ 的空间分量之差为 $O(|v|^2)$ 乘其大小。记 $\delta=(V-\bar V,\sigma-\bar\sigma,z-\bar z)$，定义
$$
 F=|\delta|^2+|v|^2+|\mathbf Q|^2+\Pi^2+|\boldsymbol\pi|^2 .
$$
在该标架下，物质与参考值完全相同时，$J$ 对任意邻近度规都恰为零。故没有独立于 $F$ 的度规余项。

## A4　为什么热量流动不再漏掉一条出路

取任意单位空间方向 $e$，分别写 $v_\parallel=e\cdot v$、$Q_\parallel=e\cdot\mathbf Q$。A3 在零偏差的一阶项相消，保留二阶得
$$
 \begin{aligned}
 J^0/L={}&\tfrac12\bar n\,\delta^t H\delta+\tfrac12\bar W |v|^2+
 v\cdot\mathbf Q+\tfrac12\bar{\mathcal B}_{\rm quad}+o(F),\\
 e\cdot\mathbf J/L={}&-(H\delta)_V v_\parallel+
 (H\delta)_\sigma Q_\parallel/\bar T+
 \Pi v_\parallel+ \boldsymbol\pi:(e\otimes v)+o(F).
 \end{aligned}\tag{A4}
$$
$\bar{\mathcal B}_{\rm quad}$ 只把三个系数换为参考值。第一项来自 $n(E+V\bar P-\bar\mu-\bar T\sigma)$。热流相对于 $Y$ 的时间分量为 $\gamma v\cdot\mathbf Q$，产生 $v\cdot\mathbf Q$。正交性给出 $\pi^{i0}=\pi^{ij}v_j$。全部小量在紧参考范围与单位球上统一。

考虑 $J^0-e\cdot\mathbf J$ 的二次部分。在固定 $v,\mathbf Q$ 下，对 $\delta$ 配方，扣除
$$
 \tfrac12\bar V\,h^t Hh,\qquad
 h=(-v_\parallel,Q_\parallel/\bar T,0).
$$
即使内变量耦合，这里的 $h$ 仍只有前两个分量。再对 $\Pi,\boldsymbol\pi$ 配方，分别扣除 $v_\parallel^2/(2\beta_0)$ 和
$$
 \frac{|\operatorname{STF}(e\otimes v)|^2}{2\beta_2}
 =\frac{\tfrac23v_\parallel^2+\tfrac12|v_\perp|^2}{2\beta_2}.
$$
$\operatorname{STF}$ 是对称无迹投影。余下的纵向二次型为 $(M-R)/2$。横向每一对分量的矩阵是 $[M-\operatorname{diag}(1/(2\beta_2),0)]/2$，它大于等于纵向矩阵，因为 $R$ 中的热力学块为正定矩阵的合同变换。故完整二次型严格正定。缩小邻域吸收 $o(F)$，得到
$$
 cF\le J^0-|\mathbf J|,\qquad J^0\le C F .
$$
于是每一张固定的紧致光滑类空图上都有与 $F$ 等价的正通量。常数可以随图变化。若 $M-R$ 不正定，这一步的严格二次估计会失效，不能据此断言必会重启。

## A5　两套引力场不相同，怎样抵消一阶误差

记 $k=g-\bar g,\ K=\mathcal L_Xg=\partial_s k$，$Z=|k|+|\partial k|$。由守恒与 $X(\bar P)=0$ 得精确散度
$$
 \nabla_a J^a+L\bar T\mathcal S
 =-\tfrac12(\mathsf T^{ab}-\bar P g^{ab})K_{ab}
 -N_{\rm p}^a\partial_a(L\bar\mu)-S^a\partial_a(L\bar T).
 \tag{A5}
$$
因 $N\bar T,N\bar\mu$ 为常数，两个梯度都是 $O(Z)$。把两个流分别写成 $\bar nY$、$\bar n\bar\sigma Y$ 加上 $O(\sqrt F)$。由 $-g(X,X)=L^2$ 直接得到
$$
 X(L)=-L K(Y,Y)/2,\qquad Y(L)=-K(Y,Y)/2,\qquad
 Y(\bar\mu)=Y(\bar T)=0 .
$$
所以两流的最低阶贡献为 $\bar W K(Y,Y)/2$。又因 $\mathsf T^{ab}-\bar P g^{ab}=\bar W Y^aY^b+O(\sqrt F)$，得到
$$
 \left|\nabla_a J^a+L\bar T\mathcal S\right|\le C(F+Z^2).
$$
在紧带用固定正定背景取范数。此处把热流放入 $S$ 的空间分量很关键。若遗漏它，A4 已在一阶留下未抵消的流量。

## A6　静止以后没有热流启动的条件定理

在光滑类空图 $\tau=s-\varphi(x)=0$ 处取相同几何及完整物质资料。设 $E_f$ 是 $J$ 通过图的正通量，$E_g$ 取 NR15 的引力波能量。它们之和 $G$ 与 $\int(F+Z^2)$ 等价。由 A5 在无边界空间积分，并用应力差 $|\mathsf T-\bar{\mathsf T}|\le C(\sqrt F+|k|)$ 代入 NR15，直接有
$$
 G(t)+\int_{0\le\tau\le t} L\bar T\mathcal S\,d{\rm vol}_g
 \le C\int_0^t G(u)\,du .
$$
从相同初值出发，非负性与 Grönwall 不等式给出 $G=0$。于是几何、粒子速度、比容、熵变量、反应量以及热流和两种应力在该条带内都等于静止参考值。这条定理没有要求内部反应率在零附近具有有界斜率。

全局继续引用 NR18–19。这里流体速度 $U$ 在非平衡时一般不再是应力能量张量的本征线。已有相同历史的区域却恰有 $Q=\Pi=\pi=0$。其上一致的流线对应仍由 NR18 的积分式固定。也可在每个候选发展中直接沿物理量 $U$ 作归一化流，无需由应力重建。对光滑度规及一阶物质场，在静态侧闭包上 $U$ 仍能从光滑 Ricci 张量的单重类时本征线光滑延至下一张图。每一个假定的有限首次偏离切片都可重新比较，排除偏离。若只有完整静态未来的真子域，按 NR19 在共同领口接上全柱。要求发展类允许该拼接，且静态参考确实服从每一条反应和输运律。于是每个同类极大发展都含全部静态未来。

## A7　反过来追溯有限日期的停止

**重返 NR44–49。** 热、体压和剪切提供新的熵产生来源。比较以前的历史时，A5 的绝对值估计仍成立，但总熵项移到右边。若上述平衡条件在过去侧也适用，且在邻域内
$$
 0\le L\bar T\mathcal S\le C F\ln^p(K_0/F),\qquad 0\le p\le1 ,
$$
零处取连续极限，则 NR46 的 Jensen 与 Osgood 积分论证原样适用。整段过去已静止，故不能在该切片首次精确停止。若总熵产生由有界系数乘耗散量的平方与有限线性响应的反应项组成，取 $p=0$ 即可。B 篇给出能在有限日期停止的特制反应例，指出哪一项越过了这个上界。

还可直接排除一种隐藏变化。若全部场及总熵流均随同一静态平移不变，任意两静态切片的总熵通量相等。对 A1 的熵不等式作整段积分，连续非负函数 $\mathcal S$ 必须处处为零。若熵产生严格控制 $|Q|^2+\Pi^2+|\pi|^2$，三者均为零。仅有静态引力场时不能替总熵流假定上述平移不变性，D 篇将检验这个缺口。

## A8　证成的对象和仍可行的反例

A6 只要求同一宇宙里局域守恒、一个带严格余量的热力学比较和总熵不减。它没有给出任意初值的存在性，没有证明静态解在扰动下稳定。若额外引入没有被 $F$ 控制的内部方向，即使守恒律和 A5 一字不动，也不能从 $F=0$ 推出那个方向不变。LC10 的独立内变量已说明一般逻辑。C 至 E 篇将换成有实际应力贡献、参与运动或碰撞的气体来检验这个问题。
