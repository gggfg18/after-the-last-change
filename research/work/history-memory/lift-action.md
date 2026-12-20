# C　把记录的运动写进同一份物质作用量

## C1　新增场的动能和相互作用

**重返 FE40–42、FE46–53、FE68–73。** 第 36 版的弹性接收器会跟上信号，也会覆盖旧值。这次改变物质规律，让一种场的运动可以带着其他场改变，推导其动能、反作用和可保留的历史。这里只讨论正规圆三球几何、齐次总应力的约化。共动固有时 $s$、正的宇宙学常数 $\Lambda$ 和原有五场沿用 FE40。新增齐次实场 $q\in\mathbb R^2,z\in\mathbb R^n$。本章 $z$ 代表接收物质，原来的单位三球坐标另记 $\omega_\alpha$，四个空间标记仍为 $\zeta(s)\omega_\alpha$。

用 $A_i(q,z)$ 表示列向量，$i=1,2$，矩阵 $\mathcal A=(A_1,A_2)$。重复的平面下标求和。采用目标空间度量
$$
 d\ell_{\rm mat}^2=|dq|^2+|dz-A_i\,dq_i|^2 .
$$
齐次约化前，新增物质的拉格朗日密度除以 $\sqrt{-g}$ 为
$$
 -\tfrac12 g^{ab}
 \left(\partial_a q\cdot\partial_b q+
 (\partial_a z-\mathcal A\partial_a q)\cdot
 (\partial_b z-\mathcal A\partial_b q)\right)-U(q).
$$
这是用场值空间的正定度量规定标量动能的做法，形式可对照 [Gong 与 Tanaka 的多场作用量背景](https://arxiv.org/pdf/1101.4809#page=4)。本文的具体度量、势、圆球空间与下列解需单独验证。$U$ 取 FE47 的光滑非负势，环形区域内 $q=(1+r)(\cos\theta,\sin\theta)$，取
$$
 A_i\,dq_i=c(r)F(\theta,z)\,d\theta,\qquad c(r)=1+r .
$$
这里的 $c(r)$ 与 FE47 的势常数 $1/4$ 无关。$F$ 是预先选定的光滑函数，对 $\theta$ 有周期 $2\pi$，值和各阶导数有界。把该一形式乘一个在所需闭环带上等于一、远离原点且有紧支撑的光滑径向截断，在其余地方延为零。$d\theta=(-q_2\,dq_1+q_1\,dq_2)/|q|^2$，故表达式全局单值。$\mathcal A$ 及各阶导数有界。物质势与动能均不含外部时间表。

## C2　从变分算出双向作用

写 $v=q'$，$\sigma=z'-\mathcal A v$。把 $z$ 当成 $q$ 上方的附加坐标，称 $\sigma$ 为竖直速度。它度量实际速度和被 $q$ 带动的速度相差多少。对齐次场，略去常数空间体积后的拉格朗日量为
$$
 a^3\left[(|v|^2+|\sigma|^2)/2-U\right].
$$
记 $D_i=\partial A_i/\partial z$ 为雅可比矩阵，$\partial_i$ 表示固定 $z$ 对 $q_i$ 求偏导。两套共轭动量分别为 $a^3\sigma$ 和 $a^3(v_i-A_i\cdot\sigma)$，故
$$
 \begin{aligned}
 (a^3\sigma)'&=-a^3(v_j D_j)^T\sigma,\\
 \big[a^3(v_i-A_i\cdot\sigma)\big]'
 &=-a^3(\partial_i U+\sigma\cdot\partial_i A_j\,v_j).
 \end{aligned}
$$
用 $A_i'=(\partial_j A_i+D_i A_j)v_j+D_i\sigma$ 展开，定义
$$
 \Omega_{ij}=\partial_i A_j-\partial_j A_i+D_j A_i-D_i A_j.
$$
得到完整方程
$$
 \begin{aligned}
 q'&=v,\qquad z'=\mathcal A v+\sigma,\\
 \sigma'&=-3H\sigma-(v_jD_j)^T\sigma,\\
 v'&=-3Hv-\nabla U+B,\qquad
 B_i=\sigma\cdot(\Omega_{ji}v_j+D_i\sigma).
 \end{aligned}
$$
因此 $|B|\le C|\sigma|(|v|+|\sigma|)$。这里以及下文，$C$ 表示可由已选物质律和必要的初态界确定的有限常数。$\Omega_{ji}$ 的下标顺序有意义。$\Omega_{ij}$ 反对称，故 $v\cdot B=\sigma\cdot(v_iD_i)\sigma$，这项能量传递正好在 $\sigma$ 方程中被抵消。

## C3　谁支付写入过程的能量

记 $H=a'/a$，$P=\phi'$。新增物质密度 $E_{qz}$、总物质密度 $E$ 及方程为
$$
 \begin{aligned}
 E_{qz}&=(|v|^2+|\sigma|^2)/2+U,\\
 E&=E_{qz}+(P^2+\zeta'^2+3\zeta^2/a^2)/2,\\
 P'&=-3HP,\qquad \zeta''=-3H\zeta'-3\zeta/a^2,\\
 3(H^2+a^{-2})&=\Lambda+E,\\
 a''/a&=(\Lambda+U-P^2-\zeta'^2-|v|^2-|\sigma|^2)/3 .
 \end{aligned}
$$
这里用的是 C1 中由度规变分得到的应力，齐次新增场的压强为 $(|v|^2+|\sigma|^2)/2-U$。C2 的抵消给出
$$
 E_{qz}'=-3H(|v|^2+|\sigma|^2),\qquad
 E'=-3H(P^2+\zeta'^2+\zeta^2/a^2+|v|^2+|\sigma|^2).
$$
从而引力约束的左减右满足导数等于自身乘 $-2H$。在半径最小处取 $a(0)=A,\ H(0)=\phi(0)=\zeta'(0)=0,\ \zeta(0)=\mu$，要求
$$
 2<\Lambda A^2<3,\qquad
 p=P(0)=\sqrt{6/A^2-2\Lambda-3\mu^2/A^2-2E_{qz}(0)}>0 .
$$
若只增加 $\sigma(0)$ 的大小，须减少 $p$ 以配平。完整初值已随之改变。

## C4　全秩动能和正规历史的延拓

点态线性变换 $(v,z')\mapsto(v,\sigma)$ 为单位对角的三角变换，逆变换是 $z'=\sigma+\mathcal A v$。两者的算子范数均不超过 $1+\|\mathcal A\|$。因此动能度量处处正定，行列式为一，且
$$
 (1+\|\mathcal A\|)^{-2}(|v|^2+|z'|^2)
 \le |v|^2+|\sigma|^2
 \le (1+\|\mathcal A\|)^2(|v|^2+|z'|^2).
$$
没有非零的零动能方向。$\sigma=0$ 时，$z'$ 可以非零，但 $|z'|\le\|\mathcal A\||v|$。若固定 $q'=0$，则新增的每一点 $z$ 速度都要计入动能。

由 C3，$2E(0)=6/A^2-2\Lambda<\Lambda$。因 $U\ge0$，FE41 的加速度比较、两端增长与 $H$ 界逐项保留。取 $\ell^2=(\Lambda-2E(0))/3$，对 $s\ge0$ 有
$$
 a\ge A\cosh(\ell s),\qquad
 \ell\tanh(\ell s)\le H\le M=\sqrt{(\Lambda+E(0))/3}.
$$
有界密度和上面的速度界排除了 $z$ 在有限窗逃向无穷。光滑方程给唯一演化，反向同理，故解覆盖全部共动固有时。FE41 的类时测地完备性与 AP31 的无光滑全场出口估计仍适用，二者只涉及这里保留的圆球几何条件。这里没有推论任意降秩原场的接头分类。

## C5　从一条转动历史得到一条带记录物质的历史

若 $\sigma$ 在一个时刻为零，C2 的齐次线性方程沿这条解迫使它始终为零。因此 $B=0$，而 $E_{qz}=|v|^2/2+U$。给定 FE46–53 的一条正规历史，保留全部原场、选好 $z$ 的一个初值并解 $z'=\mathcal A v$，就得到 C1–3 的精确解。在环带内、$\theta'>0$ 的区间，
$$
 \frac{dz}{d\theta}=(1+r)F(\theta,z).
$$
这是从同一作用量导出的关系。角度停住时不能除以 $\theta'$，此时回到 $z'=(1+r)F\theta'$，它同样停住。这里没有独立的外部触发器。

$\sigma(0)=0$ 是附加初态条件，等价于全部竖直共轭动量取零。若再要求 $z'(0)=0$，就还需 $\mathcal A v(0)=0$，可例如选择所有写入通道关闭的角区。无论 $z$ 初值怎样，零竖直动量支上的原几何和 $q$ 都收不到来自 $z$ 的反馈。若希望其他物质获知一个旧值，必须给出对它有响应的另一个通道。单看原五场或时空曲率仍读不出这个初值。

## C6　非零竖直速度留下多少误差

固定 $S>0$，令 $h=\ell\tanh(\ell S)$。记 $C_D$ 满足 $\|v_j D_j\|\le C_D|v|$。由 C3，
$$
 \int_S^\infty |v|^2du\le E_{qz}(S)/(3h),\qquad
 |\sigma|'\le(-3H+C_D|v|)|\sigma|.
$$
范数在零处用右上导数理解。于是令 $K=C_D\sqrt{E_{qz}(S)/(3h)}$，积分得
$$
 |\sigma(s)|\le|\sigma(S)|
 \exp[-3h(s-S)+K\sqrt{s-S}],\qquad s\ge S .
$$
若 $C_D|v|\le h$，该处还有 $|\sigma|'\le-2h|\sigma|$。C4 给 $v,\sigma$ 一致有界，故 $B$ 也指数趋零。令 $G=\nabla U$，对 FE48 的 $y'=1-3Hy,\ R=v+yG$，现在严格有
$$
 R'=-3HR+y\nabla^2U\,v+B .
$$
这为检验旧角区能否保持提供了扰动项。仅有固有时上的指数衰减，还不自动保证 $|\sigma|/\theta'$ 很小，更不保证一个会放大输入偏差的接收器永远不出错。需由具体的转动速度和接收方程继续证明。

## C7　这套动能能省掉什么，不能省掉什么

$|dz-\mathcal A\,dq|^2$ 展开后包含交叉项。若另算独立的 $|z'|^2/2$、同时保留整份 C3 的密度，就是重复计入动能。反过来，若直接删去 C2 中的 $B$，一般初态就会破坏能量账。零竖直动量支能以原来同一份应力带动更多分量，依赖的是专门选择的相互作用和初态。改变 $F$、增大增益或增加物种时，度量以及 C4、C6 的常数也会改变。

C4 表明 FE55 的全空间物质能量一致上界若成立，则 $z$ 的剩余路程同样有限，上界至多增大一个由动能度量决定的固定倍数。FE54 的局部物质积分与净耗功的区别仍保留。这里没有给逻辑复位指定热浴、噪声、最低耗功或无限精度制备。

若 $z$ 的某个分量只是坐标名，单靠不同的坐标数值不能证明一台内部装置区分了它们。必须指明哪些物种的身份和取值在模型里可辨认，或者展示一个确实会随旧值而不同的物质响应。即使给定这些标识，保留一个数值和证明它确实取自过去的某次输入仍有区别。后者需要检查写入时机、信号路径和允许的初始记录。

## C8　能否换个坐标把耦合全部拿掉

可以直接检验动能度量的曲率。取水平单位向量 $X_i=\partial_{q_i}+A_i\cdot\partial_z$，竖直空间由 $\partial_{z_\alpha}$ 张成。$[X_1,X_2]=\Omega_{12}\cdot\partial_z=:V$。在环内，两个 $A_i$ 沿同一个 $F$，故 $D_2A_1-D_1A_2=0$。对 $z$ 固定求外微分得
$$
 d\big((1+r)F\,d\theta\big)=F\,dr\wedge d\theta,\qquad
 \Omega_{12}=\frac{F}{1+r}.
$$
取曲率约定 $\mathcal R(X,Y)Z=\nabla_X\nabla_YZ-\nabla_Y\nabla_XZ-\nabla_{[X,Y]}Z$。由正交标架的 Koszul 公式，$\nabla_{X_i}X_i=0$，$\nabla_{X_1}X_2=V/2$，$\nabla_{X_2}X_1=-V/2$。故 $\langle\nabla_{X_2}V,X_1\rangle=|V|^2/2$。又 $[V,X_2]$ 竖直，$\langle\nabla_V X_2,X_1\rangle$ 也等于 $|V|^2/2$。代入得
$$
 \langle\mathcal R(X_1,X_2)X_2,X_1\rangle
 =-\tfrac34|\Omega_{12}|^2
 =-\frac{3|F|^2}{4(1+r)^2}.
$$
这与 [Gallouët、Vialard 附录 A 定理 40 所列 O’Neill 公式](https://gallouet.github.io/CamassaHolm.pdf#page=32) 一致，底空间是平直的 $q$ 平面。故 $F\ne0$ 处没有局部场坐标可把整个动能变成常系数欧氏平方和。这是场值空间曲率，与引力时空曲率不同。沿单条轨迹仍可选随动坐标令某个标签不变。也不能从这一项曲率判定所有 $z$ 都可辨认，例如若 $F$ 与 $z$ 无关，常量平移仍是对称。

## C9　给坐标值配一个物质标识

作为另一个明确的对照，给每个需要辨认的 $z_i$ 配一个物种身份固定的周期场 $u_i$，周期 $2\pi$，在 C1 的动能度量中加
$$
 \sum_i f_i(z)^2\,du_i^2,\qquad f_i(z)=\exp(\tanh z_i).
$$
把各自的周期平移规定为可区分的物质对称，且固定其周期归一。相应轨道在目标度量中的周长 $2\pi f_i$ 严格随 $z_i$ 递增。保持这些标识的等距变换不再能改变 $z_i$。这给出一个坐标无关的结构区别。若删去标识，须重新检验允许的场重定义。

初速为零时，所有 $u_i$ 恒定，C1–6 已有解与能量原封不动。若初速非零，守恒量 $J_i=a^3 f_i^2u_i'$ 给新增密度 $K_u$ 和对 $z$ 的作用 $S_u$，
$$
 K_u=\sum_i\frac{J_i^2}{2a^6 f_i^2},\qquad
 S_u=\sum_i\frac{J_i^2}{a^6 f_i^2}\nabla_z\log f_i,\qquad
 K_u'=-6HK_u-S_u\cdot z'.
$$
C2 的 $\sigma'$ 右侧加 $S_u$，$v'$ 右侧加 $\mathcal A^T S_u$，二者对能量的贡献恰为 $S_u\cdot z'$。C3 用 $E_{qz}+K_u$ 作新增密度，动能的两倍增加 $2K_u$，初态约束相应调整。用 $f_i$ 上下有界及 $a(s)\ge a(S)e^{h(s-S)}$，有 $|S_u|\le C|J|^2 a^{-6}$。C6 用新增总密度确定 $K$。变常数积分把其指数估计前的 $|\sigma(S)|$ 改成至多
$$
 |\sigma(S)|+\frac{C|J|^2}{3h\,a(S)^6}.
$$
事实上从 $t$ 到 $s$ 的传播上界就是 C6 把 $S$ 换成 $t$ 后的指数因子，取同一 $h,K$，再对 $t\in[S,s]$ 积分。故源项和传给 $q$ 的误差仍指数衰减。非零 $J_i$ 时，$u_i'=J_i/(a^3 f_i^2)$ 确实依赖 $z_i$，同时也会扰动原场。哪些小扰动仍允许无限转动见 D2–4。恒定周期场只提供物质标识，不能证明已有观测者实际量过这段周长。

附带的 lift_test.py 在目标空间的坐标基中独立计算度量、联络及水平截面曲率，并与 C2–3、C8–9 的表达式对照。另用两组变量积分有、无初始竖直速度和周期动量的短窗解，核对引力约束、物质能量及周期守恒量。有限窗计算没有代替晚期证明。
