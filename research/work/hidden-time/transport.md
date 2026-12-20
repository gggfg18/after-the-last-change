# B　流体能够导热和产生黏性应力，还能彻底停下吗

## B1　把九个耗散自由度交还给流体

**重返 NR08、NR24、NR29–36、NR44–49。** 完美流体的应力形式已经排除了热通量和黏性应力。这次让这些量独立演化。先问原来的整条宇宙历史还能否服从新规律，再问体黏性过去确实起过作用时还能否彻底停止。两次构造使用不同的物质律。各自比较候选未来时，规律与完整过去保持不变。

采用粒子流标架，$U^aU_a=-1$，$\Delta^{ab}=g^{ab}+U^aU^b$。热通量 $Q^a$ 与 $U$ 正交，体应力 $\Pi$ 是标量，剪切应力 $\pi^{ab}$ 对称、无迹且两个指标均与 $U$ 正交。三者共有 $3+1+5$ 个独立分量。沿用 $n=1/V$、比能 $E(V,\sigma,q)$、$\rho=nE$、$P=-E_V$、$T=E_\sigma$ 和 $W=\rho+P$。小写 $q$ 为反应量。规定
$$
 \begin{aligned}
 J^a&=nU^a,\\
 T^{ab}&=\rho U^aU^b+(P+\Pi)\Delta^{ab}+U^a Q^b+Q^a U^b+\pi^{ab},\\
 S^a&=n\sigma U^a+\frac{Q^a}{T}
 -\frac{\beta_0\Pi^2+\beta_1 Q^cQ_c+\beta_2\pi^{cd}\pi_{cd}}{2T}U^a .
 \end{aligned} \tag{B1}
$$
$T$ 单独出现时指温度。要求 $\nabla_aJ^a=0$、$\nabla_aT^{ab}=0$，引力仍服从原爱因斯坦方程。$\beta_i$ 是光滑的正物态函数。张量及熵流形式采用 [Israel 与 Stewart 的弛豫理论](https://doi.org/10.1016/0003-4916(79)90130-1)，可与 [Gavassino 附录第二部分式 52–55](https://arxiv.org/pdf/2104.09142#page=12) 在去掉熵流交叉项后对读。下文的反应、体应力驱动和历史构造另行指定。

## B2　从守恒方程算出熵产生

令 $D=U^a\nabla_a$，$\theta=\nabla_aU^a$，$a^b=DU^b$，$\partial_\perp^a=\Delta^{ab}\nabla_b$，$C^{ab}=\nabla^{\langle a}U^{b\rangle}$。尖括号对一个指标取正交投影，对一对指标取双正交投影后的对称无迹部分。记 $Z_0=\Pi$、$Z_1=Q$、$Z_2=\pi$，$D_\perp$ 表示先沿 $U$ 求导再取相应投影，标量不投影。设
$$
 X_0=\theta,\qquad X_1=a+\partial_\perp\ln T,\qquad X_2=C,\qquad
 \mathcal F_i=X_i+\beta_i D_\perp Z_i+
 \tfrac12 T Z_i\nabla_a(\beta_i U^a/T).
$$
用 $-U_b\nabla_a T^{ab}=0$ 并代入 $DV=V\theta$，得到
$$
 nT D\sigma=-nE_qDq-\Pi\theta-\nabla_a Q^a-Q^a a_a-\pi^{ab}C_{ab}.
$$
这里使用四维散度，热流与加速度另收缩一次。对 $S^a$ 求散度后恰好消去 $\nabla_a Q^a$。因 $Z_i\cdot D_\perp Z_i=D|Z_i|^2/2$，得到精确恒等式
$$
 T\nabla_a S^a=-nE_qDq-\sum_{i=0}^2 Z_i\cdot\mathcal F_i . \tag{B2}
$$
取固定物态函数 $G$ 和严格正的 $r_i$，令
$$
 \mathcal F_0=G-r_0\Pi,\qquad \mathcal F_1=-r_1Q,\qquad
 \mathcal F_2=-r_2\pi . \tag{B3}
$$
由式 B2，写 $J_{\rm r}=-nE_qDq$，则
$$
 T\nabla_a S^a=J_{\rm r}-G\Pi+r_0\Pi^2+r_1|Q|^2+r_2|\pi|^2 . \tag{B4}
$$
式 B3 的时间导数保留了耗散量的弛豫。若删掉 $\nabla_a(\beta_i U^a/T)$ 一项，式 B4 在膨胀与变温过程中一般不再精确。局部 $\sigma$ 可因传热而下降，比较证明要使用完整的 $S^a$。

## B3　给第二十五版的原历史加上热传导与体黏性

严格沿用 NR29–34 的物质函数和反应律。写 $L=\ln(1/q)-k$，$Dq=-qL^2/\widehat N(V,q)$。取
$$
 G(q)=6\varepsilon L^3e^{-L^2}.
$$
在 $q=0$ 处两项均补零。原历史 $s<0$ 时 $L=-1/s$，故 $\theta=-3\dot A=G(q)$。静止段二者为零。NR30 的空间度规满足 $\partial_s h=2NHh$，因而 $C=0$。静止坐标中的流体即使在膨胀时也有 $a_i=\partial_i\ln N$，由 NR33 的 $NT=1$ 有 $X_1=0$。故 $Q=\Pi=\pi=0$ 满足式 B3 的全部方程。这里 $G$ 只依赖局域反应量，其他候选解上 $\theta$ 可以与它不同。

还须验证所有附近物态的熵条件。NR34 给 $E_q\ge c q$，所以 $J_{\rm r}\ge c' q^2 L^2$。在 $q>0,L\ne0$ 时，
$$
 G^2/J_{\rm r}\le C L^4\exp(-2L^2+2L+2k).
$$
$L=0$ 和 $q=0$ 两端均可按零延拓此比值。取正的常数 $r_0$ 不小于比值的上确界。于是 $|G\Pi|\le(J_{\rm r}+r_0\Pi^2)/2$，式 B4 非负，且包含各项严格的耗散下界。因 $\varepsilon$ 可取足够小，也能先固定 $r_0>0$ 再缩小 $\varepsilon$。

因此可以让 NR35 的过去和将来都原封不动地满足一套含九个额外变量的方程。这需要专门选择的体应力驱动。下一节检验去掉它会造成什么后果。

## B4　普通体黏性记得一路膨胀的过去

**重返 NR31，撤去 B3 的补偿。** 取 $G=0$，在任一流线的固有时 $\tau$ 下，体应力满足
$$
 D\Pi+b_0\Pi=-\theta/\beta_0,\qquad
 b_0=\frac{r_0}{\beta_0}+\frac12(\theta+D\ln(\beta_0/T)).
$$
若 $\Pi(\tau_0)\le0$，$\theta\ge0$ 且在某个非空开子段上严格正，则之后任一有限末端的 $\Pi$ 都严格负。因为
$$
 \Pi(\tau)=e^{-\int_{\tau_0}^{\tau} b_0}\Pi(\tau_0)
 -\int_{\tau_0}^{\tau}e^{-\int_u^\tau b_0}
 \frac{\theta(u)}{\beta_0(u)}\,du .
$$
假设各有限段上系数连续且 $\beta_0>0$。若过去沿流体固有时无限、$\Pi$ 有界，且 $\int_{\tau_0}^\tau b_0\to+\infty$ 当 $\tau_0\to-\infty$，同一结论不需要指定早期符号。凡 $r_0/\beta_0$ 有正下界、$\theta\ge0$、$\beta_0/T$ 一致有正上下界，便满足这个积分条件。

所以在这些条件下，即使膨胀率已经精确归零，体应力也无法在那一天同时无痕归零。若此后保持 $\theta=0$，非零体应力在有限时间仍有剩余。这里用的是整段过去的符号信息。仅由终态满足能量下界推不出它是否能抵达。结论不涵盖早期收缩、额外驱动、无界系数或只要求渐近停止的情形。

## B5　撤去驱动，构造真正有过黏性应力的历史

保留 NR29–30 的球面几何族 $F(A,z)$、$N=F_A/F$，取同一类非负反应量 $q=e^{-k+1/s}$ 于 $s<0$，此后为零。固定 $b>0$、$\beta_*>0$，另选足够小的 $\varepsilon>0$。令
$$
 \begin{aligned}
 \Pi_*(q)&=\varepsilon L^2 e^{-L^2},\\
 A(q)&=1+\frac{\beta_*\varepsilon}{3}
 \left(L^2e^{-L^2}-b\int_L^\infty e^{-u^2}du\right).
 \end{aligned} \tag{B5}
$$
在 $q=0$ 处补为 $(\Pi_*,A)=(0,1)$。由 $\dot L=L^2$，
$$
 3\dot A=\beta_*(\dot\Pi_*+b\Pi_*)
 =\beta_*\Pi_*(b+2L-2L^3).
$$
括号在正轴恰有一个零点 $L_*>1$。故早期 $\dot A>0$，流体收缩，随后 $\dot A<0$，流体膨胀。过去每个有限日期都有 $\Pi_*>0$。最后的膨胀耗尽了收缩留下的正体应力。两项在 $s=0$ 与静态段光滑接合。近 $q=0$ 时每次求 $q$ 导数至多引入关于 $L$ 的多项式和因子 $e^{L+k}$，高斯尾积分以 $e^{-L^2}/(2L)$ 为上界，因此偏离在零点全部阶导数为零。另一端 $L=0$ 附近是解析函数。几何过去与 B3 不同，这一节起重新固定一套完整物质律。

## B6　由引力所需总压力反求平衡压力

令 $\mathcal P$ 为 NR30 由几何求出的总各向同性压力，$\mathcal W=\rho+\mathcal P$。保留 $V=V_0(F_0/F)^3$，$w=z^2$。在这条解上取 $\Pi=\Pi_*$、$Q=\pi=0$，故热力学压力应为 $P=\mathcal P-\Pi_*$。若直接套用 NR33 的比能将重复加入体应力。改用
$$
 \eta(w,q)=N\mathcal W V-2-\Pi_*(q)\int_0^w N(u,q)V_u(u,q)\,du ,
 \qquad \sigma=\eta-q^2.
$$
由 $\mathcal P_w=-\mathcal W N_w/N$ 有
$$
 \eta_w=N\{V\rho_w+(\mathcal W-\Pi_*)V_w\}.
$$
因 $\varepsilon$ 足够小，NR32 的逆函数论证照用，可将上式中的剖面写成 $V,q$ 的物态函数，以帽号标记。采用 NR33 的 $E_*(V,S)$，$S=\sigma+q^2$，定义
$$
 \begin{aligned}
 B&=1/\widehat N-\partial_S E_*(V,\widehat\eta),\\
 R&=V\widehat\rho-E_*(V,\widehat\eta)-B\widehat\eta,\\
 E(V,\sigma,q)&=E_*(V,S)+R(V,q)+B(V,q)S.
 \end{aligned}
$$
在所构造的解上 $E=V\rho$、$T=1/N$。固定 $q$ 沿剖面求导得到
$$
 E_V V_w=(V\rho)_w-T\eta_w=-(\mathcal P-\Pi_*)V_w.
$$
于是 $-E_V+\Pi_*=\mathcal P$，爱因斯坦方程与粒子守恒均满足。取物态盒及参数的次序同 NR34。式 B5 的改动和积分修正连同任意固定有限阶导数都是 $O(\varepsilon)$，在 $q=0$ 对 $q$ 平坦。由光滑逆函数的紧集估计仍有 $\|B\|_{C^2}+\|R\|_{C^2}\le C\varepsilon$，常数可依赖已固定的 $b,\beta_*,k,\lambda,\kappa$。故严格正温、比能严格凸性、主能量条件和固定成分声速的余量均保留。由 $R_q(V,0)=B_q(V,0)=0$ 还有 $E_q\ge cq$。终态的支撑平面和 Hessian 与 NR24 完全相同。

## B7　检查含体应力的整条历史和所有邻近物态

取 $G=0$、原来形式的 $Dq=-qL^2/\widehat N$，在零处补零。对任意物态规定
$$
 \begin{aligned}
 \beta_0&=\beta_*\widehat N(V,q),\\
 r_0&=\beta_*\left[b+\tfrac32 \widehat N\dot A
       -\widehat{N_A}\dot A/\widehat N\right].
 \end{aligned} \tag{B6}
$$
这里 $\dot A$ 是 B5 给出的 $q$ 的显函数，$N_A$ 是先在固定 $z$ 时对几何族参数 $A$ 微分、再用 $w(V,q)$ 去掉位置所得。其他状态也使用同一组物态函数，不能把 $\Pi=\Pi_*(q)$ 作为约束。$\beta_1,\beta_2,r_1,r_2$ 可取正常数。因 $\dot A=O(\varepsilon)$，有 $r_0\ge\beta_* b/2$。式 B4 在整个物态盒内给出非负熵产生。

沿 B5 的历史，$NT=1$，$\theta=-3\dot A$。代入式 B3 的体应力方程，
$$
 \begin{aligned}
 \beta_0D\Pi&=\beta_*\dot\Pi,\\
 \tfrac12 T\nabla_a(\beta_0 U^a/T)
 &=\beta_*\left(\dot N/N+\tfrac12N\theta\right),\\
 \theta+\beta_*(\dot\Pi+b\Pi)&=0 .
 \end{aligned}
$$
最后一式由 B5 成立。热通量和剪切应力方程仍由 $X_1=X_2=0$ 成立。故这条解有实际的体黏性耗散 $r_0\Pi_*^2/T>0$，且反应也产熵。局部热力学核对给 $T D\sigma=-E_qDq-V\Pi_*\theta$。把式 B1 的二次熵项一起求导才得到式 B4。多出来的一项不应在热力学第一定律中删去。

几何双向类时测地完备和连续不可延拓沿用 NR36，因为 $A$ 有两个单调段、全变差有限，$F,N$ 仍有严格正的上下界。终态光滑可拼接，原始热流、体应力、剪切应力的全部数据也已给定。若采用下两节的严格正性条件，就可以由本版 A 篇对任意同类候选解的比较得到无重启结论。两套历史都只允许原定物质自由度，不含额外的微观状态。

参数中的“足够小”有实际作用。在赤道 $N=1/A$、$V=1/[(1+\lambda)A^3]$、$\eta=2V(A+\lambda A^2+\ddot A)-2$。用 $Dq=-AqL^2$ 和上面的第一定律可直接算
$$
 \frac{E_q}{q}=A\left(2+\frac{\dot\eta}{q^2L^2}\right)
 -\frac{3V\Pi_*\dot A}{Aq^2 L^2}.
$$
取 $\lambda=0.1,\ k=4,\ \kappa=b=1,\ \beta_*=8,\ L=2.8$。脚本按解析导数核验，$\varepsilon=10^{-7}$ 时该比值约为 $-0.8423$，$T\nabla_a S^a$ 约为 $-9.01\times10^{-6}$，这组参数必须舍弃。改取 $\varepsilon=10^{-10}$ 时同一点比值约为 $1.9972$ 且熵产生为正。数值样点只用于复核等式与排查反例，存在统一小参数范围依靠 B6 的紧集证明，未以抽样确认某个数值对全物态盒有效。

## B8　传热和剪切扰动的完整主部

**重返 NR03、NR34。** 仅检验冻结成分的声速还不够。在耗散量为零的状态，在局部流体静止正交标架中冻结系数，保留一阶导数。写 $x=(\delta V,\delta\sigma,\delta q)^{\mathsf T}$，$y_i=(v_i,Q_i)^{\mathsf T}$，其中 $v$ 是速度扰动，耗散扰动省略 $\delta$。设
$$
 K=n E'',\quad
 B_m=\begin{pmatrix}-V&0\\0&V/T\\0&0\end{pmatrix},\quad
 M=\begin{pmatrix}W&1\\1&\beta_1\end{pmatrix},\quad
 e=\begin{pmatrix}1\\0\end{pmatrix}.
$$
$E''$ 为对三个物态变量的 Hessian。粒子方程、反应方程和 B2 的能量式给
$\partial_t x+B_m\partial_i y_i=0$。反应没有空间导数，其主部给 $\partial_t\delta q=0$，已用此行消去能量式中的 $E_q\partial_t\delta q$。因 $B_m^{\mathsf T}K x=(\delta P,\delta T/T)^{\mathsf T}$，动量与热流方程具有相同的交叉系数。完整物质主部可写成
$$
 \begin{aligned}
 K\partial_t x+K B_m\partial_i y_i&=0,\\
 M\partial_t y_i+B_m^{\mathsf T}K\partial_i x
       +e(\partial_i\Pi+\partial_j\pi_{ij})&=0,\\
 \beta_0\partial_t\Pi+\partial_i v_i&=0,\\
 \beta_2\partial_t\pi_{ij}+\partial_{\langle i}v_{j\rangle}&=0 .
 \end{aligned} \tag{B7}
$$
张量内积用全收缩。迹为零使投影后的对称梯度与散度在主矩阵中互为转置。若 $M>0$，此冻结系统对称双曲，时间二次型与空间通量为
$$
 \begin{aligned}
 2\mathscr E&=x^{\mathsf T}Kx+\sum_i y_i^{\mathsf T}M y_i+
 \beta_0\Pi^2+\beta_2|\pi|^2,\\
 \mathscr J_i&=v_i(\delta P+\Pi)+Q_i\delta T/T+v_j\pi_{ij}.
 \end{aligned}
$$
由逐行乘变量求和可核对 $\partial_t\mathscr E+\partial_i\mathscr J_i=0$。背景变化及源项并不包含在这个主部恒等式中。

## B9　精确检查十五个物质特征速度

固定任意单位方向，旋转到第一轴。对非零速度 $c$，由式 B7 消去 $x,\Pi,\pi$，纵向的 $c^2$ 是 $R_L y=c^2 M y$ 的两个正根，按重数计算，其中
$$
 R_L=B_m^{\mathsf T}K B_m+
 \left(\beta_0^{-1}+\frac{2}{3\beta_2}\right)ee^{\mathsf T}
 =
 \begin{pmatrix}
 VE_{VV}+\beta_0^{-1}+2/(3\beta_2)&-VE_{V\sigma}/T\\
 -VE_{V\sigma}/T&VE_{\sigma\sigma}/T^2
 \end{pmatrix}.
$$
系数 $2/3$ 来自第一轴上的无迹投影。两个横向各有 $R_T=ee^{\mathsf T}/(2\beta_2)$，对应非零速度平方
$$
 c_T^2=\frac{\beta_1}{2\beta_2(W\beta_1-1)}.
$$
纵向四个非零速度，两个横向合计四个非零速度，余下七个零速。由时间阵正定和对称性，不缺特征向量。因为 $R_L>R_T$，在 $K>0,\beta_i>0$ 下，正时间阵并满足全部冻结速度严格小于光速的条件恰是
$$
 M-R_L>0 . \tag{B8}
$$
这也给任一单位方向 $\omega$ 的 $|\omega_i\mathscr J_i|\le c_{\max}\mathscr E$，其中 $c_{\max}<1$ 是最大绝对特征速度。只要在紧平衡族上成立，就有共同余量。

取 NR24 终态的 $d=c_s^2$，$\delta=\beta_0^{-1}+2/(3\beta_2)$。由 $WV=2T$ 和 NR24 的 Hessian，
$$
 R_L=\begin{pmatrix}
 Wd+\delta&d\\d&(2\kappa/T+d)/W
 \end{pmatrix}.
$$
故式 B8 等价于
$$
 D_*=W(1-d)-\delta>0,\qquad
 \beta_1>\frac{2\kappa/T+d}{W}+\frac{(1-d)^2}{D_*}.
$$
例如用模型单位，$\kappa=1$、终态各 $\beta_i\ge8$。NR22 及 $N\le\cosh(\sqrt{0.2})$ 给 $W\ge1.49$、$0.10<d\le0.22$、$T>0.90$，故 $D_*>0.95$，第二项所要求的 $\beta_1$ 下界小于 $2.50$。B7 取 $\beta_*\ge8$ 即可，因为终态 $N\ge1$。若 A 篇采用更大的充分下界，可先加大这些常数再缩小 $\varepsilon$。相反，单有正熵产生不够。令 $\beta_1$ 从上方靠近 $1/W$，保持其余系数不变，横向速度会越过光速，式 B4 的符号照旧。

## B10　哪些因果性和停止结论可以直接使用

式 B8 严格时，平衡处冻结主部的信号锥在光锥内。物质系数及正交张量投影在邻域内连续，单位化的实类时和零法余向量组成紧集。因式 B7 在这组余向量上都可逆，邻近状态的原物质主符号仍无实类时或零特征余向量。引力按 NR13–15 一阶化后，联络项只含已经列作变量的度规一阶导数，引力源对物态也是代数项。几何波锥另保留光速。

**过去有体应力时还要再验一遍主部。** B3 的历史耗散量恒零，物态可取为一致接近终态族，因此式 B7–B8 直接适用。B5 的过去满足 $Q=\pi=0$ 而 $\Pi>0$。此时仍有空间旋转对称。设
$$
 M_\Pi=M+\Pi ee^{\mathsf T},\qquad
 B_\Pi=\begin{pmatrix}-V&0\\ V\Pi/T&V/T\\0&0\end{pmatrix},
 \qquad h=\ln(\beta_0/T).
$$
B2 的能量式给 $\partial_t x+B_\Pi\partial_i y_i=0$。动量与热流方程只需把 $M$ 改成 $M_\Pi$，空间块仍用原 $B_m^{\mathsf T}K$。剪切主部不变。把 $\partial_t h$ 用物态方程消去后，体应力主部为 $\partial_t\delta\Pi+(f,g)\partial_i y_i=0$，其中
$$
 f=\beta_0^{-1}+\frac{\Pi}{2}
 (1+Vh_V-V\Pi h_\sigma/T),\qquad
 g=-\frac{\Pi V}{2T}h_\sigma.
$$
故纵向速度平方由下列实矩阵对给出，
$$
 R_\Pi=B_m^{\mathsf T}K B_\Pi+e(f,g)+2ee^{\mathsf T}/(3\beta_2),
 \qquad R_\Pi y=c^2 M_\Pi y .
$$
$R_\Pi$ 未必对称。但在终态两个纵向根必定互异。否则由对称性及 $M>0$ 知 $R_L$ 必与 $M$ 成比例。比较非对角元得比例为 $d$，比较左上角却多出 $\delta>0$。紧性给出统一根隙，因而可先选 $k$ 充分大、再选 $\varepsilon$ 充分小，使 B5 全段的这两个根保持互异、实且位于 $(0,1)$。横向仍是 B9 的公式，分母中的 $W$ 换成 $W+\Pi$。

零根也要查。解出时间导数后，主符号在 $(x,\delta\Pi,\delta\pi)$ 的九维组和 $(v,Q)$ 的六维组间只有两个非对角块。后一组作用到前一组只用三个速度分量与纵向热流，反向只输出三个动量方向和纵向热力的线性组合，各块秩至多四。已有八个非零速度，故零根的核维数和代数重数均为七。纵向与两个横向子空间独立，互相碰到同一速度时不影响完备性。各子空间内部的不同速度有统一间距，对应谱投影可用矩阵的 Lagrange 插值多项式表示，范数一致有界。空间旋转保持范数。由此在两套实际历史的每一点，流体静止标架内的冻结物质主符号都可一致对角化，且特征速度严格低于光速。

这里没有从实特征余向量的排除推断任意非平衡态都强双曲。若背景热流或剪切应力也不为零，横向分离可能失效，重根的实性和一般初值适定性仍需独立检查。特别是 $qL^2$ 在零处没有有限斜率，冻结主部不代表整套方程在那里具有经典线性化。A 篇的同资料比较只要求存在给定的静态延续，并检验假设有另一条经典解时会怎样。

两套有限时间停止的例子都保留了那条反应律。沿 B5 的历史，新增的体黏性熵产生对 $q$ 在零处平坦，$J_{\rm r}$ 仍与 $q^2 L^2$ 同阶。相对于偏差的熵产生都带有二次对数增强，超出了 NR46 及本版反向比较中足以排除首次停止的上界。若改用有限线性响应 $|Dq|\le Cq$ 且 $G=0$，$E_q=O(q)$ 和式 B4 直接给 $\nabla_aS^a\le C(q^2+\Pi^2+|Q|^2+|\pi|^2)$，适用对应的反向唯一性。精确停止仍然需要解释为何某一项相对剩余偏差衰减得如此快。
