# D　整个宇宙的电场和磁场同时归零，下一刻会怎样

## D1　把电流和电荷也当作物质状态

**重返 HT38、第二十六版 F1–F3 和本版 A 篇。** 若流过介质的电流有惯性，知道此刻的电场还缺一份初值。我们检验两个问题。整张切片上的电磁场能否同时归零？有了这份初值，哪些未来会被强制排除？

[Dash 等的原文第 II 节和式 (31)](https://arxiv.org/pdf/2211.09459) 讨论了电荷扩散弛豫及熵流的二次修正。[Denicol 等](https://arxiv.org/abs/1902.01699) 从动力学推导了更完整的二阶输运方程。以下专门选一套能逐项验算的现象学物质律。储能、压力、膨胀项和电阻的具体配方均为新增假设。没有采用文献参数来拟合实际等离子体。

沿用 LC02 的单位、爱因斯坦方程和第二十六版 F1 的符号。流体四速 $U^2=-1$，$D=\nabla_U$，$\Delta=g+U\otimes U$ 为空间投影，$\Theta=\nabla_a U^a$。取三份分别守恒的电荷，$n>0$ 是随流守恒的物质数密度，$x_i$ 是每个物质粒子的平均净荷。规定
$$
 \nabla_a(nU^a)=0,\qquad
 J_i=nx_iU+j_i,\qquad U\cdot j_i=0,
$$
$$
 dF_i=0,\qquad \nabla_a F_i^{ba}=J_i^b,\qquad E_i^a=F_i^{ab}U_b .
$$
由反对称性，$\nabla_aJ_i^a=0$，即 $nDx_i=-\nabla_a j_i^a$。也将它列为逐点方程。没有外来电流。三份电磁应力总和记作 $T_{\rm em}$，介质应力取完美流体形式，满足
$$
 T_m^{ab}=\rho_m U^aU^b+P_m\Delta^{ab},\qquad
 \nabla_a T_m^{ab}=\sum_i F_i^{bc}J_{ic}=-\nabla_a T_{\rm em}^{ab}.
$$

## D2　电场做的功先去了哪里

反应变量 $z$、$Dz$、$Q=Q_1(z)$ 沿用 LC03–LC05，去掉 $v$。取 $\alpha=1/4$，$|x|^2=\sum_i x_i^2$，$|j|^2=\sum_i j_i\cdot j_i$。保留 HT38 在中性、无电流时的物质律，令
$$
 \rho_h=\tfrac54 n^{4/3}\exp(\sigma+z^2+\alpha |x|^2/2)-\tfrac34Q,\qquad
 P_h=\rho_h/3+Q,\qquad nT=\rho_h+\tfrac34Q=\tfrac34 W_h ,
$$
其中 $W_h=\rho_h+P_h$，$\sigma$ 是每粒子熵。给电流分配正储能 $R$ 和各向同性压力 $R/3$，令
$$
 \beta=n^{-2/3},\qquad R=\beta |j|^2/2,\qquad
 \rho_m=\rho_h+R,\qquad P_m=P_h+R/3 .
$$
压力约定可用每粒子传导量 $w_i=j_i/n$ 检查。固定 $\sigma,z,x$ 和各 $w_i$ 的共动正交分量时，$R=n^{4/3}|w|^2/2$，故 $n\partial_n\rho_m-\rho_m=P_m$。这解释了标量压力的大小。忽略一般电流的各向异性应力仍是物质假设。

取连续电阻 $r(n,z)>0$，以下用 $\nabla_\perp=\Delta\nabla$。电流动力学为
$$
 \beta(\Delta D j_i+\Theta j_i)+r j_i=E_i-\alpha T\nabla_\perp x_i . \tag{D1}
$$
在无膨胀、无电荷梯度的静止系中，弛豫时间是 $\beta/r$，直流电导率是 $1/r$。这里 $D\beta=2\beta\Theta/3$。式 D1 乘 $j_i$ 求和，再从介质能量方程中扣去所得式，给出
$$
 \begin{aligned}
 DR+\tfrac43\Theta R
 &=\sum_i j_i\cdot(E_i-\alpha T\nabla x_i)-r|j|^2,\\
 D\rho_h+W_h\Theta
 &=r|j|^2+\alpha T\sum_i j_i\cdot\nabla x_i .
 \end{aligned} \tag{D2}
$$
这一收支解释了式 D1 中膨胀项的系数。即便某时刻电场做功为零，介质也能用原有电流的能量产热。

## D3　电流二次项和熵增

给定 $\rho_m,n,z,x$，先将 $R$ 暂设为零，从热状态方程反解出 $\bar\sigma,\bar T$。实际熵流为
$$
 S^a=n\sigma U^a-\alpha\sum_i x_i j_i^a,\qquad
 n\sigma=n\bar\sigma+n\log\!\left(1-\frac{R}{n\bar T}\right)
 =n\bar\sigma-\frac{\beta |j|^2}{2\bar T}+O(|j|^4).
$$
精确式要求 $R<n\bar T$。负二次项表示同一总能量下电流储能占去的部分。对 $\rho_h$ 全微分，减去粒子数守恒贡献后，左端 $D\rho_h+W_h\Theta$ 等于
$$
 nT\left[D\sigma+(2z-Q_z/W_h)Dz+\alpha\sum_i x_i Dx_i\right].
$$
用式 D2 和电荷守恒消掉 $Dx_i$，电荷项恰好合成散度。于是
$$
 \nabla_a S^a=n(-Dz)(2z-Q_z/W_h)+r|j|^2/T\ge0 . \tag{D3}
$$
这里及后文规定 $W_h\ge1$，沿用 LC05 的 $|Q_z|\le 10^{-15} z$。熵增式在有限电流下也精确成立。并没有把式 D1 中所有电场做功都直接记成不可逆发热。

## D4　任意经典竞争解不能在有限日期共同归零

**条件定理。** 对任一满足上述方程的解，取两张紧致无边界柯西面之间的紧致区域，具有光滑类空分叶。度规至少 $C^2$，物质和场至少 $C^1$，$n,T>0$。在区域内另要求
$$
 \alpha T\le n\beta . \tag{D4}
$$
若完整的 $(F_i,j_i,x_i)_i$ 在其中一张面上全零，则在整个区域都为零。结论双向成立，无需假设引力与流体初值问题整体唯一，也无需预先指定各竞争解的几何。

**证明。** 取 $Z=\alpha n T|x|^2/2$。构造估计用的能流
$$
 Y^a=-T_{\rm em}^{ab}U_b+(R+Z)U^a+\alpha T\sum_i x_i j_i^a .
$$
$Z$ 只用于控制电荷，爱因斯坦方程中没有重复加它。最后一项的空间长度至多 $2\sqrt{\alpha T/(n\beta)}\sqrt{ZR}\le Z+R$。电磁能流也因 $|E_i\times B_i|\le(|E_i|^2+|B_i|^2)/2$ 未来因果或为零。故对光滑分叶单位法向 $\nu$，$-Y\cdot\nu$ 与
$$
 e=-Y\cdot U=T_{\rm em}(U,U)+R+Z
$$
一致可比。具体地写 $\nu=\gamma(U+v)$，上下系数为 $\gamma(1\mp|v|)$，紧致性给出正下界。

对 $ZU$ 求散度，利用 $nDx_i=-\nabla_a j_i^a$。加上空间通量散度后留下的 $\alpha T\sum j_i\cdot\nabla x_i$ 被式 D2 抵消。电磁功也抵消，余下
$$
 \nabla_aY^a=-T_{\rm em}^{ab}\nabla_a U_b-\Theta R/3-r|j|^2
 +Z\,D\log T+\alpha\sum_i x_i j_i\cdot\nabla T . \tag{D5}
$$
前四项由有界系数乘 $e$ 控制，最后一项由式 D4 和 $|\nabla_\perp\log T|(Z+R)$ 控制。令 $\mathcal H(t)=\int_{\Sigma_t}(-Y\cdot\nu)\,dV$，用散度定理和有界的分叶 lapse 得 $|\mathcal H'|\le C\mathcal H$。两向积分即得结论。各解的 $C$ 允许不同。缺失正则性、出现奇异系数或有空间边界流出时，不能直接使用这一步。

## D5　静态几何中，连一段零产熵日期也不允许

若一张柯西面上 $F_i=j_i=0$，则 $J_i\cdot\nu=0$ 也由该面上的高斯约束得到。因 $U\cdot\nu\ne0$，电荷同样为零。D4 已排除从非零资料到达此面。若仅知某个开时间段 $F_i=0$，Maxwell 方程直接给 $J_i=0$，也会落入 D4。

**加强结论。** 从非零联合资料出发，在 D4 的条件下，若某段有零移位坐标 $g=-N^2dt^2+h_{ab}dy^a dy^b$、$N>0$，切片为完整 $S^3$ 柯西面，且总动量密度相对单位法向 $\nu=N^{-1}\partial_t$ 处处为零，那么任意两张不同日期的切片之间，总熵通量 $\int(-S\cdot\nu)dV_h$ 都严格增加。静态度规自动满足动量条件，因为空间度规与 lapse 均不依赖时间，爱因斯坦方程的混合时空分量为零。这里允许流体运动、空间变温和非齐次电荷。

**证明。** 假设两张切片的总熵通量相等。由式 D3、无边界及 $r>0$ 得整段 $j_i=0$。电荷守恒给 $Dx_i=0$，故式 D1 给 $E_i=\alpha T\nabla x_i$，投影已冗余。令 $U=\gamma(\nu+v)$，$v$ 为相对切片法向的三速度，$\gamma=(1-|v|^2)^{-1/2}$。记法向系电、磁场为 $\mathsf E_i,\mathsf B_i$。把 $E_i=F_i(\cdot,U)$ 的升指标形式投影到切片上，再写出动量条件，得到
$$
 \begin{aligned}
 \alpha T\,\operatorname{grad}_h x_i&=\gamma(\mathsf E_i+v\times\mathsf B_i),\\
 \sum_i\mathsf E_i\times\mathsf B_i&=-(\rho_m+P_m)\gamma^2v .
 \end{aligned}
$$
对法向系的高斯约束 $\operatorname{div}_h\mathsf E_i=n\gamma x_i$ 乘 $x_i$、求和并分部积分。利用 $\mathsf E_i\cdot(v\times\mathsf B_i)=-v\cdot(\mathsf E_i\times\mathsf B_i)$，
$$
 \int n\gamma |x|^2 dV_h
 =-\int\frac{\gamma}{\alpha T}
 \left[\sum_i|\mathsf E_i|^2+(\rho_m+P_m)\gamma^2|v|^2\right]dV_h .
$$
故 $x_i=\mathsf E_i=v=0$。整段内电场为零，直接分解 $d*F_i=dF_i=0$ 得空间外导数 $d_h(N\mathsf B_i^\flat)=0$ 和 $\operatorname{div}_h\mathsf B_i=0$，即使 $h$ 依赖日期也成立。三球面单连通，故 $N\mathsf B_i^\flat=d_h\phi_i$，对无散式乘 $\phi_i$ 积分给 $\int N|\mathsf B_i|^2dV_h=0$。这与 D4 矛盾。

因此即使允许流体相对静态坐标运动，几何和所有物质同时继承静态平移的未来也被排除。若几何光滑严格静态，还可以把三球面换成任意紧致连通定向无边界空间。因为正焓完美流体和 Maxwell 应力合计对每个非零零向量给出严格正的收缩，HT66–67 已证明此时 $H^1(\Sigma;\mathbb R)=0$，上述磁势仍存在。对于一般平稳旋转几何，必须另查总动量条件。

## D6　静止几何上让电磁场同时经过零点

保持 LC03、LC04 的 $b(s),z(s),n=b^{-3},U=\partial_s$ 和 LC02 的总引力源。取
$$
 r=n^{-1/3}a(z),\qquad a(z)=(1-e^{10}z)^2 .
$$
所有有限日期 $r>0$。沿用第二十六版 F2 的三条正交轴 $\widehat e_i$，其空间散度为零、旋度为自身的 $2/b$ 倍，沿 $U$ 平行。令 $\eta=\int_0^s b^{-1}ds$，点代表对 $\eta$ 求导。每一份场取同一组三个实振幅
$$
 E_i=b^{-2}D_e\widehat e_i,\qquad B_i=b^{-2}M\widehat e_i,\qquad
 j_i=b^{-3}K\widehat e_i,\qquad x_i=0 .
$$
电荷与两条无散约束均满足。Maxwell 方程给出前两式，式 D1 中 $\Theta j_i$ 抵消 $b^{-3}$ 的导数，$\beta=b^2$ 给出第三式，
$$
 \dot D_e=2M-K,\qquad \dot M=-2D_e,\qquad \dot K=D_e-aK . \tag{D6}
$$
每份电流平行于磁场，空间洛伦兹力为零。三份应力的方向项逐点相消，总电磁密度和储能之和为 $b^{-4}\mathcal E$，相应压力为其三分之一，其中
$$
 \mathcal E=\tfrac32(D_e^2+M^2+K^2),\qquad \dot{\mathcal E}=-3aK^2 . \tag{D7}
$$

在几何静止以后的 $s=\eta=1$，指定
$$
 (D_e,M,K)=(0,0,k),\qquad k=1/100 .
$$
线性方程向两侧唯一决定全部振幅。此刻三份电场、磁场和电磁应力全零，$\dot D_e=-k$，$\ddot M=2k$。前后紧邻日期都有电磁能。此刻介质仍有 $R=3k^2/2$，且由式 D3 正在产熵。取此解在零日的完整资料作初值，**在上述三轴模式内**，归零与重发都由同一初值强制发生，第一日没有外界操作。

与 A3 对照，在 $s=1+\epsilon$ 有 $P_J=3D_eK=-3k^2\epsilon+O(\epsilon^2)$。所以重发时电流向电磁场返还功，打破了 A3 的瞬时非负功假设。同时 $r|j|^2$ 仍然为正。两份支出都来自式 D2 中的储能，完全不必从外界补充能量。

## D7　检查无限过去、完整引力源和正温

共形时间也覆盖整条实线。过去总阻尼满足
$$
 I=\int_{-\infty}^0 a\,d\eta
 =\int_{10}^{\infty}
 \frac{(1-e^{10-L})^2}{b(L)L^2\chi(L)}\,dL<1/5 .
$$
由 LC03，$b^{-1}<2$，$\chi(L)\ge1-e^{10-L}$，最后一项直接对 $2/L^2$ 积分。由式 D7，$\dot{\mathcal E}\ge-2a\mathcal E$。因此全部历史上
$$
 0<\mathcal E\le \tfrac32 k^2 e^{2(1+I)}<1/4 .
$$
向无限过去延伸所用的额外条件是电阻趋零足够快。介质在每个有限日期仍有严格正电阻。

取 $\rho$ 为 LC02 的总密度，设
$$
 \rho_h=\rho-b^{-4}\mathcal E
 =\rho_{f,\mathrm{HT38}}+b^{-4}(1/4-\mathcal E).
$$
按 D2 反解 $\sigma$。相对 HT38，热密度增加的正量同时增加其三分之一的压力，故 $W_h>1$、$\rho_h>|P_h|$、$T>0$。又有
$$
 \frac{\alpha T}{n\beta}=\alpha b^4(\rho_h+3Q/4)<1/2
$$
由 LC05 的密度压力界直接得到。总压力恰是 $\rho/3+Q$，所有引力方程成立。总守恒减去式 D7 给出 $D\rho_h+W_h\Theta=3aK^2/b^5=r|j|^2$，空间动量方程两侧均为零。式 D3 的热量没有流出这个宇宙，零日比熵也随之改变，不能沿用 HT38 的零值。

时空与 LC12 完全相同，双向类时测地完备且 $C^0$ 不可延拓，物质和场在所有有限日期光滑。限定在上述模式中，固定完整过去后 $z$ 由非负、单调性固定，$b$ 由 LC02 的尺度方程固定，场和电流由式 D6 固定，热状态由剩余密度固定。一般竞争解仅用 D4–D5 排除相应结局，未主张它们也在同一天经过零点。

## D8　一次归零和永久结束可以严格分开

零日以后 $a=1$，式 D6 的常矩阵记作 $A$。若 $\lambda$ 是其任一复特征值，取对应特征向量，把式 D7 改用复模方得 $\operatorname{Re}\lambda\le0$。等号迫使 $K=0$，继而第三式迫使 $D_e=0$，第一式迫使 $M=0$，与特征向量非零矛盾。故全部振幅指数衰减。零日以后
$$
 \sigma(s)=\log\!\frac{3/2-\mathcal E(s)}{5/4}\ \longrightarrow\ \log(6/5).
$$
任意非空开区间内 $K$ 都不可能恒零，否则式 D6 迫使全部振幅为零。因此任意两个不同的非负日期之间，比熵严格增加，尽管剩余熵增总量有限。

更强地，**第一日是几何静止以后唯一一次全场同时归零**。令 $w=(0,0,1)^{\mathsf T}$，则 $Aw=(-1,0,-1)^{\mathsf T}$、$A^2w=(1,2,0)^{\mathsf T}$，三向量构成基。若两次归零相隔 $\delta>0$，则 $e^{\delta A}w=cw$。由交换性，另外两个基向量也以相同倍数缩放，故 $e^{\delta A}=c\,\mathrm{Id}$。这要求 $A$ 的所有特征值有同一实部，由迹可知应为 $-1/3$。实三次特征多项式 $\lambda^3+\lambda^2+5\lambda+4$ 有实根，但在 $-1/3$ 取值 $65/27$，矛盾。

因此，在一条完整历史里，电磁场确有最后一个全零日，以后却始终有非零电磁场。若将整个宇宙的状态也说成停止，就遗漏了当时仍在传导的电流。这里找到了内部的物理差别，未建造能保存任意精度读数的装置，也没有据此证明客观流逝。式 D4 是估计能流的充分条件，完整非线性物质律的因果适定性与微观实现仍需另证。
