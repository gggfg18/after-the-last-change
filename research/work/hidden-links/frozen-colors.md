# E　静止以前，物质怎样留下空间图样

## E1　把原来的流体与新的物质分开

**重返 LC03–12、JE47、QO67。** 这次要由物质本身保留一张二点关系表。改变物质律，保留第 24 版真实膨胀过的参考几何。先构造一条有反馈的完整解，再问同一套新方程、同一完整过去能否自行重启。静态圆球上的恒等映射已有先例，见 [Lechner 等式 3.7](https://arxiv.org/pdf/gr-qc/0002031#page=9)。下文的动态写入、流体补偿与唯一性需要另证。

取 $c=8\pi G=1$，$\Lambda=3/2$，$g=-ds^2+b^2\gamma$，$\gamma$ 为单位三球面度规，$x\in S^3$。流体四速记为 $u$，沿流导数记为 $D$。用 LC11 的单反应流体，保留粒子数守恒、$z\ge0$ 与 $Dz=-zR$，零处右端取零。对 $z>0$ 令
$$
 L=\log(1/z)>10,\qquad
 R=L^2\begin{cases}1-\exp(1-1/(11-L)),&L<11,\\1,&L\ge11.\end{cases}
$$
按 LC03–05，参考过去 $s=-\int_L^\infty d\xi/R(\xi)$，$u=\partial_s$，$b=B(z)=\exp(-e^{-L^2})$，$n_0=B^{-3}$。下文构造物质函数时，撇号统一用 $R\partial_L$，$h=B'/B$。原密度与压力为
$$
 A=\tfrac32 n^{4/3}e^{\sigma+z^2},\qquad Q=2(1-B^{-2})-4h^2-2h',
 \qquad \rho_0=A-\tfrac34 Q,\qquad P_0=\rho_0/3+Q .
$$
参考熵按 $\rho_0=3(h^2+B^{-2})-\Lambda$ 确定。每个 $s<0$ 有 $h>0$。从 $s=0$ 起 $b=n=1$，$h=z=\sigma=0$，所有阶导数光滑接合。这里只复用原历史与函数，尚未断言增添物质后这条解仍然成立。

## E2　一种没有局部位置编号的物质

引入单位向量场 $U=(U_0,\mathbf U)\in S^m\subset\mathbb R^{m+1}$。极轴 $e_0$ 由耦合指定，最后 $m$ 个分量没有另给的方向参照。比较物质资料时允许一次共同的内部 $O(m)$ 转动，可报告量限于这种转动下的不变量。空间各点独立转动通常会改变梯度能量，并非这里的对称。单点轨道、整张场和两点内积必须分清。

先取 $m=4$，$N(x)=x$，$\lambda=3$。F 章容许更一般的 $N:S^3\to S^{m-1}$，满足
$$
 \Delta_\gamma N=-\lambda N,\qquad
 \partial_iN\cdot\partial_jN=\tfrac{\lambda}{3}\gamma_{ij}.
$$
要实现的解为 $U=(\cos\chi,\sin\chi\,N(x))$，其中
$$
 \chi(z)=\tfrac\pi2(1-e^{100-L^2}),\quad \chi(0)=\tfrac\pi2,\qquad
 K=\tfrac12(\chi')^2,\qquad
 F=\frac{\chi''+3h\chi'+\lambda\sin\chi\cos\chi/B^2}{\sin\chi}.
$$
这些是固定的局部成分函数。$L\downarrow10$ 时 $R$ 和 $\chi$ 都有简单零点，$\chi',\chi''$ 也各含 $L-10$ 因子，故可消去分母的零点。$L\to\infty$ 时，对 $z$ 任意固定阶微分带来的指数因子均被 $e^{-L^2}$ 压过。$K,F$ 在 $z=0$ 光滑延为零，$\chi-\pi/2$ 也在此平坦。

## E3　写入的动力学与能量交换

取 $\kappa>0$，波映射的动能项为 $-\kappa|\partial U|_g^2/2$，其中 $|\partial U|_g^2=g^{ab}\partial_aU\cdot\partial_bU$。规定
$$
 \begin{aligned}
 \Box_g U+|\partial U|_g^2 U&=F(z)(e_0-U_0 U),\\
 T^U_{ab}&=\kappa(\partial_aU\cdot\partial_bU-\tfrac12g_{ab}|\partial U|_g^2),\\
 \nabla^a T^f_{ab}&=-\kappa F(z)\partial_b U_0 .
 \end{aligned}
$$
对任意满足方程的构型，$U\cdot\partial_b U=0$ 给出 $\nabla^a T^U_{ab}=\kappa F\partial_b U_0$。总应力守恒，爱因斯坦方程采用两者之和。流体 $T^f$ 为完美流体。对一般状态，令
$$
 \begin{aligned}
 C(n,z,U_0)&=F(U_0-\cos\chi)-K(n/n_0)^2
                   -\tfrac{\lambda}{2} n^{2/3}\sin^2\chi ,\\
 \rho_f&=\rho_0+\kappa C,\qquad
 P_f=n\partial_n\rho_f-\rho_f,\qquad nT=\partial_\sigma\rho_f=A .
 \end{aligned}
$$
偏导固定其余独立变量。特别是 $U_0$ 在一般解中无需等于 $\cos\chi(z)$。把以上函数一次写进物质律以后，演化不用查询日期，也不按候选解重新调整。此处为匹配指定历史而设计材料，不能从已有物质定律唯一推出这些系数。

## E4　返回引力方程检验

代入 E2，球面切向方程化成 $\chi''+3h\chi'+\lambda\sin\chi\cos\chi/B^2=F\sin\chi$，其余切向分量由 $N$ 的特征方程满足。波映射在共动标架中没有能流，空间应力各向同性，
$$
 \rho_U=\kappa\left(K+\tfrac{\lambda}{2B^2}\sin^2\chi\right),\qquad
 P_U=\kappa\left(K-\tfrac{\lambda}{6B^2}\sin^2\chi\right).
$$
在 $n=n_0,\ U_0=\cos\chi$ 上，$\kappa C=-\rho_U$，$\kappa(nC_n-C)=-P_U$。因此 $\rho_f+\rho_U=\rho_0$，$P_f+P_U=P_0$。LC 的引力方程与初始约束逐点成立。新场的能量非负，由改变流体的内能承担。没有在原来的总密度上再加一次场能。

沿参考史，$\rho_U'+3h(\rho_U+P_U)=-\kappa F U_0'$，流体承担相反的交换。空间投影两侧均为零。对 $z>0$，保持实际 $n,U_0$ 不动求导，再代入参考值，有
$$
 \partial_z[K(n/n_0)^2]=(\chi''+3h\chi')\chi_z,\qquad
 C_z=(F\sin\chi-\chi''-3h\chi'-\lambda\sin\chi\cos\chi/B^2)\chi_z=0 .
$$
第一式用了 $n_0'/n_0=-3h$。故熵方程也沿用原解。$s\ge0$ 时 $U=(0,N(x))$，有严格正的空间梯度能量 $\kappa\lambda/2$，所有物质沿共动流不变。

## E5　正温与熵条件能覆盖多大范围

能量方程的流向投影给 $D\rho_f+(\rho_f+P_f)\nabla_a u^a=\kappa F DU_0$。由粒子数守恒和 $\partial_{U_0}\rho_f=\kappa F$，
$$
 A D\sigma=-\partial_z\rho_f\, Dz .
$$
固定有限 $\lambda$，考虑 $0.9\le n\le1.1,\ |\sigma|\le0.1,\ |U_0|\le1,\ 0\le z<e^{-10}$。用 E2 的延拓，$C_z/z$ 在两端都有有限极限，对整个盒子有界。由 LC05，$\partial_z\rho_f/z=2A-3Q_z/(4z)+\kappa C_z/z$ 在充分小 $\kappa$ 下对 $z>0$ 一致为正。故 $D\sigma\ge0$，参考过去严格产熵。温度始终为正。

固定成分和熵，写 $W_f=\rho_f+P_f$。有
$$
 \begin{aligned}
 W_f&=4A/3-\kappa[2K(n/n_0)^2+\tfrac{\lambda}{3} n^{2/3}\sin^2\chi],\\
 n\partial_nP_f&=4A/9+\kappa[-2K(n/n_0)^2+\tfrac{\lambda}{9} n^{2/3}\sin^2\chi].
 \end{aligned}
$$
由紧性与零耦合的严格余量，可同时保持 $\rho_f>|P_f|$、$W_f>0$ 和 $0<c_s^2=n\partial_nP_f/W_f<1$。参考历史在该范围内。没有对任意大密度或所有谐次共用同一 $\kappa$ 作保证。

## E6　同一完整过去能否自行重启

比较无外来边界、允许光滑等距拼接的光滑整体双曲发展。停面给出完整几何和流体数据，以及 $U$ 和法向导数，允许先做一次共同内部转动。对任意候选发展，沿流回到停面，由 $z\ge0,\ Dz\le0$ 得整个未来 $z=0$。此时 $F=0$，熵沿流不变，剩下光滑的爱因斯坦、流体与无源波映射方程。

按 NR13–15 取共同波映射坐标规范，度规差及其一阶初值为零。物质映射的差也满足波方程，主部取在共同参考解上，系数差乘光滑竞争解的二阶导数在紧领口内仅需零阶差控制。映射应力只含一阶导数。对度规和物质映射分别用含零阶差的波能量。流体使用 JE47 的压强、空间速度和熵变量，声学差能量为
$$
 \tfrac{(\delta P_f)^2}{2W_fc_s^2}+\tfrac{W_f}2|\delta u|^2+\tfrac12(\delta\sigma)^2 .
$$
其空间通量 $\delta P_f\,\delta u$ 的模至多为能量的 $c_s$ 倍。波方程的相应上界系数为一，故任一光滑严格类空图上的总差通量控制各差。一阶以内的低阶项由总差能量控制。紧片分部积分和零初值的 Grönwall 不等式给局部唯一性，不要求候选解空间齐次。

再按 NR18–19 沿实际流速识别相同位置，将比较延过每个有限柯西时间条带。若只占静态圆柱的真未来子域，沿已知领口补接完整圆柱仍是同类发展，违反最大性。给定同一完整过去后，唯一最大未来因此静止。LC12 的类时完备和连续不可延拓沿用原几何。这里未用反应终点处的反向唯一性，也未推广到冲击波或任意弱解。

## E7　精确停住不等于初值稳定

**改变初值，固定物质律。** 在停面取 $b=n=1,\ h=z=0$，保持同一 $N$，将实际极角改为 $\pi/2+\eta_0$，$0<\eta_0\ll1$，初速为零。为满足引力约束改取 $e^\sigma=1+\kappa\lambda\sin^2\eta_0/3$。沿此齐次应力解，$z$ 仍为零，$\sigma$ 恒定。实际极角偏差 $\eta$ 满足
$$
 \eta''+3(b'/b)\eta'=\lambda\sin\eta\cos\eta/b^2 .
$$
若解始终留在 $|b-1|,|b'/b|,|\eta|,|\eta'|<\delta$ 的固定小邻域，右端在正半边至少是 $c\eta$，$c>0$。从静止起 $\eta'$ 不能越过零变负，于是 $\eta''+3\delta\eta'\ge c\eta$。常系数等式的同初值解含正系数增长指数，非负的受迫项只会增加它。若留在邻域，光滑常微分方程也能继续，故必在有限日期离开。这个证明保留了引力反馈。有关其他靶空间和假设，可对照 [早期忽略引力的失稳分析](https://arxiv.org/abs/astro-ph/9702006)。

## E8　留下的图样能用来做什么

同一片空间上的二点内积为
$$
 U(s,x)\cdot U(s,y)=\cos^2\chi+\sin^2\chi\,N(x)\cdot N(y).
$$
在无穷过去它一致趋于一，在静止起点达到 $N(x)\cdot N(y)$。每个有限过去已有空间种子。没有从完全均匀且无相关的完整数据凭空产生图样。恒等映射例中，任何地点的单点内部轨道相同，两点关系却直接给出 $\cos d_\gamma(x,y)$。结合 QO08、QO09 的完整几何因果资料，首片圆距离就给出每一层切口的角半径，从而取回原无量纲日期。

静止以后，沿两条固定共动线的内积不再随两端日期变化。若只给内积而撤掉因果结构，不能靠它自行报时。空间图样作为物质关系确实存在，仍未证明静止物质能够启动一次新的比较。

texture_test.py 取 $\lambda=3$，对有限参考点和偏离状态核验波映射、能量交换、热力学偏导与改初值后的短程引力演化。数值只作有限复算。E5 的全域小耦合和 E7 的失稳分别依据解析不等式。
