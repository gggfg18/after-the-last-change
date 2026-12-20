# A　同一份静止资料会不会自己生出流动

## A1　把齐次限制撤掉

**重返 LC07–LC12、LC15、LC25、LC33。** 之前用一个尺度因子代表全空间。这里不同位置可以有不同的压力和密度，竞争解允许三维速度、密度起伏、剪切和度规波动。要排除的是完全相同的精确起点自行出现新变化。起点若有小误差，结论不跟着成立。

参考时空是无边界紧致空间 $S$ 上的静态柱
$$
 \bar g=-N(x)^2ds^2+\bar h_{ij}(x)dx^i dx^j,\qquad
 X=\partial_s,\quad \bar U=X/N,\quad N>0 .
$$
参考资料满足带固定宇宙项的爱因斯坦方程和完美流体方程，全部场不依赖 $s$。$U$ 是物质单位四速度，$n>0$ 为粒子数密度，$V=1/n$，$\sigma$ 为单位粒子熵，$z$ 为内变量。两种历史使用相同的局域比能 $E(V,\sigma,z)$，
$$
 \rho=n E,\qquad P=-E_V,\qquad W=\rho+P>0,\qquad
 T^{ab}=W U^a U^b+P g^{ab}.
$$
采用负正正正号差。参考场与给定初始资料取光滑，$E,E_V$ 在允许域联合连续。唯一用到的物质演化限制如下，
$$
 \nabla_a T^{ab}=0,\qquad \nabla_a(nU^a)=0,\qquad
 \nabla_a(n\sigma U^a)\ge0 .\tag{A1}
$$
要求参考历史本身也服从固定的内部规律，比较时不准引入外源、重新选择边界或更换物质函数。对手可以满足任何进一步的内部反应律。证明不用从反应律推出唯一性。本篇与 B 篇合读，取光滑度规和经典流体即可。允许的分布解条件另见 A11。几何规约将两套资料放到同一条带上，不把两套坐标先验认作物理上相同。

## A2　压力与内能之间需要什么关系

令 $b(x,\sigma)=b_0(x)+b_1(x)\sigma$，$b_j$ 光滑、$b_1\ge0$。在平衡值的统一邻域内要求
$$
 D=E(V,\sigma,z)+V\bar P(x)-b(x,\sigma)\ge0,\qquad
 \bar D=0,\qquad
 |\partial_x(Nb)|_{\sigma\ {\rm fixed}}\le C\sqrt D .
 \tag{A2}
$$
最后一个导数只对显含的 $x$ 求，不对实际熵场求导。若有限制熵范围，须证明候选解就在此范围内。固定其他变量后可将 $V$ 向两边稍作移动，且同样满足不等式。要求 $b$ 在附近为正，$\bar b=\bar V\bar W$。若已知 $V=\bar V,\rho=\bar\rho,D=0$，还要求这些条件和允许的物质域一起能唯一确定 $\sigma,z$ 的参考值，或能由独立的守恒律确定它们。否则最终仅能断言几何、应力、速度和数密度保持不变。

有两种便于核验的情形。

* 若 $N b=\mu_\infty+\Theta_\infty\sigma$，其中 $\mu_\infty$ 和 $\Theta_\infty>0$ 为常数，空间导数为零。只需在各点核对带相应压力的比能支撑平面。C 篇给出了真正不均匀的例子。
* 若初始熵在空间恒为 $\sigma_0$，经典解由式 A1 沿流线有 $\sigma\ge\sigma_0$。取 $b=\bar V\bar W$，要求 $N b$ 恒定。对这段熵范围只需 LC07 的固定熵支撑下界及正温。尤其适用于 LC11 的齐次初值和任意非齐次竞争解。

不要求 $D$ 从下控制 $|V-\bar V|^2$，也不要求它控制全部内变量的平方。若有更强的 $D\ge c|\sigma-\bar\sigma|^2$，且 $\partial_x(Nb)$ 在参考熵取值处为零，上式导数条件也成立。沿实际场的变化不计入该偏导数。相对能量思路可与 [Gavassino 关于 Gibbs 稳定性与信息流的研究](https://arxiv.org/abs/2104.09142) 对读。下文另需比较两套动力学度规以及密度源项。

## A3　固定成分声速与一个有限变化不等式

全局结论采用 $V$ 方向二阶可微，并在所有邻近状态要求
$$
 E_{VV}\le W/V .
$$
因为 $\partial_V\rho=-W/V$，这就是 $(\partial P/\partial\rho)_{\sigma,z}\le1$。物理例子另有正声速平方。此项上界本身没有替所有反应自由度证明因果传播。

在给定一点固定 $x,\sigma,z$，记 $H(r)=E(r,\sigma,z)+r\bar P$。沿 $r=V e^y$，令 $f(y)=H(r)$，则
$$
 f''=rH'+r^2E_{rr}\le r(\bar P-P)+r W= f.
$$
所以 $f(y)\le H(V)\cosh y-V\Delta P\sinh y$，其中 $\Delta P=P-\bar P$。为见两侧都成立，$[e^y(f\prime-f)]\prime=e^y(f\prime\prime-f)\le0$，故 $e^y(f\prime-f)$ 不增。把 $(e^{-y}f)\prime=e^{-2y}e^y(f\prime-f)$ 在零和 $y$ 之间积分即得，负向积分时次序也反转。此法无需二阶导数连续。取 $\tanh y=V\Delta P/H(V)$，靠近参考值时该步仍在支撑下界的邻域内。用 $f(y)\ge b>0$ 得
$$
 (V\Delta P)^2\le H(V)^2-b^2=(2b+D)D .
 \tag{A3}
$$
特别是 $|\Delta P|\le C\sqrt D$。式 A3 的首项常数保留了声速等于光速的边缘情形。

## A4　比较两个度规时，先用实际度规把时间方向归一

设 $k=g-\bar g$，$L=\sqrt{-g(X,X)}$，$Y=X/L$。在足够短的比较区间内 $Y$ 仍为未来单位类时向量。写 $U=\gamma(Y+v)$，$v$ 与 $Y$ 正交，$r=|v|$，$\gamma=(1-r^2)^{-1/2}$。设计以下比较流，
$$
 J^a=-T^a{}_b X^b+\bar P X^a-L b n U^a,\qquad
 F=D+r^2 .
 \tag{A4}
$$
所有指标均用实际度规移动。令 $B=nb$、$d=nD$，则 $W=B+d+\Delta P$。在 $Y$ 的正交标架中
$$
 J/L=(W\gamma-B)U-\Delta P Y,\qquad
 J^0/L=d+(\gamma-1)\big(W(\gamma+1)-B\big).
$$
因为 $\bar B=\bar W>0$，局部有 $cF\le J^0\le C F$。空间分量长度为 $L\gamma r|W\gamma-B|$。要控制任意倾斜的类空切片，还须检查流的方向。

对沿 $v$ 两个方向的零向量分别检验，用 $\gamma^2(1\pm r)=1/(1\mp r)$ 可得
$$
 \frac{J^0\pm J^\parallel}{L}
 =\frac{B+d\pm r\Delta P-B/\gamma}{1\mp r}.
$$
由式 A3 有 $B+d\ge\sqrt{B^2+\Delta P^2}$。再对 $(1/\gamma,r)$ 用 Cauchy 不等式，两个分子都非负。故 $J$ 为未来因果向量或零。任给固定光滑紧致类空图 $\tau=s-\varphi(x)=0$，比较条带选得足够短后，
$$
 c_\varphi F\le J^\tau\le C_\varphi F .
 \tag{A5}
$$
常数可依赖该图的倾斜程度。这里只要求每一张所用图都有自己的严格类空余量，没有假设对所有接近光锥的切片共用下界。

## A5　实际度规的变化如何进入物质方程

从式 A1 及 $X(\bar P)=0$ 展开散度，在比较坐标中 $\partial_\tau=\partial_s$、$\mathcal L_Xg=\partial_\tau k$。记 $K=\partial_\tau k$。得到
$$
 \nabla_aJ^a\le
 -\tfrac12 (T^{ab}-\bar P g^{ab})K_{ab}
 -nU^a\partial_a(Lb)|_{\sigma\ {\rm fixed}} .
 \tag{A6}
$$
这是因为 $L b_1$ 乘的是非负的熵产生，符号为负。利用 $X(L)=-LK(Y,Y)/2$，沿 $Y$ 的最后一项等于 $B\gamma K(Y,Y)/2$。因此式 A6 中与 $K$ 相乘的张量由
$$
 W U U-B\gamma YY+\Delta P g^{-1}
$$
组成。其范数至多 $C(r+D+|\Delta P|)$。所有出现的范数都相对于固定光滑正定背景，紧条带上等价。这一步消掉了本来会单独出现的密度差。

沿 $v$ 的剩余导数由式 A2 和 $L-N=O(|k|)$ 控制。具体地，
$$
 |\partial(Lb)|_{\sigma\ {\rm fixed}}\le C(\sqrt D+|k|+|\partial k|).
$$
这里 $\partial$ 包含时间和空间导数，允许用固定背景联络替代。因此在式 A3 下，
$$
 \nabla_a J^a\le C(F+|k|^2+|\partial k|^2) .
$$
令 $d\lambda$ 为 $S$ 上固定光滑正测度，$m$ 由 $d{\rm vol}_g=m\,d\tau\,d\lambda$ 定义。取 $E_f(t)=\int_S mJ^\tau d\lambda$，$E_g$ 为与 $\int_S(|k|^2+|\partial k|^2)d\lambda$ 等价的波能量。紧致无边界给出
$$
 E_f(t)\le C\int_0^t(E_f+E_g)(u)\,du .
 \tag{A7}
$$
这里两份初值完全相同，初始比较能量为零。

## A6　密度偏差可以很大，为什么重力估计仍有希望

**新增方法。** 只靠 $D$，一般无法估计 $|n-\bar n|^2$。例如在一个容积区间让 $E+\bar P V$ 恒定，整个区间都有 $D=0$。爱因斯坦方程却直接读取 $\rho$，所以式 A7 尚未闭合。下面只用流体守恒控制这个缺口。

采用图坐标 $(\tau,x)$，$\partial_\tau=X$，故 $\bar U^i=Y^i=0$，$\bar U^\tau=1/N$，不要求切片正交于它。以 $d\lambda$ 为固定测度，记
$$
 q=mnU^\tau-\bar m\bar n/N,\qquad j^i=mnU^i .
$$
由粒子守恒，
$$
 \partial_\tau q+\operatorname{div}_\lambda j=0,\quad q(0)=0,\qquad
 |j|\le C r,\quad
 n-\bar n=(N/\bar m)q+O(r+|k|).
 \tag{A8}
$$
最后一式由 $U^\tau=1/N+O(r+|k|)$ 得到。

还要处理 $b$ 随熵变化的部分。若 $b_1$ 不为零且 $D$ 未必控制熵差，不能无偿使用 $|b-\bar b|\le C\sqrt D$。为统一处理，以下引入另一股流。记
$$
 Q=mn b\,U^\tau-\bar m\bar n\bar b/N,\qquad
 J_b^i=mn b\,U^i,\qquad \mathcal S=\nabla_a(n\sigma U^a)\ge0 .
$$
此处 $\bar b=b(x,\bar\sigma(x))$。由式 A1，
$$
 \partial_\tau Q+\operatorname{div}_\lambda J_b
 =m b_1\mathcal S+mn U^i\partial_i b|_{\sigma\ {\rm fixed}} .
 \tag{A9}
$$
第二项为 $O(r)$。第一项允许是非负测度，恰好是式 A6 中尚未丢弃的耗散。具体地，若
$$
 \mathcal R(t)=\int_{[0,t]\times S}m L b_1\mathcal S\,d\tau\,d\lambda ,
$$
则在式 A7 的左端可以加上 $\mathcal R(t)$。若 $b_1=0$，式 A9 的第一项完全消失。

由 $\rho=nb+nD-\bar P$ 直接得到 $\rho-\bar\rho=(N/\bar m)Q+O(r+|k|+D)$。故用协变应力张量有
$$
 T-\bar T=A(x)Q+R_T,\quad
 A=(N/\bar m)\bar U^\flat\otimes\bar U^\flat,\qquad
 |R_T|\le C\big(r+|k|+D+|\Delta P|\big).
 \tag{A10}
$$
$\flat$ 表示由参考度规降指标。$A$ 与 $\tau$ 无关。式 A8 用于最后恢复 $n$，式 A9 用于处理引力源。两者分开可以避免增加比容或熵的严格二次下界。

## A7　把未受控制的引力源化成受控制的通量

B4 的有符号波估计保留了应力张量与 $\partial_\tau k$ 的配对。式 A10 的 $R_T$ 部分用 Cauchy 不等式与式 A3 即可。剩余的一项形如
$$
 I(t)=\int_0^t\int_S Q(u,x)\,\partial_u w(u,x)\,d\lambda\,du,
 \qquad w=\mathcal A(x):k .
$$
取 $d\lambda$ 为 B4 的 $d\mu$。本篇的 $m$ 是体积比，B 篇的正定辅助度规在此记作 $m_B$。具体为 $w=\langle k,\mathcal A_{\bar g}(A)\rangle_{m_B}$，固定光滑系数包括式 A10 的 $A$ 和 B4 的迹反转。取 $w(t,x)$ 表示条带末端函数。将时间积分次序交换，利用 $Q(0)=0$ 和式 A9，有精确公式
$$
 \begin{aligned}
 I(t)={}&\int_0^t\!\!\int_S J_b(u)\cdot d_x\{w(t)-w(u)\}\,d\lambda\,du\\
 &+\int_0^t\!\!\int_S\{w(t)-w(u)\}\,mn U^i\partial_i b\,d\lambda\,du\\
 &+\int_0^t\!\!\int_S\{w(t)-w(u)\}m b_1\mathcal S\,d\lambda\,du .
 \end{aligned} \tag{A11}
$$
也可以把 $w(t)-w(u)$ 直接当成弱方程的试验函数。空间没有边界，积分末端该函数为零，初端 $Q=0$。这一步必须先保留源项的符号，提前估计 $\int |Q||\partial_\tau k|$ 会丢失所需信息。

前两行的同日部分至多为 $C\int_0^t(E_f+E_g)$。两处末端部分合计至多
$$
 C\sqrt{E_g(t)}\sqrt{t\int_0^t E_f(u)\,du}
 \le \tfrac14 E_g(t)+C t\int_0^t E_f(u)\,du .
$$
最后一行由 $L$ 有正下界及 $\|w\|_\infty$ 有界，绝对值至多为 $C_0\mathcal R(t)$。不需要假设熵产生接近零。对光滑或有强迹的弱流体，以上结论分别对所有标准端点或几乎所有端点成立。

## A8　不能发动非均匀流动的条件定理

综合 B4 和式 A11 得
$$
 \tfrac34 E_g(t)\le C\int_0^t(E_g+E_f)(u)\,du+C_0\mathcal R(t) .
$$
给保留耗散的式 A7 乘上 $C_0+1$ 后相加，令 $G=\tfrac34 E_g+(C_0+1)E_f$。于是
$$
 0\le G(t)+\mathcal R(t)\le C'\int_0^tG(u)\,du .
$$
积分右端从零起步，Grönwall 不等式给 $E_g=E_f=0$。因此 $g=\bar g$，$U=Y=\bar U$，$D=0$。再用式 A8，$j=0$ 给 $n=\bar n$。爱因斯坦方程固定 $T$，所以 $\rho=\bar\rho$，$P=\bar P$。在 A2 的内变量识别条件下，熵和内变量全恢复为初值。若缺少该条件，先在所用邻域内只得已列出的几何及流体宏观量结论。LC10 中不进入应力的独立平坦变量仍可作为反例。

这一推导对任意固定光滑类空图有效。B 篇说明怎样从局部结论推出给定完整过去后，任何所列类的最大整体双曲发展均有完整静态未来，并由 LC33 得未来类时测地完备。既没有假设新解预先具有空间对称性，也没有预设含内变量的方程对所有初值都有唯一发展。

## A9　立即应用到上一版真正膨胀过的解

**重返 LC03–LC06、LC11、LC12。** 保留旧版 Q5 的相同物质函数、宇宙常数和全部负时间历史，允许之后任意三维变化。终态 $\bar V=1$、$\bar W=2$、$\bar\sigma=0$、$N=1$，故取 $b=2$。由沿流线的熵不减与 LC11 固定熵切平面证明，
$$
 D=E(V,\sigma,z)+V/2-2\ge0 .
$$
附近等号唯一给 $V=1,\sigma=z=0$。固定成分有 $P=\rho/3+Q_1(z)$，所以声速平方恰为 $1/3$。式 A2 的导数条件自动满足。旧解光滑接合，静态未来合法。

因此这个确实曾膨胀、反应和产熵的宇宙，从同一停止资料出发，**允许非均匀、非球对称的候选解后，也无法自行生出密度波、速度场或引力辐射**。无须删去它过去的任何一段。它的几何未来结论沿用 LC12。若把初始数据改动一点，或在某一边界加入外源，式 A11 的初值或边界项不再消失。本定理没有证明该静止解对扰动稳定。

## A10　只在正交短条带里，临界指数是否改变

**重返 LC15–LC17。** 仅在静态参考的正交初始面上，改用压力的单侧模连续条件。固定熵、内变量，若 $r_V=|V-\widetilde V|$ 很小，
$$
 (E_V(V)-E_V(\widetilde V))(V-\widetilde V)
 \le C r_V^2\ln^p(e/r_V),\qquad 0\le p\le2 .
$$
取 $D>0$ 时沿下降方向的步长 $\sqrt D/\ln^{p/2}(K/D)$，固定 $K$ 足够大。用式 A2 的非负性及 LC15 的单侧余项积分，得
$$
 |\Delta P|\le C\sqrt D\ln^{p/2}(K/D) .
$$
$D=0$ 时按内点极小值取零。这个估计不能自动保证任意倾斜面的正通量。正交图坐标中，$g$ 接近 $\bar g$ 时，$J^\tau=J^0/L+O(|k|\,|J^{\rm spatial}|)$，其中右端标架取实际 $Y$。由 A4 的空间公式，$|J^{\rm spatial}|\le C r$ 在邻域内成立。因此 $J^\tau\ge cF-C|k|^2$，上界亦受 $C(F+|k|^2)$ 控制。把式 A7 中的比较能量改用 $E_f+C_1 E_g$ 可以获得非负性。为避免能量乘数冲突，可先缩短条带。因 $\Delta P,D,r$ 在参考值处为零，可使 $|J^{\rm spatial}|\le\eta r$ 中的 $\eta$ 任意小，从而负项系数任意小。式 A11 中的 $C_0$ 可用固定初始邻域中系数的上界控制，甚至随 $\|k\|_\infty$ 变小。选定权重后即可吸收负项。

保留全部含压强差的乘积，令 $H=F+|k|^2+|\partial k|^2$。新增被积项至多为 $C H\ln^{p/2}(K/H)$，因为 $\sqrt D\ln^{p/2}(K/D)$ 在所用区间递增。取归一化空间测度，右侧关于 $H$ 凹且递增。由 Jensen 不等式和同样吸收步骤，存在与 $\int H$ 等价的非负 $G$ 满足
$$
 G(t)\le C\int_0^t G(u)\ln^{p/2}(K'/G(u))\,du .
$$
对右端加任意正数再积分倒数并令其降至零，由 $\int_{0^+}dy/(y\ln^{p/2}(K'/y))=\infty$ 得 $G=0$。于是不能从精确正交资料立即重启。指数超过二允许 LC17 的齐次反例，故这个局部结论在允许该类有限正则性时没有统一的更大阈值。反例的度规在接缝是光滑的，见下节。没有因为正交面有界就宣称超光速情形下任意倾斜面的唯一性。

## A11　正则性、初始迹和临界反例

LC17 只需经典正则性。为比较本篇的光滑度规类，写其出发律 $u'=u f(\ln(1/u))$。沿出发支，当 $\ell=\ln(1/u)\to\infty$ 时，$f(\ell)$ 渐近于正数乘 $\ell^{p/2}$。由 LC16–LC17 的显式公式，$f$ 的任意固定阶导数都至多多项式增长。具体地，$B_0+R_0=3(V^{2/3}-1)^2/(2V^{1/3})$，代 $V=1+u^2$ 可提出 $u^4$，余项关于 $u^2$ 在零解析。另有 $\psi(u^4 L^p)/u^4=L^p/(100(1+u^4L^p))$，$L=1+\ell+\ln(1+e^{-\ell})$，开平方的正因子在无穷处远离零。故任意次作用 $-f(\ell)\partial_\ell$ 到 $u=e^{-\ell}$，结果仍趋零。尺度因子、压强及密度的非常数项也有同样性质。该启动历史可在接缝光滑接零，物质定律在整个状态空间的正则性仍然有限。

A1–A8 可直接用在连续的近参考物质场上，此时散度取分布意义，式 A1、初始强迹和适用邻域仍须满足。对仅有界可测的解，还须在每个平衡图后有相同的强迹和本质值域控制。熵产生为非负分布，因而是局部有限测度。若用恒定 $b$ 且要求熵逐点不低于初始值，则该范围必须由流线输运、另行证明的最小熵原理或直接假设保证，不能自动套用经典链式法则。A9 只需经典流体。没有证明对所有奇异几何、任意远离邻域的弱解或无约束的微观场也成立。
