# J　每次读数都可能早一点或晚一点

## J1　允许什么误差

沿用 [F3](../lasting-record/cosmos.md)、[G1、G3](../lasting-record/field-test.md) 和 [I1](../lasting-record/noise.md) 的两支宇宙、一次制备和未知正增益。这里的 $t$ 是无量纲共形时间。给定 $0<d\le0.03$，每次名义时刻 $t$ 和实际时刻 $v$ 满足
$$
0\le\varepsilon<d/2,\qquad \varepsilon<t\le D=d-\varepsilon,\qquad
t-\varepsilon\le v\le t+\varepsilon .
$$
这样无论偏差如何，实际时刻始终在 $(0,d]$ 内。各次可有不同的偏差，不赋予概率分布。仪器不输出 $v$。每次读到
$$
B\,\frac{y_k(v;\mu)}{w(v)}(1+e),\qquad
w(v)=\frac{a_k(v)^2}{1+a_k(v)^4},\quad |e|\le\delta<1.
$$
$B>0$ 恒定，$k=+,-$ 表示膨胀和收缩，$\mu=\sigma p$，$\sigma=\pm1$，$1/2\le p\le2$。$w$ 两支相同。乘以名义时刻的 $w(t)$ 不改变信息，不能用未知的 $w(v)$ 校正。没有另给实际相位戳、导数、第二种制备或独立的时间参考。

**结果。** 对给定的 $(d,\varepsilon,\delta)$，J2 给出精确判据。能保证判对时，三次足够且两次不够。不能保证时，即使读完整个允许区间，并要求实际时刻随名义时刻严格递增，也能构造相同的记录。只含时刻偏差时，临界误差为
$$
\varepsilon_*(d,0)=(0.003841285545\ldots+o(1))d^4 .
\tag{J1}
$$
末位小数是近似值，J5 给出解析定义。联合幅度误差的首项见 J6。四次方来自两个因素。两条曲线在消去增益和未知参数后只差三阶，而读数起初正比于 $t$，绝对时间偏差造成的相对幅度偏差约为 $\varepsilon/t$。

## J2　固定窗口的精确判据

记 $b=a_+^2=1/a_-^2$，$H(t)=\ln(t/w(t))=\ln t+\ln(b+1/b)$，沿用 I1 的 $f_{k,\sigma}(t;p)=-\sigma\ln(y_k(t;\sigma p)/t)$。无增益的原始对数为
$$
\mathcal L_{k,\sigma}(t;p)=H(t)-\sigma f_{k,\sigma}(t;p).
$$
由 I2，$0\le f'\le1.4t$，且 $(\ln(b+1/b))'\ge0$，所以 $\mathcal L'>0$。令 $\ell=\ln[(1+\delta)/(1-\delta)]$。

**全区间判据。** 对任意一对参数，写两支原始对数为 $\mathcal L_1,\mathcal L_2$。令
$$
\Gamma_d(\varepsilon)=
\min_{\text{两支各取一组允许参数}}
\left\{
\sup_t [\mathcal L_1(t-\varepsilon)-\mathcal L_2(t+\varepsilon)]
+\sup_t [\mathcal L_2(t-\varepsilon)-\mathcal L_1(t+\varepsilon)]
\right\}.
\tag{J2}
$$
能保证判对当且仅当 $\Gamma_d(\varepsilon)>2\ell$。下面给出将这个优化缩成三次读数的办法。

对固定名义时刻，两支可能的对数读数分别是闭区间，端点由实际时刻取 $t\pm\varepsilon$ 和幅度因子取 $1\pm\delta$ 给出，再各加一个未知增益对数。所有时刻都能相交，当且仅当同一个对数增益差能同时满足全部上下界。消去这个差，恰为 (J2) 大括号内的和至多 $2\ell$。当 $\varepsilon>0$ 时，两个方括号中的函数在 $t\downarrow\varepsilon$ 一致趋向负无穷，故可限制在紧集上，最小值取到。$\varepsilon=0$ 时差可延拓到 $0$，直接用 I2。

相交时，取交集两端点的中点作共同的对数记录。各原始区间的端点都随 $t$ 严格递增，所以该中点也严格递增。对每一支，把中点投影到该支含增益、尚未加入幅度偏差的对数区间，即在区间两端间截取，随后减去该支的增益对数，用原始对数的反函数求出 $v$。截取操作只用了严格递增函数的最大、最小值，得到的 $v(t)$ 连续且严格递增。剩余的对数偏差在 $[\ln(1-\delta),\ln(1+\delta)]$ 内。故即便强制保持读数次序，反馈、抽签或连续读取也无法保证无误。

$\Gamma_d$ 随 $\varepsilon$ 连续且严格下降。正误差时连续性来自上述局部一致的紧集限制。趋向零时，一方面误差增大只会降低上确界，另一方面任取有限个固定的内部时刻，都可传到极限。对趋近零的最优参数取收敛子列，再取全部内部时刻的上确界，便得反向不等式。严格性来自 $\mathcal L'\ge1/d-1.4d>0$ 及名义时刻集合随误差收缩。故当 $2\ell<\Gamma_d(0)=V_-$ 时，临界点是 $\Gamma_d(\varepsilon)=2\ell$ 的唯一根。若幅度误差已使零时刻偏差也不可分，约定临界值为零。

**三点算法。** $\varepsilon=0$ 按 [I4](../lasting-record/noise.md) 处理。若 $\varepsilon\ge0.0045D^4$，即便幅度准确也无法保证判别，证明见 J5。其余情形令 $\Delta H=H(t+\varepsilon)-H(t-\varepsilon)$。对同号的两支，以 $m,p$ 分别记收缩、膨胀支上的参数绝对值。定义
$$
\begin{aligned}
L_\sigma(t;m,p)&=f_{-,\sigma}(t+\sigma\varepsilon;m)
-f_{+,\sigma}(t-\sigma\varepsilon;p)-\Delta H,\\
U_\sigma(t;m,p)&=f_{-,\sigma}(t-\sigma\varepsilon;m)
-f_{+,\sigma}(t+\sigma\varepsilon;p)+\Delta H .
\end{aligned}
$$
这是一对原始对数之差乘 $-\sigma$ 后的下界和上界。故 (J2) 中该对参数的目标为 $\sup L_\sigma-\inf U_\sigma$。

取负号 $\sigma=-1$ 和 $p=p_0=1/2$。求 $m\in(1/2,0.63)$ 使
$$
\min_{\varepsilon<t\le0.37D}U_-(t;m,p_0)=U_-(D;m,p_0).
$$
取左侧任一最小点 $X$，再取整个名义区间上 $L_-(t;m,p_0)$ 的任一最大点 $Y$。则
$$
\boxed{\Gamma_d(\varepsilon)=L_-(Y;m,p_0)-U_-(D;m,p_0)=:M.}
\tag{J3}
$$
若 $M>2\ell$，依次在 $X,Y,D$ 读三次，检验哪一支的参数与增益能配出全部读数。J3–J4 将证明这些点存在、相隔超过 $2\varepsilon$，且 (J3) 成立。若 $M\le2\ell$，上面的连续构造适用。两次不能保证判对，因为零偏差也在允许范围里，直接引用 [G3](../lasting-record/field-test.md)。

## J3　为什么早读一次，晚读两次

以下假定 $0<\varepsilon\le0.0045D^4$。写
$$
g_\sigma(t)=f_{-,\sigma}(t;m)-f_{+,\sigma}(t;p_0),\quad
C=\sqrt2(m+p_0)/2,\quad
\eta=\varepsilon/D,\qquad \rho=2\varepsilon/(CD^4).
$$
于是 $\eta<2\cdot10^{-7}$，$\rho<0.0128$。以下 $x=t/D$，导数标明所用变量。

**选取参数。** I4 第一步推导 $Q'$ 的界时，关于参数只用到 $1/2\le m\le0.63$。因此对任一这样的 $m$ 都有
$$
Q(t)=e^{F_-(t)}g_-'(t)/t,\quad
F_-=f_{-,-}(t;m)+f_{+,-}(t;p_0),\qquad
0.983C\le-Q'\le1.018C .
$$
对任意 $s\in[0.65,0.79]$，存在唯一的 $m$ 使 $g_-'(sD)=0$。事实上 $Q(0)=(m-p_0)/3$，在 $m=1/2$ 和 $0.63$ 两端，$Q(sD)$ 一负一正。I2 给出 $g_-'(sD)$ 对 $m$ 严格递增，因此 $m$ 连续依赖 $s$。记 $G(x)=g_-(Dx)/(CD^3)$，则
$$
G'(x)=x(s-x)q(x),\quad 0.98\le q\le1.02,\qquad
-1.023\le (G'(x)/x)'\le-0.977 .
\tag{J4}
$$
最后一界来自 $G'(x)/x=e^{-F_-(Dx)}Q(Dx)/(CD)$，$F_-'\le2.8D$，$e^{F_-}\le1.002$。

**时刻偏差的修正。** 用 $U,L$ 表示负号配对的上下界分别除以 $CD^3$，自变量改为 $x$。则 $U=G+u$，$L=G-l$。$u,l$ 都可以写为
$$
\frac{\ln[(x+\eta)/(x-\eta)]}{CD^3}+R(x),\qquad
0\le R\le0.01\rho,\quad |R'|\le0.013\rho .
\tag{J5}
$$
在 $x\ge0.55$ 时还有 $|R''|\le0.025\rho$。证明如下。记 $n=b+1/b$，有 $(\ln n)''=2n+8/n$，$0\le(\ln n)''\le8.1$，$|(\ln n)'''|\le1.1$，由 $b'=2b\sqrt n$ 直接求导可得。对 $h=f'$，I4 的方程给 $0\le h\le1.4t$，$|h'|\le5$，$|h''|\le14/t$。余项是 $\ln n$ 在整个偏差区间的增量，加上两条 $f$ 在前后各半区间的增量，都非负。按 $x$ 微分时，每阶再乘 $D$。相应界分别是 $\rho D(8.1+1.4)d$、$\rho D^2(8.1+5)$、$\rho D^3(1.1+14/(0.549D))$。首项的导数为 $-\rho/(x^2-\eta^2)$，故 $u,l$ 都严格下降。

**两个最小点。** 在 $[0.37,0.55]$ 上，$U'>0$。用 (J4)–(J5)，只需比较 $0.98 x^3(0.65-x)$ 与 $0.0128\,[1/(1-(\eta/x)^2)+0.013x^2]$，前者的最小值在区间端点。在 $[0.55,1]$ 上，$U''<0$。因为
$$
G''\le1.02(0.79-0.55)-0.977\cdot0.55,\qquad
u''\le\rho\left(\frac{2x}{(x^2-\eta^2)^2}+0.025\right)<0.16 .
$$
所以全局最小值只能在 $x<0.37$ 或 $x=1$ 处。早段的最小值取到，因为 $U$ 在 $\eta$ 处向正无穷发散。

当 $s=0.65$，$G(1)<0$，而早段 $G>0$，$u$ 也比端点大。当 $s=0.79$，$U(0.28)<U(1)$。这两个比较可直接用
$$
\left|G(v)-G(u_0)-\int_{u_0}^v x(s-x)\,dx\right|
\le0.02\int_0^1 x|s-x|\,dx<0.0022
$$
验证，其中 $0\le u_0<v\le1$。后一个比较还用了 $u(0.28)-u(1)\le\rho(1/0.28-1+0.011)$，由 (J5) 和 $z\le\operatorname{artanh}z\le z/(1-z^2)$ 得。连续性给出内点 $s$ 使两个最小值相等。回到未缩放的 $U_-$，每个早段点与端点之差都随 $m$ 严格下降，因为 I2 的 $\partial_m f_{-,-}$ 对时间严格上升，故所求 $m$ 唯一。

**中间最大点。** $L$ 在 $x\le s$ 处递增，在 $x\ge0.82$ 处递减。后一结论用 $0.98x^3(x-0.79)>0.0128[1/(1-(\eta/x)^2)+0.013x^2]$。在其最大点处用 $L'=0$，得
$$
0<r=X/D<0.37,\qquad
0.65<s<y=Y/D<0.82,\qquad y-s<0.05 .
\tag{J6}
$$
最后一界来自 $0.0128(1.000001+0.013)/(0.98\cdot0.65^3)<0.05$。因此三次读取的误差区间彼此分离。

## J4　为什么同一组三点覆盖全部参数

参考配对是 J3 选出的负号 $(m,p_0)$。它在三点和整段上的目标都是 $M$。只须证明任何其他配对在三点上的目标至少为 $M$。

**先消去未知的两个参数。** 固定同一符号 $\sigma$，把参数改成任意 $(\widetilde m,\widetilde p)$。取 $P_-(t)$ 为 $\partial_p f_{-,\sigma}$ 在 $m$ 到 $\widetilde m$ 之间的平均值，$P_+(t)$ 为膨胀支导数在 $p_0$ 到 $\widetilde p$ 之间的平均值。区间退化时取原导数。令
$$
\theta_-=\frac{P_-(Y+\sigma\varepsilon)-P_-(X-\sigma\varepsilon)}
{P_-(D-\sigma\varepsilon)-P_-(X-\sigma\varepsilon)},\qquad
\theta_+=\frac{P_+(Y-\sigma\varepsilon)-P_+(X+\sigma\varepsilon)}
{P_+(D+\sigma\varepsilon)-P_+(X+\sigma\varepsilon)} .
$$
有
$$
0<\theta_+<\alpha=\frac{y^2-r^2}{1-r^2}<\theta_-<0.70 .
\tag{J7}
$$
为验证，写 $A_k(t)=P_k'(t)/t$。I2 的对数导数估计给出 $1.4\le k\,(\ln A_k)'\le3.1$，其中 $k$ 取 $\pm1$。下界可用 $2\sqrt2(3/4)(0.89/1.12)-5.6d$，上界用 $2\sqrt{b+1/b}+5.6d$。对参数取平均仍保持这些不等式。故每个 $A_k$ 在窗口内的最小值与最大值之比至少 $1-3.1d\ge0.907$。

暂时去掉 $\theta_\pm$ 里的时刻偏移。记 $a,c$ 为 $A_k$ 在 $[X,Y]$ 和 $[Y,D]$ 上按 $t\,dt$ 取的均值，则比值为 $\alpha a/(\alpha a+(1-\alpha)c)$。两段的平均时刻之差至少为 $(D^2-X^2)/(4D)$，因为 $t^2$ 在各段均匀，且 $t_2-t_1\ge(t_2^2-t_1^2)/(2D)$。所以
$$
|a-c|\ge1.4\,\min A_k\,(D^2-X^2)/(4D).
$$
由 $0.285<\alpha\le0.82^2$，未偏移的两个比值分别位于 $\alpha$ 两侧，距它都超过 $0.05D$，且至多 $\alpha/[\alpha+0.907(1-\alpha)]<0.695$。恢复偏移时，分子和分母各自至多改变 $2\varepsilon d\max A_k$，原分母至少为 $(D^2-X^2)\min A_k/2$。新比值仍在 $(0,1)$，故比值变化至多 $11\varepsilon/D<0.0001D$。这就证明了 (J7)。

令 $\theta=\theta_-$，考察
$$
\mathcal B_\sigma=L_\sigma(Y)-(1-\theta)U_\sigma(X)-\theta U_\sigma(D).
$$
它不超过三点的目标。把参数从 $(m,p_0)$ 改为 $(\widetilde m,\widetilde p)$ 时，$\widetilde m-m$ 的系数恰为零，$\widetilde p-p_0$ 的系数为
$$
(\theta_--\theta_+)[P_+(D+\sigma\varepsilon)-P_+(X+\sigma\varepsilon)]>0 .
$$
因此只需在 $(m,p_0)$ 比较两个符号。负号给出 $\mathcal B_-=M$，与 $\theta$ 无关。

**再比较两个符号。** 仍固定相同的 $(m,p_0)$，记 $j=g_+-g_-$。由 $f$ 的单调性，$L_+(Y)-L_-(Y)\ge j(Y)$，且 $U_+(t)-U_-(t)\le j(t)$。所以只需验证
$$
j(Y)>(1-\theta)j(X)+\theta j(D),\qquad 0\le\theta\le0.70 .
\tag{J8}
$$
用 [I4 第二步](../lasting-record/noise.md) 的积分核。这里两个符号用同一个 $m$，方程中参数差那一项为零，故 $j=J$。该处的导数零点改为 $sD$，两项参数之和皆为 $m+p_0$。令 $C_1=2(m+p_0)/3$，得到
$$
\frac{j(zD)}{CC_1D^5}
=\int_0^z x^3(1-x/z)(s-x)\omega(z,x)\,dx,\qquad
0.96\le\omega\le1.04 .
$$
记左侧为 $j_0(z)$。用 (J6)，
$$
\begin{aligned}
j_0(r)&\le1.04(0.79\cdot0.37^4/20-0.37^5/30)<0.00054,\\
j_0(y)&\ge0.96s^5/60-1.04\cdot0.82^2(0.05)^3/6
>0.96s^5/60-0.00002,\\
j_0(1)&\le s/20-1/30+0.00045 .
\end{aligned}
$$
第二行对 $x\le s$ 放小核至 $1-x/s$，负项按 $x^3/y\le y^2$ 积分。第三行的余项至多 $0.04\int_0^1x^3(1-x)|s-x|\,dx$。归一化权重 $20x^3(1-x)$ 的均值为 $2/3$，方差为 $2/63$，用均方根界即可。中间一行的下界超过 $0.00054$，也超过
$$
0.30\cdot0.00054+0.70(s/20-1/30+0.00045).
$$
后一差值在 $[0.65,0.79]$ 递减且右端为正，所以 (J8) 成立。

**异号更易分开。** 由 I2 的 $D_k'(t)\ge0.89t/3$，异号时两条曲线在 $Y,D$ 之间的原始对数差改变量，取绝对值后至少为 $0.89(D^2-Y^2)/6$。把每个名义时刻换成偏差区间内的任一实际时刻，单条对数的改变量至多 $2\varepsilon/D$，因为时刻至少为 $0.649D$，且 $|\mathcal L'|\le1/t+9.5t$。故异号配对的三点目标至少为 $0.89(1-0.82^2)D^2/6-8\varepsilon/D>0.04D^2$。参考配对的 $M$ 至多 $CD^3\max G\le CD^3\cdot1.02s^3/6<0.07D^3$，这里用到 $U(r)>0$。至此 (J3) 得证。

## J5　纯时刻误差的常数和有限窗口的外界

给定 $0<x<y<1$，记
$$
\lambda=\frac{1-y^2}{1-x^2},\qquad
A_{xy}=\lambda x^3+1-\lambda-y^3,\qquad
W_{xy}=\lambda/x+1/y+1-\lambda .
$$
$A_{xy}>0$，因为 $u^{3/2}$ 严格凸。下面求
$$
P=\sup_{0<x<y<1} A_{xy}/W_{xy}.
$$
取
$$
z=\sqrt{4-\sqrt{15}},\quad
u=\frac{4(1+z+z^2)}{3(1+z)},\quad
v=\frac{4z^2}{1+z},\quad c=3-2u .
$$
令 $b_0$ 为 $1-u b_0+v b_0^3-c b_0^4=0$ 在 $(0.79,0.80)$ 内的根。左端在该区间严格下降，两端异号。考察
$$
q(t)=t^4-u b_0 t^3+v b_0^3 t .
$$
它的导数在 $zb_0,b_0$ 为零，第三个根为负。由 $z^4-8z^2+1=0$ 可验
$$
q(zb_0)=-q(b_0)=q(1)=c b_0^4 .
$$
故 $|q|\le c b_0^4$ 在 $[0,1]$ 成立。把 $q(t)/t$ 在 $x,y,1$ 三点按 $\lambda,-1,1-\lambda$ 加权，常数项和二次项都消掉，得到 $A_{xy}\le c b_0^4 W_{xy}$，在 $x=zb_0,y=b_0$ 取等。因此
$$
P=c b_0^4\simeq0.03259438869225,\qquad
(x,y)\simeq(0.2816046762,0.7901499712).
\tag{J9}
$$

这也解释了 J2 为什么可以止步于 $\varepsilon=0.0045D^4$。由 (J4)，$G(x)+1.023x^3/3$ 作为 $x^2$ 的函数是凸的。对参考配对选出的 $r,y$，利用两处相同的最小值、凸性和 (J5) 中 $u,l\ge\rho/x$，
$$
\frac M{CD^3}=L(y)-\lambda U(r)-(1-\lambda)U(1)
\le1.023 A_{ry}/3-\rho W_{ry},\qquad
\lambda=(1-y^2)/(1-r^2).
$$
当 $\varepsilon=0.0045D^4$ 时，$C<0.8$，$\rho=0.009/C>1.023P/3$，于是 $M<0$。对固定 $d$，$\varepsilon/(d-\varepsilon)^4$ 严格递增，更大的误差由 (J2) 的单调性涵盖。

## J6　两种误差如何共同消耗精度

令 $K=\sqrt2/6$。若 $\delta(d)/d^3\to a\ge0$，则
$$
\boxed{\displaystyle
\lim_{d\downarrow0}\frac{\varepsilon_*(d,\delta(d))}{d^4}
= E_*(a)=\sup_{0<x<y<1}
\frac{(K A_{xy}-4a)_+}{2 W_{xy}} .}
\tag{J10}
$$
其中 $(z)_+=\max(z,0)$。当 $a=0$ 时，$E_*(0)=KP/2$，即 (J1)。当 $a\ge K/27=\sqrt2/162$，右侧为零，因为 $\sup A_{xy}=4/27$。这可由 $\lambda x^3+1-\lambda\le y^2$，再取 $x\downarrow0,y=2/3$ 得到，与 I3 一致。等于首项系数时，仍要用 J2 判断具体窗口。

**证明。** 固定 $0<E<0.0045$，令 $\varepsilon=Ed^4$。当 $d$ 充分小时可用 J3。$Q(sD)=0$ 和 (J4) 前的界给 $m-p_0=O(d)$，所以 $C\to\sqrt2/2$。由 I4 的 $Q'$ 积分式，$-Q'/C\to1$ 一致成立。具体地，$b\to1$，$F_-\to0$，$F_-'\to0$，且 $-(m/b-p_0 b)'/[2\sqrt2(m+p_0)]\to1$。因此 $(G'/x)'\to-1$ 一致成立。像 J5 那样用凸性，可把该处的 $1.023$ 换成 $1+o(1)$。由 $D/d\to1$ 及 $u,l\ge\rho/x$，
$$
\limsup_{d\downarrow0}\Gamma_d(Ed^4)/d^3
\le \sup_{0<x<y<1} [K A_{xy}-2E W_{xy}] .
$$
这里幅度项的系数 $A_{xy}$ 一致有界，时刻项的系数在除以 $d^3$ 后是 $2Ed/D\ge2E$，故无需假定 $r$ 离零有统一距离。

反过来，任选固定的 $0<x<y<1$。参考配对有 $M/(CD^3)\ge L(y)-\lambda U(x)-(1-\lambda)U(1)$。由 (J5)，在这三个固定点 $u,l=\rho/x+o(1)$，其中 $x$ 逐点换成对应自变量。由 $(G'/x)'\to-1$，$G(x)=s x^2/2-x^3/3+o(1)$，二次项在加权和中消去。于是下极限至少为 $K A_{xy}-2E W_{xy}$。再取上确界就证明了极限存在。$E=0$ 时可直接引用 I3。

最后，$2\ell/d^3\to4a$。若 $E<E_*(a)$，有一组三点留出严格正间隔。若 $E>E_*(a)$，由 $W_{xy}\ge2$ 得统一严格负间隔。结合 J2 单调性及 J5 外界，即得 (J10)。对纯时刻误差，任取严格低于首项门槛的固定系数，按 (J9) 的两个比例及末端 $D$ 采样，充分小窗口内也能保证无误。要看这一点，假如三点仍能配出相同读数，消去增益后，两点的差给 $\mu_+-\mu_-=O(d)$，因为 G4 的首项为 $-\mu t^2/6$，这三个固定点上的时刻误差只贡献 $O(d^3)$。故符号相同，$|\mu_++\mu_-|\ge1$。再按 $\lambda,-1,1-\lambda$ 加权，G4 的三次项绝对值至少为 $K A_{xy}D^3$，时刻误差至多 $2E W_{xy}d^3+o(d^3)$，矛盾。联合幅度误差时再加 $4ad^3+o(d^3)$ 即可。

例如，直接解有限窗口方程得到以下近似值。表中的采样点比例是在临界处求出的。实际要保证判对，误差须严格低于临界值，再按 J2 选点。

| 窗口 $d$ | 幅度误差上界 $\delta$ | $X/D$ | $Y/D$ | 临界绝对时刻误差 $\varepsilon_*$ |
|---:|---:|---:|---:|---:|
| 0.03 | 0 | 0.28124 | 0.78972 | $3.259\times10^{-9}$ |
| 0.03 | $1.08\times10^{-7}$ | 0.21179 | 0.74167 | $1.477\times10^{-9}$ |
| 0.01 | 0 | 0.28156 | 0.79010 | $3.903\times10^{-11}$ |

[核查脚本](jitter.py)分别验证常数不等式、四次多项式的交错值和一组由原方程算出的有限窗口临界值。数值例只作对照，精确判据由以上证明给出。
