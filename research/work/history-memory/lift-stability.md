# D　接收物质稍有偏差，整套运动还能持续吗

## D1　要把哪个特殊假设撤掉

**重返 FE46–53、FE56–59 和 C5。** C5 令竖直速度恰为零。现在允许它初始非零，信号场受它的反作用，引力也按实际状态重新计算。结论包括初值的一个相对开集。最后两节另给一种小尺度势，能在无限多轮后继续逼近指定的记录过程。

用 C 章的 $v=q'$、$\sigma=z'-A_i v_i$、$E_{qz}$。撇号表示共动固有时 $s$ 的导数。$\theta$ 是 $q$ 在值域平面里的连续转角，方程里的 $F(\theta,z)$ 对 $\theta$ 有 $2\pi$ 周期，光滑且各阶导数和自身有界。重列上一版用到的量
$$
 \begin{aligned}
 r&=|q|-1>0,\quad K=-dx/dr,\quad w=e^{-x},\quad
 \Phi_x=b,\quad \delta=\theta-\Phi(x),\quad d=-\delta/b,\\
 U&=w(b^2/4+1-\cos\delta),\qquad G=\nabla U .
 \end{aligned}
$$
先允许两种径向标度。一种为 $x=1/r,\ b=1/x,\ \Phi=\log x$。另一种取 FE58–59，其中 $x_*\ge1$，权重写为 $W(s)=D(\log s)$，这里的 $D$ 是函数。若 $\int_{x_*}^\infty dx/D(x)=\infty$，取
$$
 J(x)=1+\int_{x_*}^x\frac{dt}{D(t)},\quad
 \Phi=\log J,\quad b=1/(DJ),\qquad r(x)=\int_x^\infty b(t)t^{-2}\,dt .
$$
后一种由 $D$ 不减，有
$$
 D(x)J(x)=D(x)+\int_{x_*}^x \frac{D(x)}{D(t)}dt\ge 1+x-x_* .
$$
故 $b(x)\le(1+x-x_*)^{-1}$。又因 $1\le J(x)\le1+x-x_*\le x$，有 $\Phi(x)\le\log x$。两种都有 $0<b\le1,\ b\to0,\ b_x/b\to0,\ \Phi\to\infty,\ \Phi\le\log x,\ r\le1/x$。$1/b$ 和 $K$ 连同其各阶导数至多次指数增长，$K^2 b^2\to\infty$。这正是下面用到的标度条件，D7 还会检验第三种。

## D2　控制随转动收紧的误差界

取 C4 的 $0<h\le H\le M$，适用于 $s\ge S>0$。依 FE48，引入只作估计用的 $y'=1-3Hy$，在 $S$ 时取值于 $[1/(3M),1/(3h)]$，之后不会离开。令 $R=v+yG$。由 C2、C6，有常数 $C$ 使
$$
 \begin{aligned}
 (|\sigma|)'&\le(-3H+C|v|)|\sigma|,\\
 R'&=-3HR+y\nabla^2 U\,v+B,\qquad
 |B|\le C|\sigma|(|v|+|\sigma|).
 \end{aligned}
$$
在 $\sigma=0$ 处用右上导数。若采用 C9 的物质标识，令 $T_u=\sum_i J_i^2/a^6$，则上式第一行右侧多 $CT_u$，第二行的 $R'$ 右侧还要加 $\mathcal A^T S_u$，其模至多 $CT_u$。不采用标识时取 $T_u=K_u=0$。先在以下范围内作估计
$$
 0<r<r_0,\qquad 1/8\le d\le1/2,\qquad
 |R|\le w^{3/2},\quad |\sigma|\le w^{3/2},\quad T_u\le w^2.
$$
由 D1 和 FE47，$|G|+\|\nabla^2U\|\le e^{-x+o(x)}$，故 $|v|\le e^{-x+o(x)}$，$|x'|\le K|v|\le e^{-x+o(x)}$。在 $|\sigma|=w^{3/2}$ 上，$|\sigma|/w^{3/2}$ 的对数导数不超过 $-3h+C|v|+3x'/2+C\sqrt{w}$。在 $|R|=w^{3/2}$ 上，$|R|/w^{3/2}$ 的对数导数不超过
$$
 -3h+3x'/2+e^{-x/2+o(x)} .
$$
后一式中 $|B|/w^{3/2}\le C(|v|+|\sigma|)$ 也已计入。若 $T_u>0$，$T_u/w^2$ 的对数导数是 $-6H+2x'$。取 $r_0$ 足够小，三条边界均严格向内，且对所有 $z$ 一致。

## D3　无穷转动的初态不必有零竖直速度

由 $v=-yG+R$，FE49、FE59 的径向与角向计算仍给
$$
 \begin{aligned}
 x'&=ywK^2 b^2\,[g(d)+o(1)],\quad g(d)=1/4+d^2/2-d,\\
 \theta'&=ywb[d+o(1)],\qquad d'=(1-d b_x/b)x'-\theta'/b .
 \end{aligned}
$$
误差在 D2 的区域上一致。$K^2b^2\to\infty$，$g(1/8)>0$，$g(1/2)<0$，故两个角边界严格向内，且有常数 $c_0>0$ 使 $\theta'\ge c_0 w b$。若初始 $E_{qz}+K_u$ 小于外缘 $w b^2/4$ 的值，C3 的耗散式排除越过外缘。内缘仍由 FE49 的无限角论证排除。于是 D2 的范围向未来不变。

为把这些估计接到反弹截面，按 FE50 固定 $A,\mu$，给新增物质留正的能量余量。取 $y(0)=1/(3M)$，取充分小的固定 $S>0$，令 $h=\ell\tanh(\ell S)$ 如 FE41，使 $1/(3M)+S<1/(3h)$。在 $[0,S]$ 上 $1/(3M)\le y\le1/(3M)+S$。设 $x_0=x(0)$ 充分大，$d(0)$ 取在角区间内的固定小闭区间，$z(0)$ 任意，取
$$
 |R(0)|,\ |\sigma(0)|< e^{-3x_0/2}/4,\qquad T_u(0)< e^{-2x_0}/4 .
$$
由 $z'(0)=A_i v_i(0)+\sigma(0)$ 和 C9 的 $u_i'(0)=J_i/(A^3 f_i^2)$（若有）选实际初速度，原场的 $p$ 按约束调整。只要 D2 的界及 $|x-x_0|\le1$ 成立，便有 $|x'|+|d'|\le e^{-x_0+o(x_0)}$，$T_u\le T_u(0)$，$|\sigma|\le|\sigma(0)|\exp(o(1))+O(e^{-2x_0})$，$|R|\le|R(0)|+S e^{-2x_0+o(x_0)}$。这里仅用了 $H\ge0$。故 $w^{3/2}/e^{-3x_0/2}=1+o(1)$，这些界在有限窗上无首次出界点。$\theta'\ge c_0wb$ 经调小常数也适用于该窗。开集可取上述条件的严格内部，甚至可去掉 $\sigma(0)=0$ 那一层。初值容差会随 $x_0$ 增大而缩小，没有统一制备精度的承诺。

## D4　反作用改变了哪一项晚期量

D3 的角速度为正。若 $x$ 有界，$\theta=\Phi(x)-db$ 有界，角速度又有严格正下界，矛盾。故 $x$ 沿子列无界，$\theta$ 单调趋于无穷，反过来 $x\to\infty$。由 FE51 的角边界论证，$d\to d_*=1-1/\sqrt2$。实际 $E_{qz}+K_u\to0$，故原五场的衰减界 FE43 与引力约束给 $H\to L=\sqrt{\Lambda/3}$，$y\to1/(3L)$。

FE52 的反函数改记为 $\xi=\Phi^{-1}(\theta)$。$x-\xi=d_*+o(1)$，于是 $(e^\xi)'=e^\xi\theta'/b(\xi)\to d_* e^{-d_*}/(3L)$。由 $|\sigma|^2\le w^3$，$K_u\le Cw^2=o(w b^2)$，
$$
 x=\log s+\log(d_*/(3L))+o(1),\qquad
 \theta'\sim b(\log s)/s,\qquad E_{qz}+K_u\sim3L\, b(\log s)^2/s .
$$
因此即使有真实的竖直扰动，这三项的首项系数仍然保留。$z$ 是否有界、能记住什么，由后面的具体 $F$ 决定。由 D1，$\theta'=O(1/(s\log s))$。$|z'|\le\|\mathcal A\||v|+|\sigma|\to0$，故在任何预先固定的固有时窗内，它的变化也趋零。

## D5　原来的预算判据还能否使用

**重返 FE54–60。** 对发散侧的权重用 D1 第二种标度。$\int_{x_*}^\infty D b^2\,dx=1$，由 D4 和 FE54，回信区域的物质能量加权积分仍有限。$q$ 却作无限圈。整个三球面上的物质能量仍无一致上界。第一种标度在 $W=1$ 时同样给出反例。

反过来，若 $\int^\infty ds/(sW(s))<\infty$ 且局部加权积分有限，设 $Q$ 收集沿共动线的全部场值。由 $\mathcal A$、$1/f_i$ 有界和 C3、C9，
$$
 |Q'|^2\le C_1(P^2+\zeta'^2+|v|^2+|\sigma|^2+2K_u)
 \le C_1(-E')/(3h) .
$$
因此直接引用 FE57 就得 $\int_S^\infty|Q'|ds<\infty$。全空间物质能量一致有界时也可照用 FE55，路程上界只多一个固定因子。正动能的交叉项没有绕过收敛方向。这里约束的是实际场运动，未给记录的可提取功或每次擦写的热量下界。

## D6　每圈误差可和，何时可以开始读写

$\theta$ 严格递增，故能在同一条物理解上换元。记 $\theta_0=\theta(0)$。由 C2、D2–3，
$$
 \frac{dz}{d\theta}=(1+r)F(\theta,z)+\eta,\quad
 \eta=\frac{\sigma}{\theta'},\qquad
 |\eta|\le \frac{\sqrt w}{c_0 b}\le C_2\exp(-e^\theta/3).
$$
最后一步用 $1/b=e^{o(x)}$ 与 $\theta\le\log x$。还有 $\int_{\theta_0}^\infty|\eta|d\theta=\int_0^\infty|\sigma|ds$。两种标度均有 $r\le e^{-\theta}$。因此相对理想方程 $dZ/d\theta=F(\theta,Z)$，实际方程多出的项 $f=r F+\eta$ 满足 $|f|\le C_3 e^{-\theta}$。在 $\theta_0+2\pi n$ 开始的第 $n$ 圈，用该圈实际初值重启理想比较，圈内最大偏差不超过
$$
 C_3 e^{2\pi K_F}e^{-\theta_0-2\pi n},
 \qquad K_F=\sup\|D_zF\|.
$$
这是对差值的积分不等式使用 Gronwall 估计。总和有限，选择充分大的 $\theta_0$ 可小于任意正余量。若要固定起始角模 $2\pi$，固定内部 $d(0)$ 后，$\Phi(x_0)-d(0)b(x_0)$ 终将严格递增至无穷，因其导数为 $b-d(0)b_x$。所以可以选在任一指定角区内，仍有开集。

这个比较在纸上逐圈取实际初值，不会给物质每圈复位。若理想映射会把小误差逐圈放大，上界不能直接用来保证从同一起点出发的两条历史永久相近。

## D7　另一种径向标度可压过任意固定放大率

固定原来的 $b,\Phi$，**换用另一套势函数**，按下式反解 $x(r)$
$$
 r(x)=\int_x^\infty b(t)e^{-\sqrt t}t^{-2}\,dt,\qquad
 K=x^2 e^{\sqrt x}/b(x).
$$
$K$ 及其各阶导数仍至多次指数增长，$K^2 b^2\to\infty$。任一固定阶径向微分由反复作用 $-K\partial_x$ 得到，FE58 的光滑延拓证明仍成立。D1–5 用到的全部条件保留，因而预算和转角首项不变。新的代价是同一段转动所跨的径向尺度更细。

现在 $r\le e^{-\sqrt x}/x$。由 D6，可取独立于 $z(0)$ 的常数 $C_4$ 使
$$
 |f(\theta)|\le C_4\exp(-e^{\theta/2}).
$$
任意固定的 $K_F$ 都被这一衰减率压过。这一改动是对势函数的选择，随后不再逐圈改变。

## D8　一条完整的理想过程能跟到多远

写 $\mathcal P_{\alpha,\beta}$ 为理想方程从角度 $\beta$ 到角度 $\alpha$ 的流。全局有界性和 Lipschitz 条件给出正逆流，导数范数不超过 $e^{K_F|\alpha-\beta|}$。固定 $\theta\ge\theta_0$，把物理解的 $z(T)$ 通过理想方程逆推至 $\theta$。链式法则给
$$
 \frac{d}{dT}\mathcal P_{\theta,T}(z(T))=
 D_z\mathcal P_{\theta,T}(z(T))\, f(T),\qquad T\ge\theta .
$$
这里 $T$ 也是角度。D7 给出绝对可积上界。令 $Z(\theta)$ 为该逆推值在 $T\to\infty$ 时的极限。由流的合成律，$Z$ 是同一条完整的理想过程，且
$$
 |Z(\theta)-z(\theta)|
 \le C_4\int_\theta^\infty e^{K_F(t-\theta)-e^{t/2}}dt
 \le \frac{C_4\exp(-e^{\theta/2})}{e^{\theta/2}/2-K_F}
 =:\varepsilon(\theta).
$$
取 $\theta_0$ 使分母为正。第二个不等式用 $e^{t/2}\ge e^{\theta/2}(1+(t-\theta)/2)$。这次上界适用于从开始到任意远的同一条历史，允许理想初值与实际初值相差至多 $\varepsilon(\theta_0)$。

还有一个反向结论。按 D6 先选定足够大的 $\theta_0$，使它模 $2\pi$ 等于理想过程的起始角。固定 D3 的 $q(0),v(0),\sigma(0)$，包括非零的小 $\sigma(0)$。让 $z_0=z(0)$ 遍历 $\mathbb R^n$，按 C 章确定相应的 $z'(0)$。若有 C9 的标识，同时固定足够小的 $J_i$，并按 $z_0$ 调整 $u_i'(0)$ 和 $p$。初始总能量仍由约束固定。得到映射 $\Xi(z_0)=Z(\theta_0)$。每个有限角的到达因 $\theta'>0$ 而连续依赖初值。逆推极限由上式对 $z_0$ 一致收敛，故 $\Xi$ 连续。给定任意目标初值 $a_0$，映射 $z_0\mapsto a_0+z_0-\Xi(z_0)$ 把以 $a_0$ 为心、半径 $\varepsilon(\theta_0)$ 的闭球映到自身。由 [Brouwer 不动点定理，Howard 讲义定理 1](https://people.math.sc.edu/howard/notes/brouwer.pdf#page=1)，存在 $z_0$ 使 $\Xi(z_0)=a_0$。故每个指定的有界理想过程都有一条实物解在上述误差内跟随全程。

这项存在性可能要求精细选择初态。若某一符号序列对理想初值不稳定，不能据此断言该序列在所有邻近实际初态上不变。若不同的双向符号序列由不同的理想起点编码，可以分别对每个起点使用同一套物质规律和相同起始角，只改变相应初始资料。上述跟随结论针对 $\theta\ge\theta_0$，编码的负序号不能据此当成反弹面之前实际写过的记录。把不同目标对应的初态换掉，也没有让同一完整过去产生两种未来。
