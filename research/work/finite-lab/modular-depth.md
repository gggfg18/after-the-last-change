# D　读数离调查区域的边缘有多远

## D1　让同一个标签在稍小的区域里也能读到

**重返 EQ61–EQ65、EQ75–EQ79。** 上一版限制读头的频率或测量的能量转移。这里改问一个空间问题。调查者能收到整座实验室的信号，单靠实验室内圈就能认出启动标签。内圈和外圈之间留多宽，才能排除极高频读头造成的反例？

沿用 EQ61。全域有忠实正规正温 KMS 态 $\omega$，物理时间 $\alpha_s$ 按 $\beta\hbar$ 计。冯诺依曼代数 $M$ 对 $s\ge0$ 满足 $\alpha_s M\subseteq M$。有限组正规正泛函只需满足 $\sum_i\phi_i=\omega|_M$。新增假设为有 $\delta>0$ 和一组读数效应
$$
 A_i\in\alpha_\delta M,\qquad A_i\ge0,\qquad
 \sum_i A_i=I,\qquad \sum_i\phi_i(A_i)=1-\epsilon .
$$
换句话说，把读头沿动力学往回移 $\delta$，仍在允许的区域内。正向等待后，检验可以用大区域的全部资源。记
$$
 T(s)=\tfrac12\sum_i\|\phi_i\circ\alpha_s-\phi_i\|_{M_*},
 \qquad q(s)=\sum_i\phi_i(\alpha_s A_i).
$$
对每个固定 $\delta>0$ 和有界等待范围，下面证明 $T(s)=O(\sqrt\epsilon)$，同一读法的误读 $1-q(s)=O(\epsilon)$。常数与标签数、能量、频带和代数类型无关。允许余量缩小时还有匹配的上下阶。

## D2　为什么半侧模包含定理可以用

**重返 EQ13、EQ61。** 先缩小全域到 $N=\bigvee_{t\in\mathbb R}\alpha_t M$。该代数对双向物理时间不变，热态限制仍为 KMS 态。在 $N$ 的热态 GNS 表示中，$\Omega$ 循环分离，物理时间由 $U_t=\Delta_N^{-it}$ 实现。这里 $\Delta$ 表示相应代数和向量的模算符。

$\Omega$ 对 $M$ 也循环。若 $\xi\perp M\Omega$，任取 $A\in M$，则 $\langle\xi,\Delta_N^{-iz}A\Omega\rangle$ 在 $0<\operatorname{Im}z<1/2$ 解析且连续到实轴，因为 $A\Omega$ 在 $\Delta_N^{1/2}$ 的定义域内。实轴正半边边值为零，沿该段反射后由唯一性处处为零。故 $\xi$ 垂直于全部 $\alpha_t(M)\Omega$。这些代数相互嵌套，并集在 $N$ 中强稠密，遂有 $\xi=0$。分离性从 $N$ 继承。

由 [Araki 与 Zsidó 的定理 2.1，第 7–8 页](https://arxiv.org/pdf/math/0412061#page=7)，存在固定 $\Omega$ 的酉群 $V(y)=e^{iyP}$，$P\ge0$。原文的大、小代数依次对应本篇 $N,M$。该定理没有要求 $\Omega$ 对相对对易代数 $M'\cap N$ 循环。记 $D_u=\Delta_M^{-iu}$，则
$$
 U_s=V(e^{2\pi s}-1)D_s,\qquad
 D_u V(y)D_{-u}=V(e^{2\pi u}y).
$$
又 $M=V(1)NV(-1)$，$V(y)MV(-y)\subseteq M$ 对 $y\ge0$ 成立。特别地
$$
 d=e^{2\pi\delta}-1,\qquad \alpha_\delta M=V(d)MV(-d).
$$
$P$ 是辅助平移的生成元。其正性来自包含定理，物理时间生成元仍可有双向谱。以下定量估计另行证明。

## D3　读错率同时限制两边的模演化

按 EQ13 在 $M$ 上取 $E_i\in M'$，$E_i\ge0$，$\sum_iE_i=I$，$\phi_i(X)=\langle E_i\Omega,X\Omega\rangle$。用直和向量 $a=(A_i\Omega)_i$，$b=(E_i\Omega)_i$，下文算符逐分量作用。两向量范数至多一，$\langle b,a\rangle=1-\epsilon$，故
$$
 \|a-b\|\le\eta=\sqrt{2\epsilon}.
$$
对 $v=a,b$ 都有
$$
 \|(D_u-I)v\|\le 2\sqrt{1+u^2}\,\eta . \tag{D1}
$$
证明时令 $\Delta=\Delta_M$，$J$ 为模共轭。自伴性和对易代数的 Tomita 关系给出 $\Delta^{1/2}a=Ja$，$\Delta^{-1/2}b=Jb$。在谱值 $\lambda>0$ 上把下式左侧第二个向量作为自由变量配方，得到
$$
 \|a_\lambda-b_\lambda\|^2+
 \|\sqrt\lambda\,a_\lambda-b_\lambda/\sqrt\lambda\|^2
 \ge \frac{(\lambda-1)^2}{\lambda+1}\|a_\lambda\|^2.
$$
左侧积分是 $2\|a-b\|^2$。右侧系数等于 $(1+\lambda)\tanh^2(\ln\lambda/2)$。由 $J\Delta J=\Delta^{-1}$ 和 $Ja=\Delta^{1/2}a$，对反演不变的有界函数 $g$ 有 $\int\lambda g(\lambda)\,d\mu_a=\int g(\lambda)\,d\mu_a$，其中 $\mu_a$ 为 $a$ 的谱测度。故
$$
 \int\tanh^2(\ln\lambda/2)\,d\mu_a\le\|a-b\|^2 .
$$
互换 $a,b$ 并将 $\Delta$ 换为 $\Delta^{-1}$ 得到 $b$ 的相同估计。对 $z=|\ln\lambda|/2$，用 $\sinh z\ge z$ 得
$$
 |\sin(uz)|\le\min(1,|u|z)
 \le\sqrt{1+u^2}\frac{z}{\sqrt{1+z^2}}
 \le\sqrt{1+u^2}\tanh z.
$$
积分即得式 D1。

## D4　沿区域边缘移动一小步

令 $F(z)=\langle b,e^{izP}a\rangle$。由 $P\ge0$，此函数在上半平面解析、连续到实轴且模不超过一。对于实数 $y>-d$，每个 $V(y)A_iV(-y)$ 都在 $M$ 中。于是 $F(y)$ 是这组读数的成功概率，落在 $[0,1]$。沿该段反射，得到割平面 $\mathbb C\setminus(-\infty,-d]$ 上模至多一的解析函数。

映射
$$
 z\longmapsto
 \frac{\sqrt{1+z/d}-1}{\sqrt{1+z/d}+1}
$$
把这个域映到单位圆盘，原点不动。对 $1-\operatorname{Re}F$ 用圆盘的正调和函数 Harnack 不等式。其因子 $(1+r)/(1-r)$ 在 $y\ge0$ 对应 $\sqrt{1+y/d}$。因 $F(0)=1-\epsilon$，故
$$
 1-F(y)\le\epsilon\sqrt{1+y/d},\qquad
 \|V(y)a-b\|\le\eta(1+y/d)^{1/4} . \tag{D2}
$$
这里用到了严格正的 $d$。若 $d=0$，原点在割线端点，不能这样使用 Harnack 不等式。

## D5　把长平移换成两段模演化

对 $s>0$ 记
$$
 x=e^{2\pi s}-1,\qquad
 w=\frac1{2\pi}\max(0,\ln(x/d)),\qquad y=\min(x,d).
$$
则 $e^{2\pi w}y=x$。由 D2 节，$U_s=D_w V(y)D_{s-w}$。把 $a$ 先与 $D_{s-w}a$ 比较，再用式 D2，最后比较 $b$ 与 $D_{-w}b$，得到
$$
 \|U_s a-b\|\le K\eta,\qquad
 K=2\sqrt{1+(s-w)^2}+2^{1/4}+2\sqrt{1+w^2}.
$$
由 $q(s)=\langle b,U_sa\rangle$ 及 $2-\|a\|^2-\|b\|^2\le2\epsilon$，再用 EQ62 的 $T(s)\le2\eta+\|U_sa-a\|$，得
$$
 1-q(s)\le(1+K^2)\epsilon,\qquad
 T(s)\le(3+K)\sqrt{2\epsilon}. \tag{D3}
$$
较便于代入的版本是
$$
 T(s)\le\sqrt{2\epsilon}\left(
 7+2^{1/4}+2s+4w\right). \tag{D4}
$$
$s=0$ 时 $T(0)=0$。在 $0<s\le S$ 内取 $S$ 对应的 $w$ 就有统一上界。由 EQ64，固定正余量且误读趋零也强迫读头在热态中的折叠频谱一致紧。

## D6　固定余量时平方根能否再改小

**重返 EQ14。** 取全矩阵代数 $M=N$，能量为 $0,E$，热权 $p,1-p$，$\rho=\operatorname{diag}(p,1-p)$，$p=(1+e^{-E})^{-1}$。用实旋转角 $\theta$ 后的两个基投影 $A_i$ 作读数，令 $\phi_i(X)=\operatorname{Tr}(\sqrt\rho A_i\sqrt\rho X)$。任意正余量都可使用。直接计算交叉误读概率和非对角矩阵元得
$$
 \epsilon=2(\sqrt p-\sqrt{1-p})^2\sin^2\theta\cos^2\theta,
$$
$$
 T(s)=4\sqrt{p(1-p)}|\sin\theta\cos\theta\sin(sE/2)|.
$$
对任意固定 $s>0$ 取 $E=\pi/s$，令 $\theta$ 趋零，比例 $T(s)/\sqrt\epsilon$ 为正常数。故统一的误差阶已经最优。

## D7　要保留固定的等待差别，读头最远能离边缘多远

**重返 EQ66–EQ70。** 固定 $s>0$，目标 $0<\lambda<1$。在所有 D1 模型及可用的 $\delta$ 中取
$$
 C(e)=\inf_{\epsilon\le e,\ T(s)\ge\lambda}
   \max(0,\ln(x/d)).
$$
这里代价越小，准许的余量越大。对任一正整数 $m$ 满足 $1-2^{-m}>\lambda$，有
$$
 \frac{\pi\lambda}{2\sqrt2}
 \le\liminf_{e\downarrow0}\sqrt e\, C(e)
 \le\limsup_{e\downarrow0}\sqrt e\, C(e)
 \le\pi^2\sqrt{m/2}. \tag{D5}
$$
左端直接来自式 D4。证明右端时，沿用 EQ66 的热费米场、EQ68 的分解及占据投影，改在 EQ70 已经对角化协方差的坐标上精确放置波包。写
$$
 u(t)=\ln\frac{e^{2\pi t}-1}{2\pi}\quad(t>0),
 \qquad G(v)=\sqrt2\sin(\pi v)\,1_{[0,1]}(v).
$$
场的半轴坐标为 $t$。取 $u$ 坐标上的单位波包 $g_n(u)=n^{-1/2}G(1+(u-u(s))/n)$，换回 $f_n(t)=\sqrt{u'(t)}g_n(u(t))$。其支撑恰在 $[\delta_n,s]$，
$$
 e^{2\pi\delta_n}-1=xe^{-n}.
$$
读数属于 $\alpha_{\delta_n} M$，还可与平移 $s$ 后的波包正交。由 EQ70 的精确乘子，辅助算符 $D_{\rm f}=\sqrt{C_+(I-C_+)}$ 在该波包上的均值为
$$
 z_n=\int_{\mathbb R}
 \frac{|\widehat G(\xi)|^2}{2\cosh(\pi\xi/n)}\,d\xi.
$$
用 $1-\operatorname{sech}v\le v^2/2$ 和 $\|G'\|^2=\pi^2$ 作支配收敛，得 $n^2(1/2-z_n)\to\pi^4/4$。由 EQ68，单份 $\epsilon_n=1/2-2z_n^2$，所以 $n^2\epsilon_n\to\pi^4/2$。又 $\|(D_{\rm f}-1/2)f_n\|\to0$，由正交性得 $q_n(s)\to1/2$。

用 $m$ 份独立副本读整串，误读为 $1-(1-\epsilon_n)^m$。以整串是否正确作二值检验得 $T(s)\ge(1-\epsilon_n)^m-q_n(s)^m$，下界趋于 $1-2^{-m}$。取 $n=\lceil(1+\gamma)\pi^2\sqrt{m/(2e)}\rceil$，先令 $e\downarrow0$，再令 $\gamma\downarrow0$，即得式 D5。故最大可用余量按 $\exp[-\Theta(e^{-1/2})]$ 缩小。两个系数之间尚有差距。实现上界使用热费米场。

## D8　德西特实验室的两座接收球

**重返 B23–B26、B60–B62、EQ19–EQ20。** 取那里的四维严格德西特静态区、共形无质量标量场和对角耦合有限装置。用 $t=H\tau$，$\tau$ 为中心固有时间，动力学暂写成 $\widetilde\alpha_t$。自由场的热时间单位见 [Bros、Epstein 与 Moschella 的定理 2](https://arxiv.org/pdf/gr-qc/9801099#page=17)，带耦合整机热态用 EQ19–EQ20。此时 $\alpha_s=\widetilde\alpha_{2\pi s}$。

按 B61，$\mathcal M_r$ 收入整台装置和从时刻零起半径为 $r+u$ 的各时刻 $u\ge0$ 的场观测。这里 $r$ 为光学半径，静态面积半径为 $H^{-1}\tanh r$。若耦合支撑半径 $r_0\le r$，$h>0$，则
$$
 \boxed{\widetilde\alpha_h\mathcal M_{r+h}=\mathcal M_r.} \tag{D6}
$$
向右包含只需把外圈的生成元从时刻 $u$ 移到 $u+h$，接收半径不变。反向对内圈时刻 $u$ 的生成元倒移 $h$。若 $u\ge h$，已是外圈生成元。若 $u<h$，由有限传播，场数据退到初始面后支撑半径至多 $r+u+(h-u)=r+h$。耦合带来的装置相位和场位移按 B26、B61 由整台装置和长度 $h-u$ 的源积分生成，场支撑半径至多 $r_0+h-u\le r+h$。对 Weyl 生成元成立，再取冯诺依曼闭包。

因此，若标签分解在 $\mathcal M_{r+h}$ 上成立，内圈 $\mathcal M_r$ 已可读出，就能取 $\delta=h/(2\pi)$。读头可使用内圈的整个未来，包含无共同终止时限的程序。检验 $T(s)$ 则仍能使用外圈。两球都可远离宇宙视界。仅给一个球并允许读头贴着该球的边缘，不能由球的有限大小推出正余量。

## D9　晚期近热、读头有泄漏时怎样核验

**重返 EQ57、EQ60、EQ79。** 实际分支之和为 $\rho$，只要求 $\zeta=\tfrac12\|\rho-\omega|_M\|$ 很小。实际读法误读为 $\epsilon$。若另有一组内圈读数 $B_i$ 满足
$$
 \left(\sum_i\rho((A_i-B_i)^2)\right)^{1/2}\le\ell ,
$$
则内圈误读至多 $\epsilon+\ell$。这是对 $\sum_i\phi_i(A_i-B_i)$ 用 Cauchy 不等式，再用 $\phi_i\le\rho$。精确位于内圈时取 $\ell=0$。由 EQ60 的标准锥搬运，热分解中误读的平方根至多 $\sqrt{\epsilon+\ell}+\sqrt{2\zeta}$，且 $T$ 增量至多 $2\sqrt{2\zeta}$。故
$$
 T_\rho(s)\le2\sqrt{2\zeta}
 +\sqrt2(3+K)\big(\sqrt{\epsilon+\ell}+\sqrt{2\zeta}\big).
$$
固定正余量和有界等待范围内，只要三项误差都趋零，条件变化量就一致趋零。EQ57–EQ60 给出了该德西特模型在尾部装置态等于其热态时的近热条件。若先进行主动准备，要核验准备后的整份非选择态。结论约束这类可读标签携带的等待信息。它没有断定场的全部关联消失，也没有证明现实宇宙一定满足近热条件。
