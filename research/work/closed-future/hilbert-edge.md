# F　有限离散 Hilbert 变换的范数间隙与写入期限

**研究稿，建议独立核查。** 本文单独给出一个分析推导。物理动机是 E 篇末尾的零错误延迟问题，但下述数学命题不依赖量子测量假设。历史对照见 [Preissmann 与 Lévêque，2013 年论文第 4 页式 (4) 及其下的猜想](https://msp.org/pjm/2013/265-1/pjm-v265-n1-p09-p.pdf#page=4)。该文记录了 $1/N$ 与 $(\ln N)/N$ 的两侧估计和关于对数首项的猜想。此处不声称优先权，亦不以文献检索结果判断现在是否仍为公开问题。数值只能检查归一化和有限阶实例。

## F1　矩阵、约定和待检验的两项式

取 $j,k=0,\ldots,N-1$，
$$
 (T_N)_{jk}=\begin{cases}1/(j-k),&j\ne k,\\0,&j=k.\end{cases}
 \qquad
 L=\frac{\ln N}{2\pi},\quad W=L^{1/3}.
$$
范数指欧氏算符范数。这是反对称 Toeplitz 矩阵，须与分母为 $j+k+1$ 的 Hankel 矩阵区分。下面的推导给出
$$
 \boxed{N(\pi-\|T_N\|)=4L+\lambda_* W+o(W),\qquad
 \lambda_*=\inf_{\substack{G\in C_c^\infty(0,\infty)\\\|G\|_2=1}}
 \int_0^\infty (|G'|^2+4y|G|^2)\,dy.} \tag{F1}
$$
尤其首项系数为 $2/\pi$，这里使用自然对数。保留变分常数时无需使用特殊函数。

记 $p(x)=\sum_{j=0}^{N-1} c_j e^{-2\pi i jx}$，$\sum|c_j|^2=1$，设
$$
 \mu_N=\min_p\int_0^1 x|p(x)|^2dx .
$$
分部积分给出该二次型的矩阵 $\tfrac12 I+T_N/(2\pi i)$，特征值关于 $1/2$ 对称。因此 $2\pi N\mu_N=N(\pi-\|T_N\|)$。将以一个连续区间上的频率变换同时处理上下界。负频率稍微越过零，折回圆上时就要付接近一整圈的代价。这是对数出现的原因。

## F2　两个连续恒等式

实线 Fourier 统一用 $\widehat f(\omega)=(2\pi)^{-1/2}\int e^{-i\omega t} f(t)\,dt$。设 $f$ 支撑在 $[0,1]$，向外补零。写
$$
 t=\frac{e^u}{1+e^u},\quad
 \chi=t(1-t),\quad g(u)=\sqrt\chi f(t),\quad
 h(u)=2\cosh(u/2)g(u),\quad j(u)=2\sinh(u/2)g(u).
$$
这里 $j$ 表示辅助函数。由 $dt/du=\chi$ 得 $\|g\|_2=\|f\|_2$，$h(u)=f(t(u))$。定义
$$
 \delta(f)=\int_{\omega<0}|\widehat f|^2d\omega,\qquad
 K(f)=\int |\omega|\,|\widehat f(\omega)|^2d\omega,\qquad
 Q(v)=\int \xi\coth(\pi\xi)|\widehat v(\xi)|^2 d\xi .
$$
零点权重取 $1/\pi$。则
$$
 \delta(f)=\int\frac{|\widehat g(\xi)|^2}{1+e^{2\pi\xi}}\,d\xi,\qquad
 K(f)=Q(h). \tag{F2}
$$
有限区间 Hilbert 变换的谱表示有很长历史，可对照 [Hilbert transforms and unitary equivalence](https://www.cambridge.org/core/journals/glasgow-mathematical-journal/article/hilbert-transforms-and-unitary-equivalence/A17F7731ED63D802FDA1931CF29D0A43)。这里直接验证两式以固定符号及常数。

**第一式。** 实线主值核 $1/(\pi(t-s))$ 的乘子为 $-i\,\mathrm{sign}(\omega)$，可由带衰减的正弦积分取极限验证。对内积的两端作上述等距换元，核变为 $1/[2\pi\sinh((u-v)/2)]$。光滑单调换元两侧截断比趋一，主值不变。其乘子为 $-i\tanh(\pi\xi)$，因为
$$
 \frac1\pi\int_0^\infty \frac{\sin(\xi r)}{\sinh(r/2)}dr
 =\frac{2}{\pi}\sum_{n=0}^\infty\frac{\xi}{(n+1/2)^2+\xi^2}=\tanh(\pi\xi).
$$
最后等式可将整数求和的奇偶项分开，使用 $\sum_{n\in\mathbb Z}1/(n^2+x^2)=\pi\coth(\pi x)/x$，此式由把 $\cosh(x(\pi-|y|))$ 在 $[-\pi,\pi]$ 展开 Fourier 级数并取 $y=0$ 得到。记实线 Hilbert 变换为 $\mathcal H$，负频率投影为 $(I-i\mathcal H)/2$，即得第一式。先对紧支光滑函数做，按 $L^2$ 连续性延拓。

**第二式。** 由 Plancherel 和 $\int_{\mathbb R}(1-\cos y)y^{-2}dy=\pi$，
$$
 K(f)=\frac1{2\pi}\iint_{\mathbb R^2}
 \frac{|f(t)-f(s)|^2}{(t-s)^2}dt\,ds.
$$
有一个点在区间外的两项合计为 $\|h\|_2^2/\pi$。区间内的核换成
$k(u-v)=[4\sinh^2((u-v)/2)]^{-1}$。再用 $k(r)=\sum_{n\ge1}ne^{-n|r|}$，得到乘子
$$
 \frac1\pi+\frac1\pi\int_{\mathbb R}(1-\cos(\xi r))k(r)dr
 =\frac1\pi+\frac2\pi\sum_{n\ge1}\frac{\xi^2}{n^2+\xi^2}=\xi\coth(\pi\xi).
$$
这里非负积分可以直接交换。所用试函数及离散插值均有有限 $K$。

## F3　能量分解与下一项的来源

有一个误差与频率无关的分解
$$
 \left|K(f)-4Q(g)-Q(j)\right|\le C\|g\|_2^2. \tag{F3}
$$
按照 F2 的实空间公式相减，平方项由 $|h|^2=4|g|^2+|j|^2$ 消去，双积分只剩
$$
 -\frac{8}{2\pi}\iint
 [\cosh((u-v)/2)-1]k(u-v)\Re(g(u)\overline{g(v)})\,du\,dv .
$$
方括号乘核在零点有界，在无穷远可积，用卷积不等式即可。分别做减法前可先把对角附近截去，截断误差界一致，取极限同时证明 $Q(g),Q(j)$ 有限。另有
$$
 |\xi|\le\xi\coth(\pi\xi)\le|\xi|+1/\pi,\quad
 \xi\coth(\pi\xi)\ge 1/\pi .
$$
F3 的第一项将给出 $4L$。第二项要保留到 $W$ 阶。下界中由
$$
 u g(u)=b(u)j(u),\quad b(u)=\frac{u}{2\sinh(u/2)},\quad
 b(0)=1,\quad |b|\le1 \tag{F4}
$$
把这项换成频域导数。$b$ 和各阶导数在无穷远指数下降，Fourier 尾部比任意幂下降得更快。

## F4　上界，先在连续区间里放一个试函数

固定 $\|G\|_2=1$ 的 $G\in C_c^\infty(0,\infty)$，记其逆 Fourier 变换为 $q$。定义
$$
 g(u)=c_W\sqrt W\,e^{iLu}q(Wu)e^{-u^2/2},\qquad \|g\|_2=1 .
$$
$c_W\to1$。取 F2 的反变换得到 $f$。高斯使 $f$ 补零后在两端平坦且光滑。调制前不计高斯的频率支撑在正半轴。乘高斯后，
$$
 \int e^{-2\pi(\xi-L)}|\widehat g(\xi)|^2d\xi=O_G(1).
$$
这是对频域卷积两因子分别乘以同一个指数权重，带权高斯核的 $L^1$ 范数有限，另一因子右移到 $L$ 前的带权二范数至多一。因此 $\delta(f)=O_G(1/N)$。

再令 $G_W(y)=\sqrt W\widehat g(L+Wy)$。它是 $c_W q(v)e^{-v^2/(2W^2)}$ 的 Fourier 变换，按 Schwartz 拓扑趋向 $G$，故
$$
 Q(g)=L+W\int y|G|^2dy+o_G(W).
$$
绝对值与带符号一阶矩的差由 $y<-L/W$ 的快降尾部控制。接着
$$
 W^2\|j\|_2^2\longrightarrow\int v^2|q(v)|^2dv=\int|G'|^2dy,\qquad
 \|(\partial_u-iL)j\|_2=O_G(1).
$$
前式换元 $v=Wu$，用 $2W|\sinh(v/(2W))|e^{-v^2/(2W^2)}\le C|v|$ 控制。后式直接求导，落在 $q$ 上的 $W$ 同样被双曲正弦抵消。因此 $|Q(j)-L\|j\|_2^2|\le\|j\|_2\|(\partial_u-iL)j\|_2+\|j\|_2^2/\pi=o_G(W)$。结合 $L=W^3$，
$$
 K(f)=4L+W\int (|G'|^2+4y|G|^2)\,dy+o_G(W). \tag{F5}
$$

## F5　从连续函数回到有限矩阵

用 $c_j=N^{-1/2}f(j/N)$ 做三角多项式，最后再归一化。由 F4 的高斯与 $dt/du=\chi$，对每个固定 $k$ 有 $\|f^{(k)}\|_2=O_{k,G}((1+L)^k)$。具体地，每次 $\partial_t=\chi^{-1}\partial_u$，乘上的系数至多按 $e^{C_k|u|}$ 增长，由高斯吸收。导数落在调制或 $q$ 上至多带来 $L$ 或 $W$，剩余 $\sqrt W q^{(j)}(Wu)$ 二范数有界。

在主区间 $-\pi N\le\omega<\pi N$，Poisson 求和给
$$
 p(\omega/(2\pi N))/\sqrt{2\pi N}=\sum_{k\in\mathbb Z}\widehat f(\omega+2\pi Nk).
$$
右侧非零平移项之和的二范数为 $O_G((1+L)^3/N^3)$。逐点以权重 $k^{-2}$ 做柯西不等式，积分后的平方被 $C N^{-6}\int|\omega|^6|\widehat f|^2$ 控制。主区外的原谱尾同阶或更小。因而系数归一因子为 $1+O_G((1+L)^3/N^3)$。

正频率折回时权重为 $\omega/(2\pi N)$，负频率折回的权重至多为一。故试多项式的圆周均值乘 $2\pi N$ 后至多是
$$
 K(f)+2\pi N\delta(f)+O_G((1+L)^3/N^2)= K(f)+O_G(1).
$$
先取 $N\to\infty$ 再对固定的 $G$ 取下确界，得到 F1 的上界，特别是 $\mu_N=O((\ln N)/N)$。

## F6　反向插值，圆周折回不能平白省下能量

取任意归一多项式，记 $\mu=\int_0^1x|p|^2dx=O((\ln N)/N)$。令 $m=\lceil(\ln N)^4\rceil$，只处理 $m\ge 3$ 的大 $N$。构造
$$
 \widehat f_0(\omega)=\frac{p(\omega/(2\pi N))}{\sqrt{2\pi N}}
 \left(\frac{\sin(\omega/(2N))}{\omega/(2N)}\right)^m .
$$
实域相当于在 $j/N$ 处的加权点质量与 $m$ 个宽 $1/N$ 的均匀密度卷积，所以支撑落在长度 $a=1+m/N$ 的区间内。写 $w_m(y)=|\sin(\pi y)/(\pi y)|^{2m}$，在 $0\le x<1$ 有一致估计
$$
 \left|\sum_{k\in\mathbb Z} w_m(x+k)-1\right|\le Cmx,\qquad
 \sum_{k<0} w_m(x+k)\le Cx,\qquad
 \sum_{k\in\mathbb Z}|x+k| w_m(x+k)\le (1+C/\sqrt m)x . \tag{F6}
$$
主项用 $0\le1-w_m(x)\le Cm x^2$。对 $k\ne0$ 且 $|x+k|\ge1/2$，留下正弦因子的四次方，余因子至多 $(2/\pi)^{2m-4}$。带或不带一次绝对值的尾和都被 $Cx^4(2/\pi)^{2m-4}$ 控制。唯一例外 $k=-1,\ x>1/2$，此项质量至多 $1\le2x$。其加权值用 $w_m(y)\le e^{-cm y^2}$（$|y|\le1/2$，由零点展开和紧性）得到 $C/\sqrt m\le2Cx/\sqrt m$。这证明了三式。

逐周期积分，把 F6 分别乘 $|p(x)|^2$，得到 $\|f_0\|^2=1+O(m\mu)$、$\delta(f_0)\le C\mu$、$K(f_0)\le 2\pi N(1+C/\sqrt m)\mu$。将支撑区间平移并压缩为单位区间，等距缩放使 $K$ 乘 $a$，不改变负频质量。再归一化所得 $f$ 满足
$$
 \delta(f)=O((\ln N)/N),\qquad K(f)\le 2\pi N\mu+o(1). \tag{F7}
$$
这里总误差至多 $O((\ln N)(m/N+m\mu+1/\sqrt m))=o(1)$。对同阶能量的整个子空间一致，归一化前的插值是线性的。

## F7　低频排除和半轴上的边界条件

先取极小多项式。由 F5 和 F7 有 $K(f)\le4L+O(W)$。用 F2 写 $\nu(d\xi)=|\widehat g(\xi)|^2d\xi$，对 $0\le v\le L$，
$$
 \nu\{\xi<L-v\}\le(1+e^{2\pi(L-v)})\delta(f)
 \le C(\ln N)e^{-2\pi v}.
$$
将此界与一取小，再从零积分到 $L$，有
$$
 \int(L-|\xi|)_+d\nu=O(\ln\ln N)=o(W).
$$
由 F3 和 $Q(g)\ge\int|\xi|d\nu$，
$$
 Q(j)=O(W),\qquad \int (|\xi|-L)_+d\nu=O(W).
$$
于是 $G_N(y)=\sqrt W\,\widehat g(L+Wy)$ 有单位范数，其平方密度紧。具体地，$y>R$ 的质量至多 $C/R$，而每个固定 $\epsilon>0$ 对应的 $y<-\epsilon$ 质量都趋零。

还需排除频域剧烈振荡。由 F4，对固定 $R>0$，
$$
 \int_{-R}^R |G_N'(y)|^2dy
 =W^2\int_{|\xi-L|\le RW}|\widehat{bj}(\xi)|^2d\xi
 \le (1+o(1))Q(j)/W+o(1). \tag{F8}
$$
为证此式，将 $\widehat j$ 在 $\xi=L-L^{2/3}$ 分开。高频部分二范数平方至多 $Q(j)/(L-L^{2/3})$，乘以 $b$ 是压缩。低频部分二范数至多 $\sqrt{\pi Q(j)}$，卷积进入目标区间只能使用 $\widehat b$ 在 $|\xi|\ge L^{2/3}-RW$ 的尾部。其一范数比任意负幂小，卷积后的二范数乘 $W$ 仍趋零。将两部分的范数相加再平方，利用 $W^3=L$ 即得 F8。

每个固定区间上都有一致的 $H^1$ 界，柯西不等式给出连续代表的一致有界和 $1/2$ 次 Hölder 控制。逐区间抽子列，结合紧性可令 $G_N$ 在整条实线上强 $L^2$ 收敛到单位向量 $G$，导数局部弱收敛。F8 给出 $G\in H^1(\mathbb R)$。它在负半轴为零，故连续代表满足 $G(0)=0$。这一步决定了需要 Dirichlet 边界。

## F8　下界和变分常数

沿实现下极限的子列再作 F7 的抽取。将 F3、F7 一起使用，对任何固定 $R>0$ 先保留正侧有限区间的一阶矩，再用 F8 和导数范数的弱下半连续性，
$$
 \liminf_{N\to\infty}\frac{2\pi N\mu_N-4L}{W}
 \ge 4\int_0^R y|G(y)|^2dy+\int_{-R}^R |G'(y)|^2dy .
$$
被略去的负贡献至多 $O(\ln\ln N)/W$。令 $R$ 趋于无穷。有限能的零边界函数可按该二次型及二范数由 $C_c^\infty(0,\infty)$ 逼近。在零点截断时用 $|G(y)|^2\le y\int_0^y|G'|^2$，无穷远截断用有限一阶矩，之后在紧区间内光滑化。因此右侧极限至少为 $\lambda_*$，与 F5 的上界吻合。

若用特殊函数，取 Airy 函数 $\operatorname{Ai}$ 离零最近的负零点 $a_1$，
$$
 \phi(y)=\operatorname{Ai}(4^{1/3}y+a_1),\qquad
 -\phi''+4y\phi=\lambda_*\phi,\qquad
 \lambda_*=4^{2/3}|a_1|\simeq 5.8917 .
$$
确切地说，先把右侧常数写成 $\lambda=4^{2/3}|a_1|$。$\phi(0)=0$，内部严格为正，无穷远指数衰减。对紧支试函数分部积分，
$$
 \int_0^\infty (|G'|^2+(4y-\lambda)|G|^2)dy
 =\int_0^\infty \phi^2 |(G/\phi)'|^2dy\ge0 .
$$
用截断的 $\phi$ 逼近等号，故 $\lambda_*=\lambda$。函数性质见 NIST DLMF [微分方程](https://dlmf.nist.gov/9.2)、[正轴渐近](https://dlmf.nist.gov/9.7)和[零点](https://dlmf.nist.gov/9.9)。

## F9　固定序号的推广

设 $\mu_{N,k}$ 为 F1 中 Hermitian 矩阵从小到大第 $k$ 个特征值，$k$ 从一开始。对每个固定 $k$，同一推导给出
$$
 2\pi N\mu_{N,k}=4L+4^{2/3}|a_k|W+o_k(W) ,
$$
$a_k$ 是按绝对值递增的第 $k$ 个负零点。这里讨论单侧特征值，直接排列奇异值会出现重复。

为说明 min-max 所需细节，半轴二次型的单位有界能集合由 F7 相同的局部紧性与正侧一阶矩控制而相对紧，故逐次在前几个极小向量的正交补上最小化均能取到。变分方程给出 Airy 方程的平移缩放，平方可积性排除增长解，零边界选出负零点。反之每个零点给出一个有限能解，不同特征值由分部积分正交，因此第 $k$ 个变分值确为上式常数。

上界先用紧支光滑函数在型范数下逼近前 $k$ 个归一特征函数，取它们张成的固定空间。在 F4 和 F5 都暂去掉最后的标量归一化。各估计对这个有限维单位球一致。具体地，归一化前直接由 F3–F4 得 $K(f)-4L\|f\|^2=W\int (|G'|^2+4y|G|^2)dy+o(W)$。这里先减掉带实际范数的首项，不能直接把 $\|f\|^2$ 换成一。映射内积趋于原内积，归一化后的最大商给出上界，最后令逼近误差趋零。下界选取前 $k$ 个正交多项式，F6 的线性插值保内积到 $o(1)$，这是对单位组合的范数估计和极化恒等式的直接结果。对每一个同时抽子列做 F7，得 $k$ 个正交极限。选取一个固定单位组合使极限正交于前 $k-1$ 个 Airy 解。对该组合使用 F8 的下界，原多项式的商至多为 $\mu_{N,k}$，遂得结论。这里没有允许 $k$ 随 $N$ 增大的一致误差率。
