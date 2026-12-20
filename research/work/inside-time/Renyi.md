# 附证　精确分辨一列时刻要离热平衡多远？

把制备器、指针和记忆都放进同一个有限维量子系统。只考察理想的精确分辨。若从同一个初态出发，相隔 $\tau$ 取样一次，前 $L$ 个时刻可被无误认出，下面的界同时约束一整族衡量初态与热平衡态差异的量。证明不要求第 $L$ 步回到起点。

## 一　条件与结论

取 $L\ge 2$，总哈密顿量 $H$ 不随时间改变，$\tau>0$，逆温度 $\beta>0$。记

$$
U=e^{-iH\tau/\hbar},\qquad
Z=\operatorname{Tr}e^{-\beta H},\qquad
\gamma=Z^{-1}e^{-\beta H},\qquad
s=\frac{\beta\hbar}{\tau}.
$$

设 $\rho$ 的支撑投影为 $P$，要求 $U^jPU^{-j}$ 在 $j=0,\ldots,L-1$ 时两两正交。这等价于一次测量可无误辨认这 $L$ 个候选态。若某个局部读头就能做到，整体也满足这个必要条件。全部对数取自然对数。

定义偶函数

$$
m_L(v)=\frac{\sinh(\pi v)}{L\sinh(\pi v/L)},\qquad m_L(0)=1 .
$$

使用夹心 Rényi 散度

$$
\widetilde D_\alpha(\rho\Vert\gamma)
=\frac{1}{\alpha-1}
\ln\operatorname{Tr}\!\left[
  \left(\gamma^{(1-\alpha)/(2\alpha)}
  \rho\,\gamma^{(1-\alpha)/(2\alpha)}\right)^\alpha
\right].
$$

$\alpha=1$ 与 $\infty$ 取极限。令 $r=(\alpha-1)/\alpha$。在 $1/2\le\alpha\le\infty$ 上有精确下界

$$
\boxed{\displaystyle
\widetilde D_\alpha(\rho\Vert\gamma)
\ \ge\ \ln[Lm_L(s)]+\frac{\ln m_L(rs)}{r}.}
$$

$r=0$ 时末项取零。几个特别的阶数分别给出

$$
\begin{aligned}
\widetilde D_{1/2}&\ge\ln L,\\
D&\ge \ln[Lm_L(s)],\\
D_{\max}&\ge\ln[Lm_L(s)^2].
\end{aligned}
$$

同一台等间隔能级钟在所有这些阶数同时取等。中间一行乘 $1/\beta$ 是相对热平衡的自由能差下界。它不规定每次观察必须消耗多少能量。这里没有假定测量装置能免费部署。

## 二　从正交条件得到圆上的矩

在 $P$ 的像中任选单位向量 $|a\rangle$。以这个向量的能量测量概率为权重，用随机变量 $X$ 表示 $H\tau/\hbar$ 的测量结果。正交性给出

$$
\mathbb E e^{ikX}=0,\qquad 1\le |k|\le L-1 .
$$

把 $X$ 换成 $-X$ 或 $X+c$，这些等式仍成立。任何次数至多 $L-1$ 的三角多项式 $q$ 因而都满足 $\mathbb E q(X)=\overline q$，横线表示周期平均。记

$$
x_j=\frac{(2j+1-L)\pi}{L},\qquad 0\le j<L.
$$

这组节点的等权分布也满足上述圆矩条件。直接求几何级数得到

$$
\frac1L\sum_j x_j=0,\qquad
\frac1L\sum_j e^{v x_j}=m_L(v).
$$

下面需要两个互补的不等式。对任意满足圆矩条件的 $X$ 和 $v>0$，

$$
\mathbb E e^{vX}\ \ge\ m_L(v)e^{v\mathbb E X}. \tag{1}
$$

对 $0<u<1$ 还有

$$
\mathbb E e^{uvX}\ \le\
m_L(uv)\left(\frac{\mathbb E e^{vX}}{m_L(v)}\right)^u. \tag{2}
$$

第一个不等式控制高阶散度，第二个控制低阶散度。它们都在等权节点及其整体平移上取等。

## 三　Hermite 插值怎样确定全局不等号

若光滑实函数 $g$ 满足 $\sum_j g'(x_j)=0$，则存在唯一的实三角多项式 $q$，次数至多 $L-1$，在各节点同时匹配 $g$ 与 $g'$。

理由是三角多项式空间的实维数为 $2L-1$，而任何 $q$ 的导数在节点上求和为零。若全部节点上函数值和导数都等于零，乘上 $e^{i(L-1)x}$ 后，在 $z=e^{ix}$ 中得到次数至多 $2L-2$ 的多项式，却有 $L$ 个二重根，只能恒为零。故取值映射的像恰好是满足导数和约束的超平面。特别地，$\overline q=L^{-1}\sum_j g(x_j)$。

两次都记 $f=g-q$，$D_x=d/dx$。如果对某两个实数 $a,b$，$(D_x-a)(D_x-b)f$ 是非零的至多 $L-1$ 次三角多项式，那么在长度 $2\pi$ 且包含全部节点为内点的区间上，$f$ 除了这些二重零点再无零点，且各根恰好二重。否则按重数至少有 $2L+1$ 个零点。因为

$$
(D_x-c)f=e^{cx}\frac{d}{dx}(e^{-cx}f),
$$

两次带重数的罗尔定理将给出至少 $2L-1$ 个零点，超过非零三角多项式的上限。端点若有额外零点，只计入其中一个端点即可。于是只要比较区间平均值就能确定 $f$ 的符号。

为简写，令 $z=\pi v/L$，$\ell(z)=\ln(\sinh z/z)$，$\ell(0)=0$。在 $z>0$ 时

$$
0<\ell'(z)=\coth z-1/z<1,\qquad
\ell''(z)=z^{-2}-(\sinh z)^{-2}>0.
$$

### 证明式 (1)

先平移到 $\mathbb E X=0$。令 $m=m_L(v)$，取

$$
g(x)=e^{vx}-vmx,\qquad
b_0=-\pi-\ell(z)/v .
$$

导数在节点处求和为零。$\overline q=m$，而 $(D_x-v)D_xf$ 的常数项为 $v^2m$。区间 $[b_0,b_0+2\pi]$ 在内部包含全部节点，且 $g(b_0)=g(b_0+2\pi)$。区间平均为

$$
\frac1{2\pi}\int_{b_0}^{b_0+2\pi}g(x)\,dx
=m-vm(b_0+\pi)>m.
$$

于是这个区间上 $g\ge q$。差值 $g(x+2\pi)-g(x)$ 在 $b_0$ 左侧为负，右侧为正，所以区间中的代表元在每个相位上都给出最小值。周期性将 $g\ge q$ 推广到全实轴。取期望再撤销平移，得到式 (1)。

### 证明式 (2)

现在平移到 $\mathbb E e^{vX}=m_L(v)$。改取

$$
\lambda=\frac{u\,m_L(uv)}{m_L(v)},\qquad
g(x)=e^{uvx}-\lambda e^{vx}.
$$

导数在节点处的和仍为零。$\overline q=(1-u)m_L(uv)>0$，而 $(D_x-v)(D_x-uv)f$ 的常数项为 $-uv^2\overline q\ne0$。令

$$
a_0=\frac{\ell(z)-\ell(uz)}{(1-u)v},\qquad
b_1=-\pi-a_0 .
$$

由 $0<\ell'<1$ 可知 $0<a_0<\pi/L$。区间 $[b_1,b_1+2\pi]$ 在内部包含全部节点，两端 $g$ 的值相等。此时 $g(x+2\pi)-g(x)$ 在 $b_1$ 左侧为正，右侧为负，故区间选择的是每个相位上的最大值。直接积分后，区间平均与 $\overline q$ 之比为

$$
\frac{\int_{b_1}^{b_1+2\pi}g(x)\,dx}{2\pi\overline q}
=\exp\!\left(\frac{\ell(uz)-u\ell(z)}{1-u}\right)<1 .
$$

最后一步由 $\ell$ 严格凸且 $\ell(0)=0$ 得出。故 $g\le q$ 在全实轴成立。取期望消去 $\lambda\,\mathbb E e^{vX}$，再撤销平移即得式 (2)。

## 四　从能量分布回到混合态

在支撑空间上写 $\rho=\sum_a p_a |a\rangle\langle a|$，各 $p_a>0$。记

$$
k_a=\langle a|H|a\rangle,\qquad
w_a=\langle a|e^{-\beta H}|a\rangle,\qquad
S_0=\sum_a e^{-\beta k_a}.
$$

由于 $\sum_{j=0}^{L-1} U^jPU^{-j}\le I$，而 Gibbs 权重与 $U$ 对易，结合式 (1) 对 $-X$ 的估计，得到

$$
Z\ \ge\ L\sum_a w_a\ \ge\ Lm_L(s)\,S_0 . \tag{3}
$$

用 $AB$ 与 $BA$ 的非零特征值相同这一事实，可以写成

$$
\widetilde D_\alpha
=\ln Z+\frac1{\alpha-1}
\ln\operatorname{Tr}\!\left[
  \left(\sqrt\rho\,e^{r\beta H}\sqrt\rho\right)^\alpha
\right].
$$

**当 $\alpha>1$ 时**，由 $x^\alpha$ 的凸性，正矩阵的特征值幂和至少为任意正交基下对角元的幂和。在 $\rho$ 的特征基中用式 (1) 可得

$$
\begin{aligned}
\operatorname{Tr}\!\left[
  \left(\sqrt\rho\,e^{r\beta H}\sqrt\rho\right)^\alpha
\right]
&\ge m_L(rs)^\alpha
\sum_a p_a^\alpha e^{(\alpha-1)\beta k_a}\\
&\ge m_L(rs)^\alpha S_0^{1-\alpha}.
\end{aligned}
$$

末步取 $q_a=e^{-\beta k_a}/S_0$，对 $(p_a/q_a)^\alpha$ 按 $q_a$ 加权用 Jensen 不等式。代入式 (3) 即得主结论。

**当 $1/2\le\alpha<1$ 时**，令 $u=-r\in(0,1]$。由凹性与式 (2)，在 $u=1$ 时直接使用恒等式，得到

$$
\begin{aligned}
\operatorname{Tr}\!\left[
  \left(\sqrt\rho\,e^{-u\beta H}\sqrt\rho\right)^\alpha
\right]
&\le m_L(us)^\alpha m_L(s)^{-(1-\alpha)}
\sum_a p_a^\alpha w_a^{1-\alpha}\\
&\le m_L(us)^\alpha m_L(s)^{-(1-\alpha)}
(Z/L)^{1-\alpha}.
\end{aligned}
$$

末行使用 Hölder 不等式和式 (3)。除以 $\alpha-1<0$ 后不等号翻转，得到同一条下界。两个端点 $\alpha=1,\infty$ 用有限维极限即可。

## 五　取等例子及适用范围

取 $L$ 个能级 $E_j=2\pi\hbar j/(L\tau)$，$0\le j<L$。初态取等幅纯叠加 $|\psi\rangle=L^{-1/2}\sum_j |E_j\rangle$。前 $L$ 个时刻的态正交，中心化的无量纲能量恰好是前面的节点。直接代入有

$$
Z=L e^{-\beta\langle H\rangle}m_L(s),\qquad
\langle\psi|e^{r\beta H}|\psi\rangle
=e^{r\beta\langle H\rangle}m_L(rs).
$$

故对所有 $\alpha\ge 1/2$，这同一例子达到相应下界。若还想要混合态例子，可以加上一个处于同温 Gibbs 态的独立系统。这里选用了周期例子证明下界能取到。一般不等式只用了头 $L$ 次读数的正交性，允许此后不返回。

作为检验，小 $v$ 下 $\ln m_L(v)=\pi^2(1-L^{-2})v^2/6+O(v^4)$。式 (1) 也给出每个支撑向量的能量方差下界

$$
\operatorname{Var}_a(H)
\ge \frac{\pi^2\hbar^2}{3\tau^2}(1-L^{-2}).
$$

若改取 $\beta=0$，有限维平衡态为最大混合态。由 $\dim\mathcal H\ge L\operatorname{rank}P$ 直接得到各阶下界 $\ln L$。

## 六　低于二分之一阶的代数补充

本节只讨论同一迹公式的数值下确界，不用它给出一般物理操作的资源单调性结论。保持 $\beta>0$，取 $0<\alpha<1/2$ 以及 $u=(1-\alpha)/\alpha>1$。此时

$$
\inf_{H,\rho}\widetilde D_\alpha(\rho\Vert\gamma)
=\frac{\ln L}{u}.
$$

这里固定 $\tau,\beta,L$，允许能级差任意大。令 $M=P\gamma^u P$。在 $M$ 的特征基中利用凹性与 Hölder 不等式，记特征值为 $m_i$，有

$$
\begin{aligned}
\operatorname{Tr}[(\sqrt\rho M\sqrt\rho)^\alpha]
&=\operatorname{Tr}[(\sqrt M\rho\sqrt M)^\alpha]\\
&\le \sum_i (m_i\rho_{ii})^\alpha
\le (\operatorname{Tr}M^{1/u})^{1-\alpha}.
\end{aligned}
$$

再取能量基。因每个能量本征向量上 $LP_{jj}\le 1$，且 $1/u<1$，有

$$
\operatorname{Tr}M^{1/u}
=\operatorname{Tr}[(\gamma^{u/2}P\gamma^{u/2})^{1/u}]
\le\sum_j\gamma_{jj}P_{jj}^{1/u}
\le L^{-1/u}.
$$

代入散度即得下界。为说明可逼近它，把第五节的等幅纯态保持不变，并将所有激发能级同时抬高 $2\pi n\hbar/\tau$，$n$ 为正整数。各取样时刻的相位不变，$\gamma$ 随 $n\to\infty$ 趋于纯基态。因而 $\langle\psi|\gamma^u|\psi\rangle\to1/L$，从而给出所述下确界。

## 七　核查方法

在本目录执行以下命令即可复算，依赖 Python 3 和 NumPy。

~~~text
python -W error renyi_test.py
~~~

程序逐组检查上包络的节点值、导数、基本区间和三段周期内的抽样点。除此之外，它用不同相位网格和随机复等距矩阵构造支撑空间，直接检查前 $L$ 步正交以及第 $L$ 步不回到初始支撑。再从矩阵奇异值计算各阶散度，与解析下界比较。数值抽检用于发现实现和公式错误，全局结论依赖上面的证明。

关于正交时刻与能谱宽度，见 [Margolus 对可区分状态计数的研究](https://arxiv.org/abs/2111.00297)。夹心 Rényi 散度的定义可对照 [Müller-Lennert 等的定义 2](https://arxiv.org/pdf/1306.3142#page=7)。适用于 $\alpha\ge 1/2$ 的数据处理定理见 [Frank 与 Lieb 的定理 1](https://arxiv.org/pdf/1306.5358#page=2)。这些文献用于说明背景和符号。这里的插值与取等推导是待复核的研究草稿，尚未作优先权判断。

