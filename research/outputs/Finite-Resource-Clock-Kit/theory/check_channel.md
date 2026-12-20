# Gamma 末态表示的独立证明与有限支撑预算界

固定 $n\ge2$，$L$ 为有限速率、时间齐次的行生成元，满足关于正概率向量 $\pi$ 的详细平衡。令 $P_t=e^{tL}$，$0<s<\ell$，两种时长共用初始分布 $\mu$，只读取一次末态。本文给出一条矩阵归纳证明，并在相对熵预算计算中保留状态数的限制。另见[路径展开证明](gamma_review.md)和[资源下界](resource.md)。

设 $m=n-1$，$V$ 为形状 $m$、速率分别为 $s,\ell$ 的两个 Gamma 分布的总变差，$v=\operatorname{TV}(\mu P_s,\mu P_\ell)$。两档等可能时，最优正确率是 $(1+v)/2$。写 $w=v/V$ 和 $B=D_{\rm KL}(\mu\Vert\pi)$。主要结论是

$$
0\le v<V,\qquad \sup_{\mu,\pi,L}v=V,\qquad
B\ge I_n(w)=\sup_{u>0}\{uw-\ln M_n(u)\}.
$$

第 4 节给出 $M_n$ 的一维求解法。每个有限 $n$ 和 $0<w<1$ 上，这个必要预算都严格高于用 $\sinh(u)/u$ 得到的下界。它精确解决了证明中的分位函数极值问题。一般 $n$ 下，原始动力学问题是否能饱和这一步仍需另作分析。

## 1　用矩阵分块直接构造随机核

**引理。** 若实对称 $k$ 阶矩阵 $A$ 的非对角元非负，实函数 $f\in C^{k-1}(\mathbb R)$ 满足 $f^{(j)}\ge0$，$0\le j\le k-1$，则 $f(A)$ 每个元素都非负。该充分条件与 [Micchelli–Willoughby 定理](https://arxiv.org/pdf/1303.4701#page=2)相关。以下证明直接对矩阵维数归纳。

一阶显然。由于 $f(A)$ 半正定，对角元非负。任取一个坐标放在首位，分块为

$$
A=\begin{pmatrix}a&r^\top\\r&D\end{pmatrix},\qquad
E_\lambda=\begin{pmatrix}c_\lambda&b_\lambda^\top\\b_\lambda&*\end{pmatrix},
$$

其中 $E_\lambda$ 为对应不同谱值的正交投影，所以 $c_\lambda\ge0$，$\sum_\lambda b_\lambda^\top=0$。对 $Dy=hy$，由 $E_\lambda A=\lambda E_\lambda$ 有

$$
(\lambda-h)b_\lambda^\top y=c_\lambda r^\top y .
$$

从 $f(\lambda)$ 中减去 $f(h)$ 再求和。把差写成沿线段的导数积分，得到

$$
\sum_\lambda f(\lambda)b_\lambda^\top y=r^\top y\,g(h),\qquad
g(h)=\sum_\lambda c_\lambda\int_0^1 f'((1-\theta)\lambda+\theta h)\,d\theta .
$$

这一步没有除以 $\lambda-h$，允许重根和主子阵与全矩阵有共同谱值。对 $h$ 求 $j$ 阶导数，积分中出现 $\theta^j f^{(j+1)}$，故 $g$ 的第 0 至 $k-2$ 阶导数均非负。按归纳假设 $g(D)$ 逐项非负。由 $D$ 的一组特征基可知 $f(A)$ 首行的非对角块为 $r^\top g(D)$，证毕。

现在取 $A=\operatorname{diag}(\sqrt{\pi})L\operatorname{diag}(1/\sqrt{\pi})$。详细平衡使它满足引理中的矩阵条件。对 $z>0$，$n\ge3$，令

$$
f_z(x)=(1+x/z)_+^{n-2},\qquad K_z=f_z(L).
$$

这里的正部作用于谱值。$f_z$ 到第 $n-2$ 阶的分布导数非负，第 $n-1$ 阶是 $(n-2)!z^{-(n-2)}\delta_{-z}$。先用非负光滑紧支撑近似恒等核卷积，再用引理，最后在有限谱上逐点取极限。正对角相似变换保持每个元素的符号，故 $K_z$ 逐项非负。

$n=2$ 时取 $f_z(x)=\mathbf1_{\{x>-z\}}$。此时 $K_z$ 是恒等核或到常数的平衡投影，零生成元的情形恒为恒等核。由 $f_z(0)=1$，每个 $K_z$ 都保持常数。它们均为可逆随机矩阵，在 $L^2(\pi)$ 上半正定且彼此交换。

## 2　一维积分和无预算上确界

对 $-L$ 的每个谱值 $\lambda\ge0$，

$$
\int_0^\infty f_z(-\lambda)\frac{t^m z^{m-1}e^{-tz}}{(m-1)!}\,dz
=\frac{t^m}{(m-1)!}\int_\lambda^\infty(z-\lambda)^{m-1}e^{-tz}\,dz
=e^{-\lambda t}.
$$

逐谱值相加即 $P_t=\mathbb E K_{Z_t}$，其中 $Z_t\sim\mathrm{Gamma}(m,\text{rate }t)$。给定初态，实际输出核为 $z\mapsto\mu K_z$，与抽取到的时长无关。数据处理给出 $v\le V$。

两个 Gamma 密度相交于 $r=m\ln(\ell/s)/(\ell-s)$。设 $Q_m(a)=e^{-a}\sum_{j=0}^{m-1}a^j/j!$，则 $V=Q_m(rs)-Q_m(r\ell)$。从第 0 态出发向右经过 $m$ 次速率 $r$ 的指数等待后停在末态，判末态为长即可达到这一差值。该单向极限缺少正平衡分布。各边另设反向速率 $\epsilon r$，$\epsilon>0$ 时即为可逆链，令 $\epsilon\downarrow0$ 即得上确界。因每个 $K_z$ 含零谱投影，$K_z(i,i)\ge\pi_i$，两档均有共同质量，严格性也可由下节直接推出。

## 3　从两个可逆核到分位函数

记 Gamma 密度为 $g_s,g_\ell$，定义 $R=V^{-1}\int K_z(g_s-g_\ell)_+\,dz$，$S=V^{-1}\int K_z(g_\ell-g_s)_+\,dz$。它们保持上一节的随机性、可逆性、交换性与半正定性。$P_s-P_\ell=V(R-S)$，因此最优读出时 $w=\operatorname{TV}(\mu R,\mu S)$。若读出规则未必最优，则其归一化判别差至多为这个值。

写 $f_i=\mu_i/\pi_i$，先从 $\pi$ 抽取 $k$，再给定 $k$ 独立按 $R_{k\cdot}, S_{k\cdot}$ 抽取 $I,J$。可逆性给出联合律 $\pi_i(RS)_{ij}$。由最小值函数的凹性，

$$
1-w=\langle\mathbf1,\min(Rf,Sf)\rangle_\pi
\ge \mathbb E\min(f_I,f_J)
\ge\sum_{i,j}\pi_i\pi_j\min(f_i,f_j).
$$

最后一步可逐水平集检验。取 $h=\mathbf1_{\{f>a\}}$，在 $a\ge0$ 上积分 $\langle h,RSh\rangle_\pi\ge(\mathbb E_\pi h)^2$ 即可。该不等式成立是因为 $RS$ 在常数正交补上半正定。此处乘积的半正定性依赖交换性。右端至少含有严格正的对角和 $\sum_i\pi_i\mu_i$，故 $w<1$。

重排坐标使 $f_i$ 升序，令 $p_i=\pi_i$，$x_i=\sum_{j\le i}p_j$，$x_0=0$。在 $(x_{i-1},x_i)$ 上置 $F=f_i$。两个独立均匀随机数的最小值密度为 $2(1-x)$。因而

$$
w\le\int_0^1(2x-1)F(x)\,dx=\sum_i\mu_i h_i,\qquad
h_i=x_{i-1}+x_i-1.
$$

这里 $h_i$ 是 $2x-1$ 在该区间的平均。对 $\mu$ 与正比于 $p_i e^{u h_i}$ 的分布使用相对熵非负，得到

$$
B\ge uw-\ln\sum_i p_i e^{u h_i}.
$$

放宽到任意密度时，Jensen 不等式给出 $\sum_i p_i e^{u h_i}\le\sinh(u)/u$，因此 $v\le V\inf_{u>0}(B+\ln(\sinh(u)/u))/u$。若仍保留 $n$ 段，用二阶导数下界 $u^2 e^{-u}$ 可直接得到

$$
\frac{\sinh u}{u}-\sum_i p_i e^{u h_i}
\ge\frac{u^2 e^{-u}}6\sum_i p_i^3\ge\frac{u^2e^{-u}}{6n^2}.
$$

每段均匀分布下 $2x-1$ 的方差是 $p_i^2/3$。下一节可把这一估计换成精确极值。

## 4　最优分割只需要一维求根

对固定 $u>0$ 定义

$$
M_n(u)=\max_{0=x_0\le x_1\le\cdots\le x_n=1}
\sum_{i=1}^n(x_i-x_{i-1})e^{u(x_{i-1}+x_i-1)}.
$$

紧性保证存在最大点。若存在零长度段，删去它并把另一段一分为二，严格 Jensen 不等式使目标变大。因此最优分割全部为正。对内端点 $x_i$ 求导，仅影响左右两项。设 $a_i=u p_i$，驻点条件为

$$
(1+a_i)e^{-a_i}=(1-a_{i+1})e^{a_{i+1}},\qquad
\sum_{i=1}^n a_i=u .
$$

左边关于 $a_i>0$ 从 1 严降至 0，右边关于 $0<a_{i+1}<1$ 也从 1 严降至 0。于是给定 $a_i$，下一项唯一且随上一项连续严增。由 $a_1$ 递推得到的总和从 0 严增至无穷。因此有唯一驻点，恰是全局最大点。无须对所有 $n-1$ 个切分位置做网格搜索。

令 $H_n(u)=\ln M_n(u)$。每一固定正分割的对数指数矩具有严格正的二阶导数，即倾斜分布下 $h_i$ 的方差。取任意两个正参数间的内点，用该处的最优分割比较两端，即知 $H_n$ 严格凸。唯一最优分割随 $u$ 连续，以相邻参数处的最优分割分别夹住差商，即得

$$
H_n'(u)=\sum_i h_i\mu_i^*,\qquad
\mu_i^*=\frac{p_i e^{u h_i}}{M_n(u)}.
$$

当 $u\downarrow0$，每个分割都有 $\sum p_i h_i=0$ 且 $|h_i|\le1$，故 $H_n'(0+)=0$。当 $u\to\infty$，取末段长 $1/u$，可得 $u-1-\ln u\le H_n(u)\le u$，故 $H_n'(u)\to1$。每个 $0<w<1$ 有唯一解 $H_n'(u)=w$。于是

$$
I_n(w)=uw-H_n(u)=D_{\rm KL}(\mu^*\Vert p).
$$

此分布的 $\mu_i^*/p_i$ 升序，恰可实现分位极值中的等号。$w=0$ 时 $I_n=0$。当 $n=2$，分位差恰为 $\mu_2-p_2$，因而 $I_2$ 就是精确二元 KL 最小值。对 $n>2$，前面从随机核到分位函数可能损失信息，$\mu^*,p$ 本身不保证存在相应的动力学装置。

固定 $w>0$，多一段会让 $I_n(w)$ 严格下降，因为在 $n+1$ 段的最优正参数处，细分使 $M_{n+1}>M_n$。同理，在连续分位问题的最优正参数处比较可知 $I_n$ 严格大于连续下界。取等长分割的中点和可见 $M_n$ 趋向 $\sinh(u)/u$。在任意紧参数区间上中点和一致收敛，且所有足够大的 $u$ 都有 $uw-H_n(u)\le -(1-w)u+1+\ln u$，故 $I_n$ 收敛到连续下界。

## 5　复算与适用精度

[quantile.py](quantile.py) 的 lower(n,w) 返回 $I_n(w)$，输入是归一化判别差 $w=(2A-1)/V$。optimizer(n,w) 返回倾斜参数、最优分割权重和倾斜后的权重。函数仅用 Python 标准库。在本目录运行

~~~console
python -B quantile.py 3 0.8665624835388989
python -B -m unittest -v test_quantile.py
~~~

令 $b=a_{i+1}$，以 $y=-\ln(1-b)$ 代替直接求 $b$。递推方程变为 $y+e^{-y}-1=a_i-\ln(1+a_i)$，左边严增且凸。以 $a_i$ 和 $1+a_i-\ln(1+a_i)$ 中的较小者作为上界做 Newton 迭代。前一个上界来自 $\ln(1+a_i)\ge1-e^{-a_i}$。计算中用 $d_i=u(1-h_i)=a_i+2\sum_{j>i}a_j$，大参数时只用 $e^{-d_i}$，并比较 $1-H'_n(u)$ 与 $1-w$，避免溢出与相减丢位。

极小参数时，递推映射在 0 附近可先对两侧的对数余项开正平方根，得到导数非零的解析函数。展开得 $b=a_i-2a_i^2/3+O(a_i^3)$，所以 $p_i=1/n+(n+1-2i)u/(3n^2)+O(u^2)$。分割反转对应参数换号，因此极值的对数在原点取偶次展开。等长分割的 $h_i$ 方差为 $(1-n^{-2})/3$，进而

$$
I_n(w)=\frac{3w^2}{2(1-n^{-2})}+O(w^4).
$$

程序在 $w<10^{-9}$ 时保留首项。极大倾斜时某些权重会舍入到零。数值输出为浮点估计，不能用于判定极接近边界的严格符号。

| 候选时间为 0.1 与 2 秒时的目标正确率 | 状态数 | 连续分位必要预算 | 有限支撑必要预算 |
| ---: | ---: | ---: | ---: |
| 91% | 3 | 1.707269 | 1.833403 |
| 95% | 3 | 2.711231 | 2.838844 |
| 98% | 4 | 3.436621 | 3.507138 |
| 99% | 4 | 5.397465 | 5.467981 |
| 99.9% | 6 | 8.222110 | 8.253168 |

[测试](test_quantile.py)独立求解二元相对熵的导数方程，以 70 位十进制算术交叉比较。另检查原始两两重叠、随机分割、驻点、状态数单调性及接近 0 和 1 的输入。测试在计算机上运行，不代替连续参数的证明。

## 6　主计算器的公式核对

- [frontier.py](frontier.py) 的 gap 取 $x=\ln(\ell/s)$，再用 $rs=mx/(e^x-1)$ 与 $r\ell=rs+mx$。它计算两个泊松累积概率之差，符号与第 2 节一致。最少态数比较须用严格大于目标的上确界。
- finite_cost 的向右速率为 $r$，反向为 $\epsilon r$，初态在第 0 态，平衡权重正比于 $\epsilon^{m-i}$。于是成本为 $-m\ln\epsilon+\ln(1-\epsilon^{m+1})-\ln(1-\epsilon)$。两条链共用向右时钟，在首次反向尝试前演化相同，故两档判别差的总损失至多 $r\epsilon(s+\ell)$。
- copy_design 的每个对称位在两档的概率差为 $d_1/2$，其中 $d_1=e^{-\lambda s}-e^{-\lambda\ell}$，$\lambda=\ln(\ell/s)/(\ell-s)$。两档均值距中点各 $d_1/4$，因此误判率上界为 $e^{-M d_1^2/8}$。总离开率恒为 $M\lambda/2$，等先验平均跳数为 $M\lambda(s+\ell)/4$。
- common_bounds 用到的熵产生、短档时间重标和角度速率界见[资源推导](resource.md)。其中沿路径对 $\sqrt{\Lambda t}/t$ 积分得 $2\sqrt{\Lambda}(\sqrt\ell-\sqrt s)$，与最大离开率的下界相符。主计算器在极端二元参数下使用边界可行值近似。接近整数态数跳变或严格可行性边界时，应另作有向舍入复核。

本稿由同一工作环境中的 AI 另行推导。独立性指证明方法和数值检验路径，尚无外部同行评审或证明助手的形式化验证。
