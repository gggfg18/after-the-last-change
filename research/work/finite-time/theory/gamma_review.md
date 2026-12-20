# 单次末态读数的精确维数界

本次复核支持 Gamma 表示和无预算上确界。有限预算时，还能给出一个与状态数无关的相对折扣。全篇用自然对数，$\operatorname{TV}(p,q)=\tfrac12\|p-q\|_1$。

## 1　结论和适用范围

$n\ge2$，$0<s<\ell$。$L$ 是有限速率的行生成元，对正平衡分布 $\pi$ 满足详细平衡，可以有多个闭类。两种时长等可能，共用同一初态 $\mu$、生成元和末态读出机制。令 $P_t=e^{tL}$，$p_t=\mu P_t$，$d=n-1$。写 $A=(1+v)/2$，最优读出时 $v=\operatorname{TV}(p_s,p_\ell)$。令

$$
x_*=\frac{d\ln(\ell/s)}{\ell-s},\qquad
Q_d(y)=e^{-y}\sum_{k=0}^{d-1}\frac{y^k}{k!},\qquad
V_d=Q_d(sx_*)-Q_d(\ell x_*).
$$

无统一初态预算上限时，$n$ 态正确率的上确界恰为 $(1+V_d)/2$。每个符合条件的装置都严格低于此值。若给定 $B\ge D_{\rm KL}(\mu\Vert\pi)$，则第 5 节给出

$$
v\le V_d\inf_{u>0}\frac{B+\ln(\sinh u/u)}{u}
\le V_d(1-2e^{-1-B}).
$$

这条预算上界不声称最优。它也不能直接决定严格胜过同预算最佳两态钟的起始预算。

## 2　从被杀链到 Gamma 信道

对非空状态子集 $U$，记 $L_U$ 为原矩阵的主子阵。**保留原对角元**，跳出 $U$ 即被杀。令 $R_U(w)=(wI-L_U)^{-1}$，$w>0$。若 $i,j\in U$ 且 $i\ne j$，按第一行列 $i$ 取 Schur 补得

$$
R_U(w)_{ij}=R_U(w)_{ii}\sum_{k\in U\setminus\{i\}}
L_{ik}R_{U\setminus\{i\}}(w)_{kj}.
$$

递归时一旦首点等于终点，就只保留该对角元。于是每条不重复路径若有 $k$ 个顶点，就贡献 $k-1$ 个速率的乘积和 $k$ 个对角预解式因子，$1\le k\le n$。无路径时为零。

由详细平衡，$-L$ 经 $\mathrm{diag}(\sqrt\pi)$ 相似变换为实对称半正定矩阵。各主子阵也半正定，且对角相似变换不改预解式对角元。因此每个对角因子都是 $\sum_\alpha c_\alpha/(w+\lambda_\alpha)$，其中 $c_\alpha\ge0$，$\sum c_\alpha=1$，$\lambda_\alpha\ge0$。重根和零根都允许。

全矩阵预解式是 $P_t$ 对 $t$ 的拉普拉斯变换。展开上述有限乘积并反变换，各项都是非负常数乘以下式

$$
(e^{-\lambda_1\cdot}*\cdots *e^{-\lambda_k\cdot})(t)
=t^{k-1}\int_{\Delta_{k-1}}
e^{-t\sum_{a=1}^k \lambda_a u_a}\,du_1\cdots du_{k-1}.
$$

这里 $u_k=1-\sum_{a<k}u_a$，所有坐标非负。测度是前 $k-1$ 个坐标的 Lebesgue 测度，总质量 $1/(k-1)!$。$k=1$ 取单位点质量。

除以 $t^d$ 后的额外因子为 $t^{-(n-k)}$。当 $k=n$ 时它是单位质量 $\delta_0$ 的拉普拉斯变换，当 $k<n$ 时对应 $z^{n-k-1}dz/(n-k-1)!$。非负测度卷积仍非负，故存在正测度 $\nu_{ij}$ 使

$$
t^{-d}P_t(i,j)=\int_{[0,\infty)} e^{-tz}\nu_{ij}(dz).
$$

对每个 $i$，各列测度之和的变换是 $t^{-d}$，所以其和等于 $\eta(dz)=z^{d-1}dz/(d-1)!$。若担心测度总质量无穷，可先乘 $e^{-z}$ 后用有限测度的变换唯一性。由 $\nu_{ij}\le\eta$，取 $K_z(i,j)=d\nu_{ij}/d\eta$，统一处理有限多个零测集可使每行和为一。于是

$$
P_t=\int_0^\infty K_z\,\frac{t^d z^{d-1}e^{-tz}}{(d-1)!}\,dz .
$$

Gamma 的形状为 $d$、**速率为 $t$**。核 $K_z$ 与实际时刻无关，也与初态无关。核作用在原始状态上。给定初态以后，$z$ 到末态的条件分布才是 $\mu K_z$。

### 另一个独立核验

同一路径上的对角预解式乘积由余子式公式连乘消去中间项，得到 $\det(wI-L_{U_{\rm rest}})/\det(wI-L)$。设全谱升序为 $\lambda_1,\ldots,\lambda_n$，余下 $m=n-k$ 个顶点的主子阵谱升序为 $\theta_1,\ldots,\theta_m$。主子阵交错给出 $\theta_a\ge\lambda_a$，故比值等于

$$
\prod_{a=1}^m\left(1+\frac{\theta_a-\lambda_a}{w+\lambda_a}\right)
\prod_{a=m+1}^n\frac1{w+\lambda_a}.
$$

仍得到至多 $n$ 个指数核的非负卷积展开。这个检验不需要对不同速率做部分分式分解。

## 3　明确写出随机核

令 $E_\lambda$ 是 $-L$ 在 $L^2(\pi)$ 上的正交谱投影。用 $P_t=\sum_\lambda e^{-t\lambda}E_\lambda$ 对比测度即可得到

$$
K_z=\sum_\lambda \mathbf 1_{\lambda<z}(1-\lambda/z)^{d-1}E_\lambda,\qquad z>0.
$$

$n=2$ 时直接把系数定义为 $\mathbf 1_{\lambda<z}$。在有限个谱点的选择不影响积分。该显式公式本身仅保证半正定和行和为一，逐项非负已由第 2 节证明。所有 $K_z$ 共享 $\pi$，可逆、半正定、相互交换。若链可约，包含 $i$ 的闭类为 $C_i$，则

$$
K_z(i,i)\ge E_0(i,i)=\frac{\pi_i}{\pi(C_i)}\ge\pi_i.
$$

这里用到每个正交投影的对角元非负。核之间的谱序单调不意味着每个矩阵元都随 $z$ 单调。

## 4　最优值、严格性和最小态数

两个 Gamma 密度之比随 $z$ 严格单调，在 $x_*$ 相交。小于 $x_*$ 判长，大于它判短。由数据处理，$v\le V_d$。每个 $z$ 的末态分布 $\mu K_z$ 都含有共同子概率向量 $(\mu_i\pi_i)_i$。去掉它再归一，得到

$$
v\le(1-\textstyle\sum_i\mu_i\pi_i)V_d<V_d .
$$

若给定预算，由 Jensen 不等式，

$$
\sum_i\mu_i\pi_i\ge\exp\big(\textstyle\sum_i\mu_i\ln\pi_i\big)
=\exp[-D_{\rm KL}(\mu\Vert\pi)-H(\mu)]\ge e^{-B}/n .
$$

取路径 $1\to2\to\cdots\to n$，各向右速率均为 $x_*$，初态为 1。先考虑向左速率为零的极限。到达 $n$ 的时间是 $d$ 个独立 $\mathrm{Exp}(x_*)$ 之和，读到 $n$ 判长，恰得 $V_d$。再把每条向左速率改为 $\epsilon x_*$，$\epsilon>0$，则平衡权重为 $\epsilon^{n-i}$。矩阵指数连续，令 $\epsilon\downarrow0$ 即逼近上界。此序列的初态成本发散，故这里只确定无统一预算时的上确界。

对 $1/2<A_0<1$，达到至少 $A_0$ 所需的最少状态数为

$$
\min\{n\ge2:(1+V_{n-1})/2>A_0\}.
$$

严格号不能改为非严格号。$V_d\to1$ 可由 Gamma 变量除以 $d$ 分别依概率趋于 $1/s$ 和 $1/\ell$ 看出。若需严格单调性，把形状 $d$ 的 Gamma 观察等价地扩充成 $d$ 个独立指数观察，给定总和后的比例分布与速率无关。多一个指数观察严格改善总变差，因为先前总和小于旧阈值时，两种似然比的乘积随新增观察值可落在 1 的两侧，积分三角不等式在正测度集合上严格。$A_0=1/2$ 可用单态，$A_0=1$ 无有限解。

例，$s=0.1$、$\ell=2$ 时，二、三、四态的上确界依次约为 90.57125%、97.31338%、99.16379%。

## 5　去掉预算折扣中的状态数因子

记两个 Gamma 密度为 $h_s,h_\ell$，置

$$
R=V_d^{-1}\int K_z(h_s-h_\ell)_+(z)\,dz,\qquad
S=V_d^{-1}\int K_z(h_\ell-h_s)_+(z)\,dz .
$$

它们都是可逆随机矩阵，且是同一个自伴算子的非负谱函数。因此 $W=RS$ 仍可逆、半正定，且 $W\mathbf1=\mathbf1$。令 $f_i=\mu_i/\pi_i$，则

$$
v/V_d\le\operatorname{TV}(\mu R,\mu S)
=1-\sum_k\pi_k\min((Rf)_k,(Sf)_k).
$$

给定 $k$，按 $R_{k\cdot},S_{k\cdot}$ 分别独立抽取 $I,J$。由最小值的凹性，重叠项至少为 $\mathbb E[\min(f_I,f_J)]$。再按 $\pi$ 抽 $k$，联合权重是 $\pi_i W_{ij}$。写 $u_r=\mathbf1_{\{f\ge r\}}$。对最小值逐层积分，且用 $W$ 在常数正交补上半正定，得

$$
\sum_{i,j}\pi_iW_{ij}\min(f_i,f_j)
=\int_0^\infty\langle u_r,Wu_r\rangle_\pi\,dr
\ge \int_0^\infty(\mathbb E_\pi u_r)^2\,dr
=\sum_{i,j}\pi_i\pi_j\min(f_i,f_j).
$$

将 $f$ 按 $\pi$ 权重升序排成 $[0,1]$ 上的分位函数 $F$。此时 $\int F=1$、$\int F\ln F=D_{\rm KL}(\mu\Vert\pi)\le B$。两个独立均匀变量的较小者密度为 $2(1-x)$，故

$$
v/V_d\le 1-2\int_0^1(1-x)F(x)\,dx=\int_0^1(2x-1)F(x)\,dx.
$$

对密度 $F$ 和正比于 $e^{u(2x-1)}$ 的密度使用相对熵非负，就得第 1 节的下确界公式。再取 $u=e^{B+1}/2$ 并用 $\sinh u< e^u/2$ 得 $v/V_d\le1-2e^{-B-1}$。当 $B=0$ 时令 $u\downarrow0$ 即得 $v=0$。显式折扣 $2/e$ 对所有 $n\ge2$ 都大于 $1/n$。

## 6　相关文献和新颖性边界

- [Giscard、Thwaite 和 Jaksch，定理 3.2](https://arxiv.org/pdf/1112.1588#page=7) 给出矩阵逆的路径求和表示。第 2 节的逐点删除属于这一既有方法。
- [Micchelli 和 Willoughby，1979](https://doi.org/10.1016/0024-3795%2879%2990098-3) 的矩阵函数保正定理可参照 [Guillot、Khare 和 Rajaratnam，定理 2.1](https://arxiv.org/pdf/1303.4701#page=2)。它也能解释第 3 节的核为什么逐项非负。将对称化的 $L$ 加上充分大的 $cI$ 得双非负矩阵，再用非负函数 $(x-c+z)_+^{n-2}/z^{n-2}$。对 $n\ge3$，将截断幂与非负光滑核卷积后，直到 $n-1$ 阶的导数都非负，取极限即可。$n=2$ 用直接谱投影处理。
- [Miclo，2010](https://doi.org/10.1051/ps:2008037) 研究吸收时间的指数和混合。[Avena 和 Gaudillière](https://doi.org/10.1007/s10959-017-0771-3) 给出相关谱多项式保正性质的概率解释。吸收时间和固定时刻的末态实验需分开陈述。

本轮检索未核实到上述固定末态 Gamma 信道、精确二选一上确界和第 5 节预算折扣的完整同述。检索范围有限，不能据此宣布首创。
