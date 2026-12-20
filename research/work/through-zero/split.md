# B　停住后还有哪些场能变化

## B1　只撤去普通解逼近的要求

**重返 DG08、DG24–27、DG35、DG57–64。** 仍用 DG33、DG37 的作用量参数与完整过去。未来不要求空间对称，也不以可逆解能否逼近来筛选。判定目标是两件事。停住时哪些量确实受方程固定？其余的量能否强制这些固定量以后走上另一条轨迹？

在 $M=\mathbb R\times S^3$ 取光滑解。每个 $t$ 截面诱导的 $h$ 正定。用未来单位内部法向 $u$ 分解 $e(\partial_t)=Nu+e(\beta)$，其中 $\beta$ 切于截面，要求 $N\ge0$。空间像正定，故这些量跨越 $N=0$ 仍光滑。沿 $\partial_t-\beta$ 输运空间坐标，紧致性保证任何有限标签窗上都可做。用无旋转的洛伦兹推动把 $u$ 送到第零轴，再沿这组坐标线解旋转方程。可使
$$
 e^0=Ndt,\qquad e^i=E^i_a\,dx^a,\qquad \omega_t^{ij}=0 .
$$
过去已在此规范，所有变换可在那里取恒等。以下用 $a,b$ 表示空间坐标指标，$i,j,k$ 表示正交空间指标，$e_i$ 为 $E^i$ 的空间对偶架。记 $\Omega=E^1\wedge E^2\wedge E^3$，$\epsilon_{ijk}=\epsilon_{0ijk}$，$Z=\{N=0\}$。$Z^\circ$ 中 $\partial_t$ 在四标架的核里。没有给这条线规定一秒有多长。

## B2　直接用完整场方程

引用 DG24，取 $\eta=\operatorname{diag}(-1,1,1,1)$、$\epsilon_{0123}=1$、$\kappa=1$、势为零、$\Lambda=9/4$。为免和空间余标架混淆，将旧稿的三形式 $E_I$ 改记为 $\Sigma_I=\epsilon_{IJKL}e^J\wedge e^K\wedge e^L/6$。记 $V=e^0\wedge\Omega$，$J=\pi^I\Sigma_I$。独立变分所得方程为
$$
 \pi_I V+d\phi\wedge\Sigma_I=0,\qquad dJ=0,\qquad
 e^I\wedge T^J-e^J\wedge T^I=0 ,
$$
$$
 \mathcal G_I=\tfrac12\epsilon_{IJKL}e^J\wedge F^{KL}-\Lambda\Sigma_I+\tau_I=0 ,
 \qquad
 \tau_I=\tfrac12\epsilon_{IJKL}\pi^L e^J\wedge e^K\wedge d\phi+
 \tfrac12\pi^2\Sigma_I .
$$
其中 $T^I=de^I+\omega^I{}_J\wedge e^J$，$F^{IJ}=d\omega^{IJ}+\omega^I{}_K\wedge\omega^{KJ}$。与 [Kaul 第 II.B 节，式 25–47](https://arxiv.org/pdf/1803.06147#page=7) 的秩三分解可逐项对照。以下保留一般的空间联络分量，不采用该文式 48 的特殊解。要另外处理跨秩的光滑拼接与共同过去。

令 $p=\pi^0$、$q_i=e_i\phi$、$v_i=\pi^i+q_i$。第一式直接给出
$$
 \partial_t\phi=Np,\qquad Nv_i=0 .
$$
在 $N>0$ 处 $T=0$，$v=0$，按 DG24 即得 $\operatorname{Ric}(g)=\Lambda g+d\phi\otimes d\phi$ 与 $\square_g\phi=0$。以下只在此开集使用四维逆度规。

## B3　把联络分成两块对称矩阵

设 $\Gamma^{ij}$ 为 $E^i$ 的三维无扭率联络，沿 $dt$ 的系数取零。写
$$
 \omega^{0i}=\alpha_i dt+K^i,\quad K^i=K_{ij}E^j,\qquad
 \omega^{ij}=\Gamma^{ij}+C^{ij},\quad C^{ij}=\epsilon_{ijk}b^k,\quad b^k=B_{kl}E^l .
$$
在 $Z^\circ$，用 DG08 对联络方程的代数结论得 $\alpha_i=0,\ \partial_t E^i=0$，该步与物质无关。空间方程 $E^i\wedge T^0=0$ 给出 $K_{ij}=K_{ji}$。由
$$
 E^i\wedge T^j=(B_{ij}-\delta_{ij}\operatorname{tr}B)\Omega
$$
得 $B_{ij}=B_{ji}$。在 $N>0$，直接展开 $T=0$ 得 $K$ 对称，$B=0$，$\alpha_i=e_i N$，$\partial_t E^i=NK^i$。这里 $T^0$ 的时间部分为 $dt\wedge(\alpha_i E^i-d_xN)$。由于 $\{N>0\}\cup Z^\circ$ 稠密，合得全域恒等式
$$
 \alpha_i=e_iN,\qquad \partial_t E^i=NK^i,\qquad
 K=K^{\mathsf T},\qquad B=B^{\mathsf T},\qquad NB=0 .
$$
在 $Z^\circ$，$T$ 为零恰好要求 $B=0$。确实，前一式给出 $B=(\operatorname{tr}B)I_3$，再取迹即得。$B,v$ 可以在 $Z^\circ$ 非零，在 $\partial Z$ 则连同各阶导数都为零，因为它们在正规开集恒零。

## B4　物质和联络中被固定的量

在 $Z^\circ$，$J=p\Omega$，故 $\partial_t p=0$。由 B2、B3，$\partial_t\phi=0$，$\partial_t q_i=0$。代入源项得
$$
 \tau_0=\tfrac12(-p^2-|q|^2+|v|^2)\Omega,\qquad
 \tau_i=-p q_i\Omega .
$$
特别是全部源均没有 $dt$ 分量。收缩 $\mathcal G_i$ 得 $\epsilon_{ijk}E^j\wedge\partial_t K^k=0$。借 DG08 的三维代数引理，有 $\partial_t K^i=0$，故 $\partial_t K_{ij}=0$。这解释了有物质时仍然可以使用该引理的原因。$\partial_t\Gamma^{ij}=0$ 也随 $E^i$ 的冻结成立。

于是 **$E,K,\phi,p$ 及它们的所有空间导数在秩三开集沿核不变**。尚未固定的部分只有 $B,v$。接下来检查它们出现在几条方程中。

## B5　逐项消去导数和交叉项

记 $D_\Gamma$ 为空间协变外微分，$R^{ij}(\Gamma)$ 为空间曲率形式，$Q(A)=(\operatorname{tr}A)^2-\operatorname{tr}(A^2)$。在 $Z^\circ$ 有
$$
 F^{0i}=D_\Gamma K^i+C^{ij}\wedge K^j,\qquad
 F^{ij}=R^{ij}(\Gamma)+K^i\wedge K^j-b^i\wedge b^j+
 \epsilon_{ijk}(D_\Gamma b^k+dt\wedge\partial_t b^k).
$$
$\mathcal G_0$ 中线性于 $b$ 的部分是 $-d(\sum_i E^i\wedge b^i)$，因 $B$ 对称恒零，连 $\partial_t B$ 的项也消失。$\mathcal G_i$ 中交叉项为
$$
 \epsilon_{ijk}E^j\wedge C^{k\ell}\wedge K^\ell
 =\sum_j E^j\wedge b^j\wedge K^i-\sum_j E^j\wedge b^i\wedge K^j=0 .
$$
用到 $\sum_j E^j\wedge K^j=0$。二次项 $\epsilon_{ijk}E^i\wedge b^j\wedge b^k=Q(B)\Omega$，$K$ 同理。故所有余式为
$$
 \begin{aligned}
 2\mathcal G_0&=\left[\mathcal H-Q(B)+|v|^2\right]\Omega ,\\
 \mathcal H&=R(h)+Q(K)-2\Lambda-p^2-|q|^2 ,\\
 \mathcal G_i&=\left[\nabla^j K_{ji}-\nabla_i\operatorname{tr}K-p q_i\right]\Omega .
 \end{aligned}
$$
这里 $\nabla$ 为 $h$ 的协变导数。例如在一点的空间正规标架中，最后一式的几何系数就是 $\epsilon_{ijk}\epsilon_{jab}\nabla_a K_{kb}$，其中 $a,b$ 临时取正交分量。秩三开集内的计算覆盖所有含 $dt$ 与不含 $dt$ 的分量。

## B6　共同过去消去一个积分常数

$\mathcal H$ 只由 B4 中不变的量和空间导数组成，故在 $Z^\circ$ 有 $\partial_t\mathcal H=0$。在 $N>0$，取 B2 中 $\mathcal G_I$ 的截面限制，B5 的空间计算仍成立，此时 $B=v=0$，故 $\mathcal H=0$。于是光滑函数 $\partial_t\mathcal H$ 在稠密开集为零，处处为零。每条固定 $x$ 的坐标线都经过共同的正规过去，故全域 $\mathcal H=0$。动量约束在两类开集都成立，亦延至全域。

所以剩余条件精确为
$$
 \boxed{\quad Q(B)=|v|^2,\qquad B=B^{\mathsf T},\qquad NB=Nv=0 .\quad}
$$
不需要给 $Z$ 的边界规定分段光滑性，也不要求每个退化开块都有一张统一的初始面。若宇宙从一开始处处退化，就少了把 $\mathcal H$ 定为零的依据。若再取完全各向同性，$v=0$ 且 $B=bI_3$，上式给 $6b^2=0$，恢复 DG35。放开对称性后，$B=bI_3,\ v=\sqrt6\,b\,w$ 对任意光滑空间单位向量 $w$ 都满足代数关系。还可取 $B=b\,ww^{\mathsf T},\ v=0$。两例都要求 $b$ 在正规区恒零。

## B7　跨越零集的演化式

写 $K_{ab}=K_{ij}E^i_aE^j_b$，这里的正号约定给 $\partial_t h=2NK$。坐标分量满足
$$
 \begin{aligned}
 \partial_t K_{ab}
 &=\nabla_a\nabla_b N+N\left[-R_{ab}(h)-(\operatorname{tr}K)K_{ab}
       +2K_{ac}K^c{}_b+\Lambda h_{ab}+\partial_a\phi\,\partial_b\phi\right],\\
 \partial_t p&=\nabla^aN\,\partial_a\phi+N(\Delta_h\phi-p\operatorname{tr}K).
 \end{aligned}
$$
为核对符号，在 $N>0$ 由 $g=-N^2dt^2+h$ 得混合 Christoffel 系数 $\Gamma^t_{ab}=K_{ab}/N$、$\Gamma^a_{tb}=NK^a{}_b$、$\Gamma^t_{ta}=\partial_aN/N$、$\Gamma^a_{tt}=N\nabla^aN$。代入得
$$
 R_{ab}(g)=R_{ab}(h)+(\partial_t K_{ab}-\nabla_a\nabla_b N)/N+
 (\operatorname{tr}K)K_{ab}-2K_{ac}K^c{}_b .
$$
波动方程写成 $\partial_t(\sqrt{\det h}\,p)=\partial_a(\sqrt{\det h}\,N\nabla^a\phi)$。故正规区上两条演化式成立。在 $Z^\circ$，两式各项均为零。由连续性覆盖其余点。即使 $N=0$，边界点也不能随意把 $\nabla_a\nabla_bN$ 删去。此论证给出现有光滑解的必要恒等式，未借这些坐标演化式直接断言退化问题的唯一性。

## B8　保留过去的全部痕迹，仍可让额外场退去

给定本章的一份解。固定 $E,N,K,\phi,p$，依 B3 和 $\pi^i=-q_i+v_i$ 重建联络和辅助向量。**恰好可以换入任意光滑、满足 B6 方框的 $B,v$。** 必要性已经证明。充分性在正规区由原解不变成立，在 $Z^\circ$ 逐项用 B2–5 反推即可，余点用场方程的连续性。特别可同时作
$$
 (B,v)\longmapsto (\theta B,\theta v)
$$
其中 $\theta(t,x)$ 为任意光滑实函数。选 $\theta=1$ 直到指定有限截面之后，再平滑降到零，则此前全部场保持原样。另取全程 $\theta=0$，给出同一 $E,N,K,\phi,p$ 对应的无扭率解。这两种选择的用途不同。后者供推导其余量的限制，前者用于接出保留既有历史的未来。

这是对允许解的陈述。它没有提供一名能操纵 $\theta$ 的实验者，也没有把变化着的 $B,v$ 自动判成规范冗余。若更换 DG28 的相互作用，B4 的源项和守恒式就须重算。
