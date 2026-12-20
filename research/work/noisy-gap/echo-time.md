# H　要把旧等待读回来，还得再等多久？

**重返 [本版 D7、D9、D10](exact-end.md)。** D7 允许回来后继续任意长的有限实验。D10 已给出一种花三倍时间的回声。现在给归来后的额外固有时一个硬上限，允许实验者依据已有读数选择后续操作。先求开始获得优势的准确门槛，再问预算成比例增长时能有多准。

## H1　固有时花在哪些步骤上？

候选等待为 $t,t'=t+\Delta$，等可能，$t\ge T,\ \Delta>0$。本篇中 $T$ 是 D2 的紧支撑宽度。未知等待前只准备输入和辅助。回来后允许任意有限维惰性辅助、瞬时局部操作、对局部测量结果反馈，以及让原来的钟与同一个环境继续演化。每条分支的额外等待之和至多为 $L$。所有时长选择都来自已知候选和已有记录，不输入真值。允许任意有限步、有限分支的实验，再取最佳成功率的上确界。没有把物理脉冲和记忆维持的能量计入 $L$。

两种静态环境下，条件于频率，任意分支都可展开成路径振幅之和。固定全部结果和 Kraus 下标后，每段长度 $s_i$ 确定。D7 的两条路径只相差频率 $\omega$，去掉此分支的公共相位，振幅是若干 $e^{-iu\omega}$ 的和，其中 $u$ 为在第一个能级上度过的总时间，$0\le u\le L$。D10 去掉公共相位后为 $e^{-i q\cdot\omega}$，$q_j\ge0$ 是各个 Bell 路径上度过的时间，$\sum q_j\le L$。分支概率或效果的每一项来自两条路径的相位差。因此每个频率变量的系数都落在 $[-L,L]$。经典分支之间只相加概率，量子控制则已包括在每段间的共同局部操作中。

D10 的 Bell 标签随时可以重新选择，也可以保持叠加。上面的展开只在自由演化中插入一次谱分解，未作实际读出。

## H2　第一次能超过随机猜测的时刻

记两种静态模型各自的最优成功率为 $P^*(L)$。有精确结论
$$
 \boxed{P^*(L)=1/2\quad\Longleftrightarrow\quad L\le t-T.} \tag{H1}
$$

**上界。** 旧等待的对角项与候选无关。D7 的非对角项要乘 $e^{\pm it\omega}$ 或 $e^{\pm it'\omega}$。若 $t-L\ge T$，由 H1 再多的操作也只能把频率系数移到绝对值至少 $T$ 之处，平均一律为零。D10 的交叉项在两坐标上各带 $\pm t$ 或 $\pm t'$，独立平均后也消失。只用了 $c_T$ 在端点及其外侧严格为零。

**可达性。** 当 $L>t-T$，取 $s=t-T+\epsilon\le L$，其中 $0<\epsilon<\min(T,\Delta)$。D7 用等幅输入，归来时翻转，等 $s$ 再读 $X$。第一次候选使均值为 $c_T(T-\epsilon)>0$，第二次为零，正确率为 $1/2+c_T(T-\epsilon)/4$。

D10 用 $X$ 正本征态作系统输入，环境比特固定为 $|0\rangle$。归来后对系统做 $X$，等 $s$ 再做 $X$。两段的相位在 Bell 基中对角，第二段由 $X$ 置换标签。读系统的 $X$ 只取被置换的两两配对之间的相干。每对相干恰乘 $c_T(t-s)^2$ 或 $c_T(t'-s)^2$，因相对相位的两个频率系数为 $\pm(t-s)$ 或 $\pm(t'-s)$。故正确率至少 $1/2+c_T(T-\epsilon)^2/4$。

所以上式分界点是能获得正优势的预算下确界，恰好给到分界点还不够。D9 则对所有有限 $L$ 都只能猜，虽然它的全部单次通道与 D10 完全相同。

## H3　单比特的精确阶梯

以下先取 D7。令 $t'=rt,\ L=\lambda t$，其中 $r>1,\ \lambda\ge0$ 固定。定义有限整数集
$$
 J=\{j\in\mathbb Z:|1+j(r-1)|\le\lambda\}.
$$
对支撑在 $J$ 上的三角多项式 $g(\theta)=\sum_{j\in J}g_j e^{ij\theta}$，缺失的系数取零。则对一切充分大的 $t$，
$$
 \boxed{P^*(\lambda t)=\tfrac12+\tfrac14
 \max_{\|g\|_\infty\le1}|g_0-g_1|.} \tag{H2}
$$
充分条件为 $\Delta\ge T$ 且对每个 $j\notin J$ 都有 $|t+j\Delta|\ge L+T$。固定 $r,\lambda$ 时集合外最近的正差距乘 $t$ 即可超过 $T$。这给出有限维极值问题，随预算只在整数谱进入时才可能跳变。

**上界。** 将输入纯化为 $\sqrt p\,|0,u\rangle+\sqrt{1-p}\,|1,v\rangle$，两个辅助向量归一。固定 $\omega$，返回后的某个报告事件给一个效果 $0\le F(\omega)\le I$。令
$$
 f(\omega)=2\langle1,v|F(\omega)|0,u\rangle .
$$
因 $2F-I$ 是压缩算符且两输入方向正交，有 $|f|\le1$。两候选事件概率之差为
$$
 \sqrt{p(1-p)}\operatorname{Re}\mathbb E
 [(e^{-it\omega}-e^{-it'\omega})f(\omega)] .
$$
令 $\theta=\Delta\omega\bmod 2\pi$，由 D7 它均匀分布。取条件平均
$$
 g(\theta)=\mathbb E[e^{-it\omega}f(\omega)\mid\theta].
$$
其第 $j$ 个傅里叶系数为 $\mathbb E[e^{-i(t+j\Delta)\omega}f(\omega)]$。由 H1 和充分条件，$j\notin J$ 时系数为零。因此它几乎处处等于一个有界三角多项式，连续代表仍满足上界。取 $p=1/2$ 所给的最大系数，再将事件概率之差的一半加到 $1/2$，得 (H2) 上界。有限个系数各有界，可行域闭，最大值存在。

## H4　每个可行多项式都能用足额以内的等待实现

$J$ 为空时平凡。否则令 $a=\min J,\ b=\max J,\ n=b-a,\ \kappa=t+(a+b)\Delta/2$。欲实现
$$
 f(\omega)=e^{it\omega}g(\Delta\omega)=e^{i\kappa\omega}h(z),\quad
 z=e^{i\Delta\omega/2},\quad h(z)=\sum_{j=a}^b g_j z^{2j-a-b}.
$$
$h$ 的 Laurent 次数至多 $n$。第一因子可用长度 $|\kappa|$ 的额外等待，必要时前后做 $X$ 调整相位方向。该等待紧接未知等待，先于下面的电路。

对单位圆上的效果
$$
 E(z)=\tfrac12\begin{pmatrix}1&\overline{h(z)}\\h(z)&1\end{pmatrix}
$$
及其补效果分别用 [Dritschel 与 Rovnyak，算符 Fejér–Riesz 定理 2.1](https://arxiv.org/pdf/0903.3639#page=4)，得到 $E=M^\dagger M,\ I-E=N^\dagger N$，其中 $M,N$ 是次数至多 $n$ 的普通矩阵多项式。允许半正定，因而包含 $|h|=1$ 的情况。把二者上下叠成 $A(z)$，满足 $A^\dagger A=I$。实施这个等距嵌入再测是否位于上部空间，就实现了 $E$。

写 $A=\sum_{j=0}^n A_j z^j$，$n>0$ 时 $A_n^\dagger A_0=0$。令 $P$ 投影到 $A_n$ 值域，$(I-P+z^{-1}P)A$ 无负次项且最高次已消去。重复即把 $A$ 写成至多 $n$ 个因子 $I-P+zP$ 乘常等距映射。每个因子可用固定基变换将 $P$ 和其正交补分别放在原比特的两个能级，辅助空间够大即可，等 $\Delta/2$ 后撤回。相对相位为 $z$，公共相位不影响结果。总额外等待至多
$$
 |\kappa|+n\Delta/2=\max(|t+a\Delta|,|t+b\Delta|)\le L .
$$
常相位可使 $g_0-g_1$ 为实非负。以等幅输入得到 (H2) 的下界。这些电路无需知道 $\omega$。

## H5　几处可以直接算出的高度

由 (H2)，充分晚时有
$$
 \begin{array}{c|c}
 0\le\lambda<1& P^*=1/2\\
 1\le\lambda<r& P^*=3/4\\
 \lambda\ge r& 1/2+1/(2\sqrt3)\le P^*<1/2+1/\pi .
 \end{array}
$$
第二行只有 $g_0$ 贡献，常函数已经最好。第三行中固定有限支撑时，最大值严格小于 $\int |1-e^{-i\theta}|\,d\theta/(2\pi)=4/\pi$。若取等，则连续多项式的相位必须几乎处处抵消 $1-e^{-i\theta}$ 的相位，原点两侧的极限却相反。

第三行还有一个**精确平台**。$\lambda\ge r$ 时 $-1,0,1$ 都在 $J$ 中。取
$$
 g(\theta)=\frac{e^{-i\theta}+4-2e^{i\theta}}{3\sqrt3},
 \qquad |g(\theta)|^2=1-\frac{8}{27}(\cos\theta+1/2)^2 .
$$
它给出 $|g_0-g_1|=2/\sqrt3$。若 $r>3$ 且 $r\le\lambda<2r-3$，恰有 $J=\{-1,0,1\}$。在三个三次单位根上做等权平均可完全还原这三个系数，故
$$
 |g_0-g_1|\le\frac13\sum_{j=0}^2|1-e^{-2\pi i j/3}|=2/\sqrt3 .
$$
这段的最优正确率恰为 $1/2+1/(2\sqrt3)$，约为 $78.87\%$。

随 $\lambda\to\infty$，取理想相位函数与归一化 Fejér 核
$$
 K_m(\theta)=\frac{1}{m+1}\left|\sum_{j=0}^{m}e^{ij\theta}\right|^2
$$
作圆卷积。若 $[-m,m]\subseteq J$，卷积结果仍有模上界一，零阶不变，一阶乘以 $m/(m+1)$。因理想函数的零阶和一阶分别为 $2/\pi,-2/\pi$，正确率离 D7 的无期限上界至多 $1/[2\pi(m+1)]$。这说明追加等待时间的作用，也表明只看一次回声可能遗漏后续仍能获得的优势。

## H6　四条路径能同时对齐几条？

以下改用 D10。若 $\lambda<r$，则对所有充分大的 $t$ 有
$$
 \boxed{P^*(\lambda t)=1-\frac1{2m},\qquad
 m=\min(4,1+\lfloor\lambda\rfloor).} \tag{H3}
$$
所以 $1/2,\ 3/4,\ 5/6,\ 7/8$ 四个平台依次从 $\lambda=0,1,2,3$ 开始，只取满足 $\lambda<r$ 的部分。这次即使允许反馈也无更早的跳变。

**上界。** 对较晚候选，$t'-L\ge T$ 后，所有不同初始 Bell 标签间的交叉项均消失。对一条固定结果分支，较早候选的总路径频率向量为
$$
 u=t e_j+q,\qquad q_l\ge0,\qquad \sum_l q_l\le L .
$$
其中 $e_j$ 是第 $j$ 个坐标向量。给每条路径附上函数 $\prod_l f_T(x_l-u_l)$。两函数的 $L^2$ 内积正好是对应相位差的平均 $\prod_l c_T(u_l-u_l')$。所以该分支的概率可写为
$$
 P=\int\left\|\sum_{j=1}^4 v_j(x)\right\|^2dx,
 \qquad Q=\int\sum_{j=1}^4\|v_j(x)\|^2dx .
$$
$v_j$ 是初始标签为 $j$ 的所有路径向量乘上述函数的和。第二式使用了较晚候选在同一初始标签内部的相位差与较早候选相同，因此可以复用同一个 $v_j$。

某个 $v_j(x)$ 非零要求 $x_j\ge t$，所有 $x_l\ge0$，且 $\sum_l x_l\le t+L+4T$。对充分大的 $t$，任一点同时非零的标签至多 $m$ 个。Cauchy 不等式给 $P\le m Q$，逐分支相加对任意事件仍成立。于是 $P(A)-Q(A)\le1-1/m$，补事件给反向，得到上界。

## H7　三条路径的回声可以只用两个时段

下面的构造一次给出 (H3) 的四种下界，并可推广到 $\lambda\ge r$。用二元对 $j=(x_j,z_j)$ 标记 Bell 态，按位模二相加。令 $\sigma_j=X^{x_j} Z^{z_j}$，$|j\rangle_{SB}=(\sigma_j\otimes I)|\Omega\rangle_{SB}$。$B$ 初态为 $|0\rangle$，$S,R$ 取最大纠缠。未知等待 $s$ 后，忽略公共相位，给定频率的联合态为
$$
 \tfrac12\sum_j e^{-is\omega_j}|j\rangle_{SB}|x_j\rangle_R .
$$
这正是将 $|\Omega\rangle_{SR}|0\rangle_B$ 在 Bell 基展开的结果。

**把相位保存在本地标签中。** 另制备四维等幅叠加 $2^{-1}\sum_g|g\rangle_G$，受 $g$ 控制在 $S$ 上做 $\sigma_g$。因 $\sigma_g\sigma_j=(-1)^{z_g x_j}\sigma_{g+j}$，该符号可由 $G,R$ 的受控相位消除。再将 $R$ 的位异或 $x_g$，令 $k=j+g$，联合态成为
$$
 \tfrac12\sum_k |k\rangle_{SB}|x_k\rangle_R
 \otimes\left(\tfrac12\sum_g e^{-is\omega_{k+g}}|g\rangle_G\right).
$$
以后不必测 $k$。给定这一正交分支，在任一本地标签 $l$ 的控制下，对 $S$ 作 $\sigma_l$，等 $u$，撤回该门。分支 $k$ 被恢复，得到相位 $e^{-iu\omega_{k+l}}$，省略公共相位。因 $k$ 始终恢复，最后只测本地寄存器的概率等于四个分支的平均。

**对齐。** 对每个 $g$，等幅制备标签集合 $A$，遍历所有含 $g$ 的 $m$ 元子集。对 $A\setminus\{g\}$ 的每个标签按固定顺序调用一次长 $t$ 的上述操作，总额外时间 $(m-1)t$。若 $s=t$，总相位只依赖 $k,A$，与 $g\in A$ 无关。若 $s=t'$，另有因子 $e^{-i\Delta\omega_{k+g}}$。测量 $A$ 后，检测 $G$ 是否为 $A$ 上等幅同相叠加。较早候选必命中，较晚候选在 $\Delta\ge T$ 时平均命中率为 $1/m$，因为不同 $g$ 的附加相位平均相消，而每个 $A$ 出现的概率与频率无关。故正确率为 $1-1/(2m)$。特别地，$m=3$ 正好用两段 $t$，得到 $5/6$。

## H8　两个候选都能在归来后重做时

若 $\lambda\ge r$，晚端也能产生回声，H6 的去交叉步骤可能失效。H7 的下界依旧成立。设 $\theta_j$ 是四个独立均匀圆角，定义
$$
 P_\infty=\frac12+\frac12\mathbb E
 \sqrt{1-\left|\frac14\sum_{j=1}^4 e^{i\theta_j}\right|^2}.
$$
只要 $\Delta\ge T$，就有
$$
 1-\frac1{2m}\le P^*(\lambda t)\le P_\infty
 \le \tfrac12+\tfrac{\sqrt3}4.
$$
给出全部频率作上界。任意纯化输入按四个 Bell 标签的分量权重 $p_j$ 计算，两纯态内积模为 $|\sum_j p_j e^{i\Delta\omega_j}|$。由独立性和 D7，四个圆角均匀独立。$\sqrt{1-|z|^2}$ 在单位圆盘上凹，由置换对称性，平均后以等权最好。再对根号用 Jensen 即得最右式。

**当比例预算趋向无穷时，上界就是极限。** 保留 H7 的 $G$ 不动，给每个非零标签 $l$ 和标签零制备新的等幅辅助对。调用 H7 的受控操作，分别等已知的 $t,t'$，测量辅助 $X,Y$ 各 $n$ 次。给定 $k,\omega$ 时，试验只获取各候选相对于第零标签的相位，不扰动 $G$。总时间 $6n(1+r)t$。每个复相位的实虚样本均值均方误差之和至多 $2/n$。取最近的单位圆点，误差范数至多再乘二。由此构造两份候选的四分量估计态，平均向量误差至多 $\sqrt{6/n}$。使用估计态的最优二元检验，和 D7 一样损失至多 $2\sqrt{6/n}$。因此 $\lambda\ge6n(1+r)$ 时，
$$
 P^*(\lambda t)\ge P_\infty-2\sqrt{6/n}.
$$
这个结论对满足 $\Delta\ge T$ 的 $t$ 一致。它没有给出每个有限 $\lambda\ge r$ 的最优值。D9 仍然只有 $1/2$，哪怕额外预算完全放开。

## H9　还差多少才能达到无限等待的最佳水平？

**重返 H5 和 H8。** H5 给了一种截断方法，H8 分别估计两种等待造成的相位。现在直接研究最佳正确率和极限的差，允许 H1 的全部反馈。用 $d=2,4$ 分别指 D7 和 D10 的路径数，令 $P_{\infty,2}=1/2+1/\pi$，$P_{\infty,4}=P_\infty$。取 $\Delta\ge T$。存在只依赖 $d$ 的正数 $a_d,b_d$，使所有预算满足
$$
 \boxed{
 \frac{a_d}{(1+(L+t)/\Delta)^d}
 \le P_{\infty,d}-P^*(L)
 \le \frac{b_d}{(1+(L-(d-1)t)_+/\Delta)^d}.} \tag{H4}
$$
这里 $x_+=\max(0,x)$。因此有限预算总有严格损失。若 $L\ge2(d-1)t$，两端同阶，差值为 $\Theta_d((1+L/\Delta)^{-d})$。特别地，固定 $r>1$ 令 $\lambda\to\infty$，D7 的差按二次反比缩小，D10 按四次反比缩小。两个极限本身不同。

**条件平均给出的变化速度上限。** 把输入纯化，按自由演化的 $d$ 条路径分解，在各分量归一后构成的正交基中写作 $v=(\sqrt{p_j})_{j=1}^d$，权重为零的方向可任取相应路径中的单位向量。去公共相位后记 $D_s=\operatorname{diag}(e^{-is\omega_j})$，D7 取 $(\omega_1,\omega_2)=(\omega,0)$。给定频率，归来时的两个向量为 $D_t v,D_{t'}v$。取报告较早候选的效果并压到这组方向上，得 $0\le F(\omega)\le I$。H1 的频率系数界仍然适用，因为这些方向不依赖频率。

取相对圆角 $\theta_j=\Delta(\omega_j-\omega_d)\bmod 2\pi$，$j<d$，另设 $\theta_d=0$。前 $d-1$ 个圆角联合均匀，D10 中可先固定最后一个频率再用 D7。记
$$
 E(\theta)=\mathbb E[D_t^\dagger F(\omega)D_t\mid\theta],
 \quad v_\theta=(e^{-i\theta_j}\sqrt{p_j})_j,\quad
 K(\theta)=vv^\dagger-v_\theta v_\theta^\dagger .
$$
正确率等于 $1/2+\mathbb E\operatorname{Tr}(E K)/2$。求 $E$ 的多重傅里叶系数时，只要某个 $j<d$ 满足 $|n_j|\Delta\ge L+t+T$，对应频率 $\omega_j$ 的剩余系数绝对值至少 $T$，按 D2 积分便为零。因此 $E$ 可取连续三角多项式代表，每个变量的次数至多
$$
 N=\lceil(L+t+T)/\Delta\rceil\le 2+(L+t)/\Delta,\qquad 0\le E\le I .
$$
每个偏导的算符范数为 $O_d(N)$。固定其余变量，任一矩阵元 $h(x)$ 的模至多一，乘 $e^{iNx}$ 后是 $z=e^{ix}$ 的次数至多 $2N$ 的多项式。最大模原理用于该多项式和倒序多项式，给全平面上界 $\max(1,|z|^{2N})$。在单位圆各点用半径 $1/(2N)$ 的 Cauchy 导数估计，导数模至多 $2eN$，去掉乘上的相位，导数模仍至多 $(2e+1)N$。

**相反的小角度需要相反的读法。** $K$ 可能非零的两个本征值是 $\pm g_p$，其中
$$
 g_p^2=1-\left|\sum_j p_j e^{i\theta_j}\right|^2
 =2\sum_{j<l}p_jp_l(1-\cos(\theta_j-\theta_l)).
$$
于是 $\operatorname{Tr}(EK)\le g_p$，由 H8 的对称凹性论证，$\mathbb E g_p$ 以等权为最大，等权值正是 $2P_{\infty,d}-1$。若某个 $p_j>0.99$，则 $\mathbb E g_p\le\sqrt{1-\sum_jp_j^2}<0.15$，而等权时由 $g_p\ge g_p^2$ 可知均值至少 $1-1/d$，已有常数损失。

否则能找到两个不同标签 $j,l$，权重都至少 $0.01/(d-1)$，且可选 $j<d$。令 $u=\epsilon_d/N$，取角度盒 $\theta_j\in[u,2u]$，其余自由坐标在 $[0,u/4]$。当 $\epsilon_d$ 充分小时，盒中 $g_p\ge c_d u$，其中 $c_d>0$。另一方面，各矩阵元中的相位给出
$$
 \|K(\theta)\|_1=O_d(u),\qquad
 \|K(\theta)+K(-\theta)\|_1=O_d(u^2).
$$
把两点的收益配对，利用上面的导数界，
$$
 \begin{aligned}
 &\operatorname{Tr}(E(\theta)K(\theta))+
   \operatorname{Tr}(E(-\theta)K(-\theta))\\
 &\le \|E(\theta)-E(-\theta)\|\,\|K(\theta)\|_1
       +\|K(\theta)+K(-\theta)\|_1
 \le C_d N u^2 .
 \end{aligned}
$$
这里无下标为算符范数，下标 $1$ 为迹范数。选 $\epsilon_d$ 使右端至多 $c_d u$，而逐点理想收益之和至少 $2c_d u$。角度盒的归一化体积是常数乘 $u^{d-1}$，其他角度的损失非负。积分并计入先验的一半，得到 (H4) 左端。分支数和辅助维数均未进入常数。

## H10　只用正向等待达到同一收敛阶

取等权。D7 用原比特作标签，D10 用 H7 的 $G$ 作标签。D10 中，对每个固定的 $k$ 分支，以下把 $\omega_{k+g}$ 重排记为标签 $g$ 的频率。每次查询结束都恢复原来的 $k$，全程不必知道 $k$。设 $v$ 是标签上的等幅向量，归来后标签上的待辨态为 $D_t v$ 或 $D_{t'}v$。条件于频率和分支的计算如下。

**怎样用正时间实现逆相位。** 在所有标签上实现一次 $D_s$ 需要等 $s$。D7 直接等待，D10 使用 H7 的受控局部门。将 $d$ 个标签编成一个循环，轮换输入标签再撤回，便能把任一标签送去积累循环中其他位置的相位。依次用完其余 $d-1$ 个位置，每项都等 $s$，总变换为
$$
 e^{-is\sum_j\omega_j}D_s^\dagger
$$
再乘自由演化自带的公共相位。先花 $(d-1)t$ 做这一操作，把两个未知候选化为 $v,w=D_\Delta v$。以下所有比较只需使用已知的时间差 $\Delta$。

记 $R_v=2vv^\dagger-I$，$R_w=D_\Delta R_vD_\Delta^\dagger$，以及
$$
 W=|0\rangle\langle0|\otimes R_v-
   |1\rangle\langle1|\otimes R_w,\qquad
 \Pi=|+\rangle\langle+|\otimes I,\qquad
 Q=(2\Pi-I)W .
$$
**一次受控 $Q$ 只花 $d\Delta$。** 所有控制分支一起做 $D_\Delta^\dagger$ 的上述实现，只有需要 $R_w$ 的分支在中间施加 $R_v$，全体再做 $D_\Delta$。未选中的分支得到单位操作，各分支的公共相位完全一致。其余反射、负号和外部控制均为瞬时局部门。这样就能实现受控 $Q$，无需受控地暂停自然演化，也无需反向演化。

**从两态之差读出正负号。** 用 [Low 与 Chuang 的二维不变子空间方法](https://arxiv.org/abs/1610.06546) 和 [Cleve 等的量子相位估计](https://arxiv.org/abs/quant-ph/9708016)。这里直接核算所需的误差。在 $\Pi$ 的像中，$W$ 的压缩为
$$
 K=(R_v-R_w)/2=vv^\dagger-ww^\dagger .
$$
把 $K$ 的本征向量连同辅助 $|+\rangle$ 记为 $x$，本征值为 $\eta$。若 $|\eta|<1$，则存在与 $\Pi$ 的像正交的单位向量 $y$，使
$$
 Wx=\eta x+\sqrt{1-\eta^2}\,y,\qquad
 Wy=\sqrt{1-\eta^2}\,x-\eta y .
$$
第二式由 $W^2=I$ 得到。因而在这个平面上 $Q$ 的两个本征相位 $\phi$ 都满足 $\cos\phi=\eta$。端点 $|\eta|=1$ 直接有 $Qx=\eta x$。所以测相位余弦的符号可区分 $K$ 的正负方向。

取 $n$ 点相位估计。用等幅叠加的 $j=0,\ldots,n-1$ 控制 $Q^j$，再做逆离散傅里叶变换。第 $a$ 次只在 $j\ge a$ 时施加 $Q$，共 $n-1$ 次受控调用。在确切本征相位 $\phi$ 上，读出 $\phi_l=2\pi l/n$ 的概率为
$$
 n^{-2}\left|\sum_{j=0}^{n-1}e^{ij(\phi-\phi_l)}\right|^2 .
$$
设 $g=|\eta|>0$。由余弦的导数界，若按 $\cos\phi_l$ 的符号判错，圆周距离 $\alpha$ 至少为 $g$，零值可任意打破平局。由几何级数，上式至多 $\pi^2/(n^2\alpha^2)$。当 $ng\ge1$，圆周距离在 $[2^a g,2^{a+1}g)$ 内的至多有 $2+n2^a g/\pi$ 个点，分层求和给错误率 $O(1/(ng))$。用九份新辅助在同一目标上做九次，多数决的错误率至多
$$
 \min(1,C(ng)^{-5}).
$$
因为在确切本征相位上目标不变，结果独立，判错至少要错五次。对 $x$ 的不同本征相位分量，读数服从对应概率的混合，且真实符号相同，所以界仍成立。此处没有复制未知的待辨态。

**积分。** 判断为正就报告较早候选。若 $g>0$，$K$ 的两个非零本征值为 $\pm g$，两方向各自判错率为 $e_+,e_-$，则相对于频率已知的最佳成功率，损失为 $g(e_++e_-)/2$。$g=0$ 时损失为零。H9 等权情形下，用代表角 $\theta_j\in[-\pi,\pi]$，有 $g\asymp_d\|\theta\|_2$。下界只取与第 $d$ 项成对的部分，上界用 $1-\cos x\le x^2/2$。于是半径 $1/n$ 的球内损失积分为 $O_d(n^{-d})$，球外至多为常数乘
$$
 n^{-5}\int_{1/n}^{\pi\sqrt{d-1}} x^{d-6}\,dx
 = O_d(n^{-d})\qquad(d=2,4).
$$
若 $L\ge(d-1)t$，取
$$
 n=1+\left\lfloor\frac{L-(d-1)t}{9d\Delta}\right\rfloor .
$$
总等待为 $(d-1)t+9(n-1)d\Delta\le L$。更小预算直接随机猜测即满足 (H4) 右端的常数界，证明完毕。

两条路径只有一个相对圆角，四条路径有三个。候选接近重合时，最优读法对角度很敏感，有限的后续等待难以分清相反方向。多出的两个独立角度使这种情况更少发生。这解释的是两台特定装置的误差阶。允许持续读取环境、控制有不可忽略的用时，或改变频率的联合分布，都需重新分析。

## H11　两条路径的首项常数与后续平台

**重返 H3。** 现在用插值给出 (H2) 的一族显式解。先取对称指标集 $[-m+1,m]\cap\mathbb Z$，$m\ge1$，令 $N=m+1$。则
$$
 \max_{\|g\|_\infty\le1}|g_0-g_1|=\frac2N\cot\frac{\pi}{2N}. \tag{H5}
$$
将 $g(\theta)(1-e^{-i\theta})$ 在 $N$ 个单位根上平均，因次数至多 $N-1$，正好给出所求系数差。逐点取模后求和即为右端。

写 $x=\theta/2\in[0,\pi]$，$y=\sin x$，取
$$
 W(u)=\prod_{j=1}^{N-1}\left(1-\frac{u}{\sin^2(\pi j/N)}\right),
 \qquad W(y^2)=\frac{\sin^2(Nx)}{N^2\sin^2 x}.
$$
右式由正弦倍角展开可知是 $y^2$ 的 $N-1$ 次多项式，零点含重数正如左式，零处值为一。于是 $0\le W\le1$ 于 $[0,1]$。令
$$
 P(u)=\frac2\pi\int_0^\infty \frac{1-W(u)/W(-s^2)}{u+s^2}\,ds .
$$
分子在 $u=-s^2$ 为零，被积式为至多 $N-2$ 次多项式。取 $N-1$ 个不同正点插值，因这些点的积分绝对收敛，$P$ 也为同次数上限的多项式。由 $W(-s^2)\ge1$，得
$$
 0\le B(x)=yP(y^2)\le\frac2\pi\int_0^\infty\frac{y}{y^2+s^2}\,ds=1 \quad(y>0).
$$
在 $x=\pi j/N$，$1\le j<N$ 处均取一。因此 $g=-ie^{ix}B(x)=(1-e^{i\theta})P(y^2)/2$ 支撑合格，且在单位根上使各非零项同相取满，证明 (H5)。

**首项。** 当 $L\ge t+\Delta$，取 $m_-=\lfloor(L-t)/\Delta\rfloor$ 和 $m_+=\lceil(L+t+T)/\Delta\rceil$。由 H4 的电路，第一个对称指标集全部可用。由 H3 的条件平均，第二个包含全部可能非零的系数。故正确率夹在两次代入 $1/2+\cot(\pi/(2N))/(2N)$ 所得值之间。展开余切可得对 $\Delta\ge T$，
$$
 P_{\infty,2}-P^*(L)\sim\frac{\pi}{12}\left(\frac{\Delta}{L}\right)^2
 \qquad\left(\frac{L}{t+\Delta}\to\infty\right).
$$

**非对称指标集。** 在 (H2) 的适用条件下，若 $J=[-m+1,m-q]\cap\mathbb Z$，$q\ge0$ 有界，$m$ 充分大，则 (H5) 仍精确成立。固定 $r$ 让 $\lambda$ 增长时，$m=1+\lfloor(\lambda+1)/(r-1)\rfloor$，$q=m-\lfloor(\lambda-1)/(r-1)\rfloor$ 正好有界。这里每个平台仍要求 $t$ 满足 H3 的充分条件。

为证此点，写 $B(x)=\sum_{n=1,3,\ldots,2N-3}b_n\sin(nx)$，补 $b_{2N-1}=0$。在 $2N$ 点网格 $\pi j/N$ 上，$B$ 的前后半圈内部各取 $1,-1$，端点取零，导数只在 $0,\pi$ 可能非零。对函数和导数分别取离散傅里叶系数，奇数 $1\le l<N$ 给出
$$
 b_l-b_{2N-l}=\frac2N\sum_{j=1}^{N-1}\sin(\pi jl/N)
 =\frac2N\cot\frac{\pi l}{2N},\qquad
 l b_l+(2N-l)b_{2N-l}=2B'(0)/N=b_1 .
$$
末等式取 $l=1$。故固定奇数 $l$ 时
$$
 b_{2N-l}=\frac{\cot(\pi/(2N))-l\cot(\pi l/(2N))}{N^2}=O_l(N^{-3}).
$$
改取 $g=e^{ix}(A-iB)$，其中
$$
 A=\sum_{l=3,5,\ldots,2q+1} b_{2N-l}
 \big[\cos((2N-l)x)-\cos(lx)\big].
$$
展开指数可见最高的 $q$ 个正频项恰好消去，新增低频项在 $m\ge2q+1$ 时均合格。余弦差含因子 $\sin(Nx)$，故 $A^2\le C_q N^{-6}\sin^2(Nx)$，网格值未变。另一方面，在 $0\le s\le1/N$，由倍角式解析延拓，
$$
 W(-s^2)=\left(\frac{\sinh(N\operatorname{arsinh}s)}{Ns}\right)^2\le\cosh^2(1).
$$
因此在 $y>0$ 时，由 $P$ 的积分式，
$$
 1-B^2\ge1-B\ge c W(y^2)\arctan(1/(Ny))
 \ge c' N^{-3}\sin^2(Nx)
$$
其中常数为正，端点也由连续性成立。故充分大的 $N$ 下 $A^2+B^2\le1$，完成后续平台的证明。

[复算程序](echo-time.py) 核对谱分段、矩阵因子、Bell 标签转移、相位平均、逆相位电路与判决概率。有限网格只作检查，所有临界结论由上面的连续时间论证给出。
