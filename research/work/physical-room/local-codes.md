# C　外面可以有无限多个态，一间屋子能读出多少个日期？

**重返条件。** [X48](../late-universe/energy.md) 已给小能量下单个局域算符的压缩估计。M36–M37 用了实体反射壁，T40 用了全局有限秩能量截断。本章把墙去掉，在无限空间真空表示中允许从任何地方制备。新增的限制只有全局输入能量和**整场读出所占的有界时空区域**。新增方法是对同一个测量的全部答案一起求和，使用局域限制映射的核分解。由此可处理任意有限能量和任意多候选。末节再去掉对读出时长的限制，给出同一种场、同一个初态的反例。

先说与时间的关系。要把“是哪一天”交给不知道答案的人，必须事先约定同一读法。对每一对日期分别设计一次二选一测试，证明力弱得多。下文也允许先选择一个远晚于今天的读出窗口，只要求它对这组候选相同。宏观上仍有变化、或存在一个能一直保留的旧记号，都与下文的有限上界相容。

## C1　把同一场测量的所有正确答案加起来

固定非负哈密顿量 $H$，真空能量取零。设 $P=P_\Lambda=1_{[0,\Lambda]}(H)$，$\mathcal A=\mathcal A(O)$ 为读区的冯诺依曼代数。输入是这个全局表示内的正常态，可混合、纠缠，可在读区以外制备。只接收一份。对 $M$ 个等先验标签，读出效应为 $F_i\in\mathcal A$，$F_i\ge0$，$\sum_i F_i\le I$。余项算失败，平均成功率为 $p=M^{-1}\sum_i\operatorname{tr}\rho_iF_i$。与输入独立的仪器或随机数可并入效应。若另带一个已经和标签或输入相关的可读系统，必须把它计入读区。

定义
$$
 K_{\Lambda,M}(O)=\sup_{\{F_i\}_{i=1}^M}\sum_{i=1}^M\|PF_iP\|,
 \qquad K_\Lambda(O)=\sup_{M\ge1}K_{\Lambda,M}(O).
$$

**硬截止。** 若每个 $\rho_i=P\rho_iP$，有 $Mp\le K_{\Lambda,M}\le K_\Lambda$。允许任意编码时，第一个上界正好是 $Mp$ 的上确界。固定效应后，每个标签可独立取正算符 $PF_iP$ 的近最大期望向量。要求所有态来自同一条时间轨道时仍有上界，未必取到。非均匀先验时 $p\le(\max_i\pi_i)K_\Lambda$。若每次给一张至多列 $k$ 个日期的名单，把包含日期 $i$ 的效应相加再除以 $k$，就得 $Mp_{\rm 命中}\le kK_\Lambda$。只报告成功筛选的样本时，左侧成功率必须乘通过筛选的总概率。

这是一次读取能支持多少可靠标签的界。它不等于整个宇宙或房间的希尔伯特空间维数，不能直接代入要求有限维记忆体的重复实验定理。若另外开放维数 $d$ 的量子寄存器并允许任意输入相关，右边可换成 $d^2K_\Lambda$。事实上对正算符 $X$，按寄存器基底拆向量、用柯西不等式得 $X\le d\,(\operatorname{tr}_d X)\otimes I_d$，而 $\{\operatorname{tr}_d F_i/d\}$ 仍是一场测量。独立且固定的寄存器直接取期望即可，无此损失。

## C2　紧性和核性各能证明到哪一步

记 $\mathcal T_\Lambda=P\mathcal T_1(\mathcal H)P$，即支撑在硬截止内的迹类，赋迹范数。以真空态 $\omega_0$ 作参考，设
$$
 \dot{\mathcal T}_\Lambda=\{\rho-(\operatorname{tr}\rho)\omega_0:\rho\in\mathcal T_\Lambda\},
 \qquad \Pi_\Lambda(\sigma)=\sigma|_{\mathcal A}.
$$
这里用的是 [Dybalski 2007，式 (1.2) 和条件 $C^\sharp,N^\sharp$](https://arxiv.org/pdf/0706.4049#page=2) 中的映射。原文说明 Fredenhagen 与 Hertel 的早期论述未刊。若采用文献的开区间截止，可取稍大截止再从上取极限。只控制局域制备所得的向量 $P A\Omega$，不足以直接把以下证明应用到任意外来输入。

**紧性。** 若 $\Pi_\Lambda$ 紧，则截止内归一态在 $\mathcal A$ 上的限制集全有界。设 $N_\Lambda(\delta)$ 为用集内态作中心、在泛函范数下以半径 $\delta$ 覆盖所需数。将标签分给最近的中心，对同一中心的效应求和至多为 $I$，因此
$$
 p\le N_\Lambda(\delta)/M+\delta.
$$
任意固定正成功门槛都只容许有限个标签。这里尚未得到对所有 $M$ 一致的 $Mp$ 上界。

**核性。** 若 $\Pi_\Lambda=\sum_j s_j\otimes g_j$，即 $\Pi_\Lambda(\sigma)=\sum_j s_j(\sigma)g_j$，且 $\nu=\sum_j\|s_j\|\|g_j\|<\infty$，则
$$
 K_\Lambda\le1+2\nu .
$$
关键是对任意有界线性泛函 $g$，有 $\sum_i|g(F_i)|\le\|g\|$。选相位 $z_i$ 消掉各项辐角，$\sum_i z_iF_i$ 是从 $v\mapsto(\sqrt{F_i}v)_i$ 这个压缩映射拉回的对角收缩，范数至多一。然后在各效应上代入不同输入。真空部分总共至多一，余项用 $\|\rho_i-\omega_0\|_1\le2$ 和上述不等式逐项相加。对所有核分解取下确界也成立。若直接分解了整个 $\mathcal T_\Lambda$ 上的限制映射，常数直接取整个分解的范数和。

**两条结论确有差距。** 取正交基 $|n,0\rangle,|n,n\rangle$，$n\ge1$，外加真空。只读第二个下标，故可读代数为这些下标的有界函数，真空读成零。令
$$
 u_n=\sqrt{1-1/n}\,|n,0\rangle+n^{-1/2}|n,n\rangle .
$$
赋 $u_n$ 能量一，同一二维块内的正交向量能量 $n+1$。任一固定截止下，充分大的 $n$ 块仅保留 $u_n$ 或整块舍去。把读数大于 $N$ 的输出全部并回零，限制映射在迹类单位球上的误差至多 $2/(N+1)$，因此是紧的。可是截止一时只测读数 $1,\ldots,M$，便有 $K_{1,M}\ge\sum_{n=1}^M1/n$。这是分清两个条件的算子模型，无需把它理解为相对论场。

## C3　只限全体标签的平均能量

允许每份都带高能尾巴，甚至不要求每份的平均能量相同。设 $M^{-1}\sum_i\operatorname{tr}\rho_i H\le E$，取任意 $\Lambda>0$，令 $r=\min(1,E/\Lambda)$，定义
$$
 G(p,r)=\left[\sqrt{p(1-r)}-\sqrt{(1-p)r}\right]_+^2,\qquad [x]_+=\max(0,x).
$$
则
$$
 \boxed{M G(p,r)\le K_{\Lambda,M}\le K_\Lambda.}
$$

**证明。** 逐份取纯化 $\Psi_i$，记实际成功率为 $p_i$，高能尾概率为 $t_i$。令 $\Phi_i=P\Psi_i/\sqrt{1-t_i}$ 是各自归一后的低能向量，投影和效应对纯化辅助空间作用为恒等。若 $t_i=1$ 则任取低能向量。设其成功率为 $q_i\le\|PF_iP\|$。在内积中分别插入 $F_i$ 和 $I-F_i$，由柯西不等式，
$$
 \sqrt{1-t_i}\le\sqrt{p_iq_i}+\sqrt{(1-p_i)(1-q_i)} .
$$
写 $p_i,q_i,t_i$ 为第一象限内角的正弦平方即得 $q_i\ge G(p_i,t_i)$。注意各分支低能概率可能不同，整组一次归一会改变先验。

$G$ 联合凸。在 $0<t<p<1$ 内写 $a=\sqrt{p(1-p)}$、$b=\sqrt{t(1-t)}$，其 Hessian 的两个对角元为 $b/(2a^3),a/(2b^3)$，非对角元为
$$
 -\frac{4ab+(1-2p)(1-2t)}{2ab}.
$$
分子是两个单位向量的点积，故行列式非负。沿 $p=t$ 函数与一阶导数都和另一侧的零匹配，端点由连续性补齐。又 $G$ 对第二变量不增，且平均 $t_i\le r$，于是 $\sum_i q_i\ge M G(p,r)$。证毕。

只用紧性时，C2 给出 $G(p,r)\le N_\Lambda(\delta)/M+\delta$。取 $r<p$ 再取 $\delta<G(p,r)$ 也够。若目标是反推能量，设 $K_\Lambda\le B$ 且 $x=B/M<p$，由同一个角度关系直接得到
$$
 E\ge\Lambda\,G(p,x).
$$
可在所有有用的截止上取上确界。这里的能量只计输入场，仪器制备、实施和维护代价均未推算。

## C4　无限空间的自由场，直接代入半径和能量

以下只取 $3+1$ 维闵氏空间里的**一个无质量实标量自由场**，真空 Fock 表示。全局能量截止以下连单粒子空间都是无限维。读区包含在双锥 $|\mathbf x|+c|t|<R$ 内。固定空间球半径 $R_0$、连续读 $T$ 秒，可以取任意 $R>R_0+cT/2$，再取极限。这里的 $R$ 与容器壁无关。

**显式上界。** 令 $y=2R\Lambda/(\hbar c)$。任选整数 $m\ge1$，置 $a=y/m$，并依次计算
$$
 \begin{aligned}
 d_+&=\frac{2}{3\pi}(y^2+y^3/2),&
 d_-&=\frac{2}{3\pi}\min(y^4/3,y^3/2),\\
 J_1&=m^{3/2}e^{3a}\left(
 \sqrt{d_+(3a+2+\sqrt3 a)}
 +\sqrt{d_-(6a+7)(1+\sqrt3 a)}
 \right),\\
 J_2&=2d_++7d_-,&
 L_m(y)&=4\sqrt2 J_1+16J_2 .
 \end{aligned}
$$
则
$$
 \boxed{\ln K_\Lambda(O)\le L_m(y).}
$$
可在不同 $m$ 间取最小值。选 $m=\max(1,\lceil y\rceil)$ 即有 $\ln K_\Lambda=O(y+y^3)$。这是保守上界，未声称三次幂为真实增长率。C3 因此给出不含任何待拟合常数的标签数和能量界。

例如，若 $2RE/(\hbar c)\le1/1000$，取 $2R\Lambda/(\hbar c)=1/100$，$m=1$。此时 $r\le1/10$。若 $p\ge9/10$，则 $G(p,r)\ge16/25$，而 $e^{L_1(1/100)}<11/10$。于是 $M<55/32<2$。**即使仅有两个等先验日期，也达不到九成正确率。** 这个例子中 $E$ 甚至只约束两个候选的平均能量。末尾脚本以有理数向上包围指数和根式验证。

**这一步用了哪些外部结果。** [Dybalski 2008，第 2 节式 (4)–(19)](https://arxiv.org/pdf/0803.1468#page=3) 给出该模型、单粒子投影、Weyl 正规序及核分解，适用于包括三维空间在内的情形。该文还证明空间平移下更强的性质，这里只用固定一个读区。[前文的附录 B](https://arxiv.org/pdf/0706.4049#page=17) 给出真空嵌套对易子的构造。上面 $L_m$ 的常数来自下面两步重新估计，未把文献的存在性结果直接当成一个数值。

## C5　从正规序到一次测量的总正确权重

证明中令 $\hbar=c=1$。动量 $\mathbf k$，$k=|\mathbf k|$，单粒子测度 $d^3\mathbf k$，傅里叶变换取酉归一化。令 $L_\pm$ 表示 $\{k^{\mp1/2}\widehat f:f\in C_c^\infty(B_R;\mathbb C)\}$ 的闭包及其正交投影。令
$$
 B_\pm=k^{-1/2}1_{k\le\Lambda} L_\pm,\qquad
 T=(B_+^*B_++B_-^*B_-)^{1/2}.
$$
C6 将证 $T$ 迹类。这里无需控制多个空间平移，故省去文献式 (8) 为此引入的另外两项。取 $T$ 的本征基 $e_j$，在位置表象可取为实，因为 $T$ 与位置共轭对易。写 $t_{j,\pm}=\|B_\pm e_j\|$，本征值 $t_j=\sqrt{t_{j,+}^2+t_{j,-}^2}$。

局域 Weyl 算符 $W(f)=\exp i(a^\dagger(f)+a(f))$ 的参数写成 $f=f_++if_-$，$f_\pm$ 是各自空间中位置表象实的向量。设 $x_{j,\pm}=\langle e_j,f_\pm\rangle$，则 $f_\pm=\sum_j x_{j,\pm} L_\pm e_j$。采用内积对第二变量线性。正规序形式为
$$
 W(f)=e^{-\|f\|^2/2} e^{ia^\dagger(f)}e^{ia(f)} .
$$
先在有限粒子矩阵元上展开。每个 $j$ 有四个次数，分别对应创造和湮灭中的正、负两类。令 $n_{j,\ell}$ 为这些次数，$r_j=\sum_{\ell=1}^4 n_{j,\ell}$，$\sigma(\ell)$ 表示该项属于哪一类。除相位和 $\prod_{j,\ell}1/n_{j,\ell}!$ 外，每项分成以下两部分。

1. **态一侧。** 该正规序单项式以能量不超过 $\Lambda$ 的态求期望，绝对值至多 $\prod_{j,\ell}(\sqrt\Lambda\,t_{j,\sigma(\ell)})^{n_{j,\ell}}$。这是 [式 (16)–(17)](https://arxiv.org/pdf/0803.1468#page=4) 的能量估计。具体地，湮灭 $h$ 次时，参与的动量都在截止内。在积分中给每个湮灭核配上 $k^{-1/2}$，另一侧配 $k^{1/2}$。后一侧平方积分对应对不同粒子作有序选择的能量乘积和，不超过总能量的 $h$ 次幂。创造部分从左侧同样处理，再用柯西不等式。这也沿用了 X48 的能量步骤。
2. **测量一侧。** 对应 $e^{-\|f\|^2/2}\prod_{j,\ell}x_{j,\sigma(\ell)}^{n_{j,\ell}}$ 的正常线性泛函范数至多 $\prod_j 2^{r_j}\sqrt{r_j!}$。具体地，$[a(e_j),W(f)]$ 和 $[a^\dagger(e_j),W(f)]$ 的乘数分别是 $i\langle e_j,f\rangle$ 和 $-i\overline{\langle e_j,f\rangle}$。取两者适当的半和或半差及相位，便提取 $x_{j,+}$ 或 $x_{j,-}$。逐个嵌套后取真空期望。每次选择创造或湮灭的系数绝对值之和为一，展开左右乘法有 $2^{\sum_j r_j}$ 项。某一项中第 $j$ 模在左右各有 $u,v$ 个操作时，真空两侧向量的范数乘积至多 $\sqrt{u!v!}\le\sqrt{r_j!}$，由每步占据数至多增加一可见。各模相乘即得所述界。这些都是有限粒子向量泛函，无需对任意局域有界算符假定无界对易子存在。

用 C2 的相位不等式对同一测量的所有结果求和。固定 $r_j$ 时用多项式定理把该模四个次数一次求完，包括零次真空项。故以 $F(x)=\sum_{r\ge0}x^r/\sqrt{r!}$ 记，
$$
 K_\Lambda
 \le\prod_j F\big(4\sqrt\Lambda\,(t_{j,+}+t_{j,-})\big)
 \le\prod_j F(4\sqrt{2\Lambda}\,t_j).
$$
对 $x\ge0$，由 $\sqrt{r+1}\le1+\sqrt r$ 得 $F'(x)\le(1+x)F(x)$，故 $\ln F(x)\le x+x^2/2$。于是
$$
 \ln K_\Lambda\le4\sqrt{2\Lambda}\,\|T\|_1+16\Lambda\,\|T\|_2^2,
$$
这里 $\|\cdot\|_2$ 为 Hilbert–Schmidt 范数。C6 的迹界保证上述级数在泛函范数下绝对收敛。为核对延拓，先对有限粒子截止向量和单个 Weyl 算符使用等式，基展开由单粒子范数收敛。正规序级数给出的正常泛函与原矩阵元在 Weyl 线性张成上相等，故在其冯诺依曼闭包上相等。粒子数截断与能量投影对易，最后由稠密性把同一测量上的一致界传至所有低能向量及其混合。

## C6　把单粒子迹范数压到可计算的量

设 $b=2R$、$V=4\pi b^3/3$、$C=V/(2\pi)^3$，仍用自然单位，故 $y=b\Lambda$。取径向截断 $\chi$，在 $B_R$ 等于一，向外线性降至 $B_b$ 边界的零，外部为零。对三重非负整数 $\alpha$ 令 $n=|\alpha|$，
$$
 g_\alpha(\mathbf x)=\chi(\mathbf x)(\mathbf x/b)^\alpha,\quad
 \|g_\alpha\|\le\sqrt V,\quad
 \|\nabla g_\alpha\|\le(n+2)\sqrt V/b .
$$
以下范数均为单粒子 $L^2$ 范数，梯度按弱导数理解。把动量立方体 $[-\Lambda,\Lambda]^3$ 平分成 $m^3$ 个小立方体，与能量球求交。每块中心 $\mathbf q$ 取原小立方体中心，则每个坐标满足 $b|k_j-q_j|\le a=y/m$。

对 $u=k^{\mp1/2}\widehat f\in L_\pm$ 的稠密测试向量，在每一块把 $\widehat f(\mathbf k)$ 按平面波在 $\mathbf q$ 展开。输入泛函为
$$
 \ell_{\alpha,\mathbf q,\pm}(u)=(2\pi)^{-3/2}
 \int e^{-i\mathbf q\cdot\mathbf x}g_\alpha(\mathbf x)f(\mathbf x)\,d^3\mathbf x.
$$
输出向量为该块示性函数乘 $w_\pm(k)(-ib(\mathbf k-\mathbf q))^\alpha/\alpha!$，其中 $w_+(k)=1/k$、$w_-(k)=1$。相乘求和得 $B_\pm$，延拓到投影外取零。令 $q=|\mathbf q|$。需要的两个输入界为
$$
 \|\ell_{\alpha,\mathbf q,+}\|^2\le C b^{-1}(bq+n+2),
 \qquad
 \|\ell_{\alpha,\mathbf q,-}\|^2\le C b(2n+7)/(1+bq).
$$

证明时设 $h(\boldsymbol\xi)=\widehat{g_\alpha e^{i\mathbf q\cdot\mathbf x}}(\boldsymbol\xi)$。由对偶，两个范数平方可分别用 $(2\pi)^{-3}\int|\boldsymbol\xi|^{\pm1}|h|^2$ 控制。正号情形用 $|\boldsymbol\xi|\le q+|\boldsymbol\xi-\mathbf q|$、Plancherel 和梯度界。负号情形，三维里
$$
 \|h/|\boldsymbol\xi|\|\le2\|\nabla_\xi h\|\le2b\sqrt V .
$$
第一步来自对 $\mathrm{div}(\boldsymbol\xi/|\boldsymbol\xi|^2)=|\boldsymbol\xi|^{-2}$ 分部积分再用柯西不等式，可先对光滑紧支撑函数作证再逼近。设 $I=\int|h|^2/|\boldsymbol\xi|$，则 $I\le2bV$，并且
$$
 qI\le\|h\|^2+\|\,|\boldsymbol\xi-\mathbf q|h\|\,\|h/|\boldsymbol\xi|\|
 \le(2n+5)V.
$$
两式相加即得负号所需界。

现在定义非负积分
$$
 D_+=\frac Cb\int_{k\le\Lambda}\frac{1+bk}{k^2}\,d^3\mathbf k,
 \qquad
 D_-=Cb\int_{k\le\Lambda}\frac{d^3\mathbf k}{1+bk}.
$$
径向积分给 $\Lambda D_+=d_+$、$\Lambda D_-\le d_-$，后者分别用 $1/(1+bk)\le1$ 和 $\le1/(bk)$。为算平方和，直接在每点取 $\mathbf q=\mathbf k,\alpha=0$，用 Parseval 对任一输入正交基求和再积分，得到
$$
 \Lambda\|T\|_2^2=\Lambda(\|B_+\|_2^2+\|B_-\|_2^2)
 \le\Lambda(2D_++7D_-)\le J_2 .
$$

为算迹范数，记 $D_{\pm,Q}$ 为只在某一块 $Q$ 上积分。由 $b|\mathbf k-\mathbf q|\le\sqrt3 a$，将每个输入泛函范数和对应输出向量范数相乘，正负两类的秩一项迹范数分别至多
$$
 \frac{a^n}{\alpha!}\sqrt{D_{+,Q}(n+2+\sqrt3 a)},
 \qquad
 \frac{a^n}{\alpha!}\sqrt{D_{-,Q}(2n+7)(1+\sqrt3 a)}.
$$
这里分别用了 $bq+n+2\le(1+bk)(n+2+\sqrt3 a)$ 以及 $(1+bk)/(1+bq)\le1+\sqrt3 a$。对 $|\alpha|=n$ 求和给 $(3a)^n/n!$，再把 $n$ 看成均值 $3a$ 的泊松变量，用平方根的凹性将 $n$ 替换为均值，同时付 $e^{3a}$。最后 $\sum_Q\sqrt{D_{\pm,Q}}\le m^{3/2}\sqrt{D_\pm}$。这证明秩一展开按迹范数收敛，并给出
$$
 \sqrt\Lambda\,\|T\|_1
 \le\sqrt\Lambda\,(\|B_+\|_1+\|B_-\|_1)\le J_1.
$$
第一个不等式来自把 $B_+,B_-$ 竖排成一个列算符，其绝对值恰为 $T$。代回 C5 得 C4。

## C7　反例，空间球固定，允许读得足够久

仍用 C4 的同一个场。给定任意空间半径 $R_0>0$ 和截止 $\Lambda>0$，存在**固定**的单粒子态 $\psi$ 及固定间隔 $\tau>0$，使前 $M$ 个时间平移态 $e^{ijH\tau}\psi$，$0\le j<M$，可以在该球的某个有限时间窗内用一次局域测量读出，最坏错误随 $M$ 趋零。可选窗口长度 $O(M)$。这里时间平移取海森堡群的符号，改成薛定谔符号时相应反转平移次序即可。

[Strohmaier 与 Witten 关于类时管定理的介绍](https://arxiv.org/abs/2303.16380) 说明为何空间窄、时间长的读区可能产生很大的代数。下面单独构造时间标签和有界效应，不把无限时间的代数等式直接当作有限测试。

**① 造一条正交时间轨道。** 选支撑在球内更小球中的实径向光滑测试函数 $g$，积分非零，令 $\kappa(\mathbf k)=k^{-1/2}\widehat g(\mathbf k)$。由 C5 的局域实子空间，任一时刻 $t$ 的 $e^{ikt}\kappa$ 都是球内可用的实 Weyl 参数。取 $(0,\Lambda)$ 内一个开区间，使 $w(k)=4\pi k^2|\kappa(k)|^2$ 在其中严格为正。在该区间取实光滑紧支撑鼓包 $b_0$，在某段长度大于 $\Delta>0$ 的子区间上正。令
$$
 \tau=2\pi/\Delta,\quad
 A(k)=\frac{b_0(k)}{\sqrt{\Delta\sum_{\ell\in\mathbb Z} b_0(k+\ell\Delta)^2}},
 \quad H_0(k)=A(k)/\sqrt{w(k)} .
$$
将 $H_0$ 在上述开区间外延为零。分母中的周期和处处为正，$\sum_\ell |A(k+\ell\Delta)|^2=1/\Delta$。因此
$$
 f_j(\mathbf k)=e^{ikj\tau}\kappa(\mathbf k) H_0(k),\qquad
 \langle f_i,f_j\rangle=\int_{\mathbb R}|A(k)|^2e^{ik(j-i)\tau}\,dk=\delta_{ij}.
$$
最后一步是把积分折回一个周期。令 $\psi_j=a^\dagger(f_j)\Omega$ 即得同一条能量严格低于 $\Lambda$ 的时间轨道。

**② 用有限时长的球内操作逼近单模。** 取 $H_0(k)=\int h(t)e^{ikt}\,dt$，则 $h$ 快速衰减。对任意复数 $z$，在 $j\tau$ 附近取实系数 $2\operatorname{Re}(zh(t))$，得到局域参数
$$
 v_{j,L}(z)=\int_{-L}^L 2\operatorname{Re}(zh(t))\,e^{ik(t+j\tau)}\kappa\,dt,\qquad
 \|v_{j,L}(z)-zf_j\|\le |z|\eta_L ,
$$
其中 $\eta_L=2\|\kappa\|\int_{|t|>L}|h(t)|\,dt$ 快于任意逆幂趋零。因为 $H_0$ 只在正频率有支撑，全时间积分中共轭项恰为零。有限积分可由实线性和逼近，Weyl 算符强连续，故 $W(v_{j,L}(z))$ 属于该空间球与相应时间窗的代数。空间支撑有余量，时间两端也可各留任意固定小余量。

**③ 一场局域测量。** 单模真空投影为
$$
 B_j=\frac1\pi\int_{\mathbb C}e^{-|z|^2/2}W(zf_j)\,d^2 z .
$$
直接以正规序验证。该模的非对角元由角积分消失，第 $n$ 个数态的对角元为 $\sum_{k=0}^n(-1)^k\binom nk$，仅 $n=0$ 时等于一，其余模式上为恒等。把参数换成 $v_{j,L}(z)$ 得局域有界自伴算符 $\widetilde B_j$，自伴性来自 $z\mapsto-z$。对任意单位单粒子态 $\xi$，
$$
 \|(\widetilde B_j-B_j)\xi\|
 \le\big[(1+\sqrt2)\sqrt{2\pi}+4\big]\eta_L<11\eta_L .
$$
确实，令 $\delta=v_{j,L}(z)-zf_j$，Weyl 乘法的相位差至多 $|z|\|\delta\|$，而 $\|(W(\delta)-I)\xi\|\le\|(a^\dagger(\delta)+a(\delta))\xi\|\le(1+\sqrt2)\|\delta\|$。代入高斯积分便得上式。

取局域投影 $Q_j=1_{(-\infty,1/2)}(\widetilde B_j)$ 表示第 $j$ 模有信号。由于 $B_j\psi_j=0$、$B_j\psi_i=\psi_i$ 对 $i\ne j$ 成立，谱定理给出
$$
 \|(I-Q_j)\psi_j\|\le22\eta_L,\qquad
 \|Q_j\psi_i\|\le22\eta_L\quad(i\ne j).
$$
令 $S_0=I$、$S_{j+1}=(I-Q_j)S_j$，读出效应 $F_j=S_j^\dagger Q_jS_j$。求和即 $I-S_M^\dagger S_M$。由收缩性，$\|(S_j-I)\psi_j\|\le22j\eta_L$，故对每个标签
$$
 \langle\psi_j,F_j\psi_j\rangle\ge [1-22M\eta_L]_+^2 .
$$
取 $L=M\tau$，读区总时长至多 $(3M-1)\tau$ 加固定边缘余量。若不允许时间窗含负时刻，可将窗口和整组轨道标签共同平移，能量不变，标签仍在同一轨道上。

这里构造的是**整个时空区域的代数中**的一场测量。各个子窗可以重叠，乘积表示用来构造正效应，没有证明可以用一只有限存储、按因果先后实时运行的仪器实现。此反例恰好指出只限代数、空间半径和输入能量的结论缺少哪一条假设。时间窗线性增长是这套构造的充分条件，未证明必要。

## C8　留给物理检验的边界

- 若已知候选的平均输入能量、全套读出时空支撑和等先验正确率，任选截止及整数 $m$。一旦 $\ln(MG(p,r))>L_m(y)$，这组数据便与整个模型假设不相容。实验中应用成功率的可信下限和能量、区域的可信上限，并把后选择失败计回分母。单看分组两两辨别率不能做这个检验。
- 在固定窗口里，可以把一个旧日期记得很久，同时仍然无法可靠读出任意多新日期。若允许增加接收时长，C7 的信号反例又会出现。两者都没有证明宇宙一定走向某种末态，也没有从“可读标签有限”推出“没有时间”。
- [独立复算脚本](local-codes.py) 用有理算术复核 C4 的二选一排除例，另检查 C3 中高能概率各不相同的等先验分支、C2 的调和级数例和 C7 的频谱周期化。脚本只是对公式和构造的独立算例，连续场上的结论依赖上面的证明。
