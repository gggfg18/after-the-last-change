# B　同一份记录最多查 k 次，装置要多大？

**重返 [V43–V45](../internal-reader/hold.md)、[U12](../silent-time/duration.md) 与 [F59–F65](../inside-order/reread.md)。** 单次抽查、每一步都查、任意次晚期复核已经分别研究过。本篇在这三者之间加入一个可变的查询预算 $k$，只保留同一道二值投影问题，要求联合答对。先限于等间隔的格点。我们会看到，有一个范围内将查询预算翻倍，所需装置维数也近乎翻倍，即使写入内容一直只有一个“完成”标记。

## B1　只问写好了没有，初始时确实没写好

封闭装置的维数为 $d$，每步演化为固定幺正 $U$。任意这样的 $U$ 都能由同一个非负哈密顿量在步长 $\tau$ 上实现，取各相位对应的能量在 $[0,2\pi\hbar/\tau)$ 即可。约定空白投影 $Q$ 的秩为 $q\ge1$，成功投影 $P=I-Q$。起点 $\rho=Q\rho Q$，记
$$
 P_t=U^{-t}P U^t,\quad Q_t=I-P_t,\qquad
 T_S=P_{t_j}\cdots P_{t_1},\quad
 S=\{1\le t_1<\cdots<t_j\le N\}.
$$
每次实行理想投影读取，没有恢复、重置或按结果改变哈密顿量。要求
$$
 \operatorname{tr}(T_S\rho T_S^\dagger)\ge1-\epsilon
 \quad\text{对一切 }1\le |S|\le k,\qquad 1\le k\le N,\quad 0\le\epsilon<1.
 \tag{B1}
$$
只要有一次失败就算整串失败，故自适应查询只须沿连续成功的那一条路径看，随机表也只是混合。外部读者挑时刻是检验权限，装置自己运行时不靠它写入。本篇不把外部发起查询的成本算入 $d$。把格距也缩小或允许任意实数时刻，已换了任务。

记 $M=N+1$。主结果 B3–B7 先取 $\rho=Q/q$，即在所有空白方向上平均。要求每种空白准备都合格也必满足这些下界，构造对每种都合格。$q=1$ 对应确定的一份空白。若 $q>1$ 且只给定某个指定初态，B8–B9 另证一般下界，不套用完全混合假设。

**两个直接校准。** 若 $\epsilon=0$，哪怕 $k=1$，从均匀空白出发就有 $Q U^t Q=0$（$1\le t\le N$）。于是 $M$ 个平移后的空白子空间两两正交，$d\ge qM$。取 $M$ 个位置循环右移，位置零为空白，其余都写好，再张量一个 $q$ 维旁观系统，所有查询均成功。若有误差，沿用 U12 的望远镜求和，也可由 B2 直接得到
$$
 d\|\rho\|_\infty\ge 1+k(1-\epsilon).
$$
这条只用前 $k$ 格。下文把其余 $N-k$ 格也算进来。

## B2　一组查询的前向和反向分解

把时刻扩展到 $0,\ldots,N$。从中选一组 $A=(t_1,\ldots,t_m)$，按递增次序写。用 $V_i$ 表示 $U^{-t_i}$ 作用于固定的空白正交基组成的 $d\times q$ 列块，$Q_{t_i}=V_i V_i^\dagger$。本节简记 $P_{t_i}$ 为 $R_i$。记
$$
 \begin{aligned}
 T_A&=R_m\cdots R_1,\qquad
 Y_i=R_1\cdots R_{i-1}V_i,\qquad
 W_i=R_m\cdots R_{i+1}V_i,\\
 C_{ji}&=V_j^\dagger R_{j-1}\cdots R_{i+1}V_i\quad(j>i),\qquad
 C_{ji}=0\quad(j\le i).
 \end{aligned}
$$
$Y,W,V$ 分别横向拼接列块。$C_{ji}$ 描述在 $i$ 那一格处于空白、之后的选中格都通过、到 $j$ 才第一次失败的振幅。与固定周期的量子首次回归的关系可参照 [Bourgain 等](https://arxiv.org/abs/1302.7286)。这里相邻选中格的间隔可以不同。

把各个 $I-R_i=V_iV_i^\dagger$ 逐项代入，消去中间项，得
$$
 \begin{aligned}
 D_A:=I-T_A^\dagger T_A&=YY^\dagger,\qquad I-T_A T_A^\dagger=WW^\dagger,\\
 Y&=V(I-C^\dagger),\qquad W=V(I-C).
 \end{aligned}\tag{B2}
$$
例如 $V_j-Y_j=\sum_{i<j}V_iV_i^\dagger R_{i+1}\cdots R_{j-1}V_j$，逐项即得第一条列关系。由归一性和时间平移，把 $i$ 看作起点，后面的相对查询日期都落在 $1,\dots,N$。若 $m\le k+1$ 且 $\rho=Q/q$，则
$$
 \sum_{j>i}\|C_{ji}\|_F^2
 =q-\|W_i\|_F^2\le q\epsilon,\qquad
 \|C\|_F^2\le(m-1)q\epsilon .
 \tag{B3}
$$
其中 $\|\cdot\|_F$ 为矩阵元素模方之和的平方根。因此 $\operatorname{tr}D_A=\operatorname{tr}(WW^\dagger)\ge q[m-(m-1)\epsilon]$。若初态任意，取 $m=k+1$，令 $\sigma$ 为 $\rho$ 在空白基中的表示，则 $\sum_iW_i\sigma W_i^\dagger\le\|\rho\|_\infty I$，其迹至少 $1+k(1-\epsilon)$，给出 B1 的校准。

## B3　两组查询互相排斥，给出全误差范围的下界

以下三节用 $\rho=Q/q$。取 $m=\lfloor(k+1)/2\rfloor$、$L=\lfloor M/m\rfloor$，把前 $mL$ 个位置分为 $L$ 组相邻的 $m$ 格。则
$$
 \boxed{\frac d q\ge
 \frac{mL[1-(1-1/m)\epsilon]^2}{1+(L-1)\epsilon}.}\tag{B4}
$$
对一组 $A$ 写 $J_A=I-T_A T_A^\dagger$、$\Delta_A=mq-\operatorname{tr}J_A$。由 B2，$J_A$ 和 $D_A$ 都不超过 $F_A$，即该组 $V_i$ 的列张成空间的正交投影。它们都具有相同的迹。单步平移幺正，等长相邻组的 $\Delta_A$ 因而相同。

若 $A$ 在 $B$ 之前，先从 $A$ 中任一格的均匀空白起步，查完 $A$ 中所有更晚的格再查 $B$ 全组，最多 $2m-1\le k$ 次。对起点求和，由 B2 的 $W$ 分解，
$$
 \Delta_A+\operatorname{tr}(J_A D_B)\le mq\epsilon .
$$
同时 $\operatorname{tr}(F_B-D_B)\le\Delta_B$。因此
$$
 \operatorname{tr}(J_A J_B)
 \le\operatorname{tr}(J_A D_B)+\operatorname{tr}(F_B-D_B)
 \le mq\epsilon .
$$
令 $J$ 为所有 $J_A$ 之和。对角项 $\operatorname{tr}J_A^2\le mq$，非对角项用上式，代入 $(\operatorname{tr}J)^2\le d\operatorname{tr}(J^2)$ 即得 (B4)。它对 $\epsilon$ 不趋零时也有用。这里 $mL\ge M/2$，故对 $0<\epsilon\le\epsilon_0<1$ 有统一的常数下界
$$
 d/q\ \ge\ c_{\epsilon_0}\min\{M,k/\epsilon\}.
$$

## B4　小误差时去掉分组损失的常数

**重返 B3。** 用完整的 $k$ 格作一组，过去只留每个未经测量的起点。这样前后合计不再需要两个半组。令 $x_+=\max(x,0)$，有
$$
 \boxed{\frac d q\ge
 (1-\epsilon-2\sqrt\epsilon)_+^2
 \frac{M}{1+M\epsilon/k}.}\tag{B5}
$$
这一界的首项在 B6 的两个范围可达。下面给出在矩阵不对易时仍有效的证明。

设 $A$ 是任意 $m\le k$ 个时刻，记 $B_A=VV^\dagger$。首先对所有 $0\le X\le I$ 证明
$$
 \operatorname{tr}X(B_A-D_A)\le mq(\epsilon+2\sqrt\epsilon).\tag{B6}
$$
由 B2，$Y$ 的算符范数不超过一，且 $\|V-Y\|_1=\|VC^\dagger\|_1\le\|V\|_F\|C\|_F\le mq\sqrt\epsilon$，这里 $\|\cdot\|_1$ 是迹范数。写 $V=Y+(V-Y)$，展开平方，得到
$$
 \operatorname{tr}(I-X)(D_A-B_A)\le2\|V-Y\|_1.
$$
加上 $\operatorname{tr}(B_A-D_A)=\|C\|_F^2$ 即得 (B6)。

固定实数 $a>0$，对厄米矩阵 $S$ 定义
$$
 h(S)=\max_{0\le Z\le aI}\{\operatorname{tr}(SZ)-\tfrac12\operatorname{tr}Z^2\}.
$$
最优的 $Z_S$ 就是把 $S$ 的每个本征值截入 $[0,a]$，由在 $S$ 的本征基中删去 $Z$ 的非对角元再逐个优化即可知。特别是 $S\ge0$ 时 $Z_S\le S$。对可行 $Z$，沿 $Z_S$ 到 $Z$ 的线段求导，有 $\operatorname{tr}(S-Z_S)(Z-Z_S)\le0$。故
$$
 h(S+D)\le h(S)+\operatorname{tr}(Z_S D)+\tfrac12\|D\|_F^2 .
$$
这是把目标在 $Z_S$ 展开后，用 $\operatorname{tr}D(Z-Z_S)-\|Z-Z_S\|_F^2/2\le\|D\|_F^2/2$ 得到的。代入 $D_A$，再用 (B6) 比较两个最优值，有
$$
 h(S+B_A)-h(S)
 \le\operatorname{tr}(S D_A)+mq/2+amq(\epsilon+2\sqrt\epsilon).
$$

现在依时间顺序处理全部 $M$ 格。先放不足 $k$ 的余数组（若有），随后全是整组。$S$ 为此前各组 $B$ 的总和。对每个先前格，各自从该格均匀空白起步，只查当前一组，故 $\operatorname{tr}(S D_A)\le q\epsilon$ 乘以先前格数。若 $M=uk+r$，$0\le r<k$，整个过程中的先前格数之和为 $ur+ku(u-1)/2\le M^2/(2k)$。最后 $S_{\rm end}$ 的迹为 $Mq$，在 $h$ 中代入 $aI$ 得
$$
 aMq-da^2/2
 \le h(S_{\rm end})
 \le q\epsilon M^2/(2k)+Mq/2+aMq(\epsilon+2\sqrt\epsilon).
$$
对 $a$ 优化即得 (B5)。$q=1$ 时还可把 $d$ 换成 $\psi$ 的循环子空间维数，即实际占据的不同步进相位数，因为此时所有投影及演化都保持该子空间。

## B5　怎样用有限能级做到，且不另加查询控制门？

先用 $d=s$ 维，$Q=|\psi\rangle\langle\psi|$，$\psi$ 是均匀振幅向量，$U$ 的相位为 $z_1,\dots,z_s$。定义
$$
 f(n)=\langle\psi,U^n\psi\rangle=s^{-1}\sum_i z_i^n.
$$
在任一选中表 $t_1,\dots,t_j$ 上，各次首次失败振幅 $a_i$ 满足
$$
 a_i=f(t_i)-\sum_{\ell<i} f(t_i-t_\ell)a_\ell,\qquad
 \Pr(\text{有失败})=\sum_i |a_i|^2 .\tag{B7}
$$
这由每一步扣掉空白投影所得，互斥的首次失败概率直接求和。设 $L_{i\ell}=f(t_i-t_\ell)$（$\ell<i$），其他元取零。$I+L+L^\dagger$ 是轨道向量的格拉姆矩阵，故 $2\operatorname{Re}\langle a,(I+L)a\rangle\ge\|a\|^2$，给出
$$
 \sum_i|a_i|^2\le 4\sum_i|f(t_i)|^2.
$$
这是 [Gao 量子并集界](https://arxiv.org/abs/1410.5688) 在本模型中的直接证明。若 $\max_{1\le n\le N}|f(n)|\le b$ 且 $kb<1$，由 $\|L\|\le kb$ 还得 $\sum_i|a_i|^2\le kb^2/(1-kb)^2$。

**有限域相位。** 取整数 $h\ge2$、素数幂 $s$。[Andersson 引理 1，原文第 3 页](https://arxiv.org/pdf/0706.4131#page=3) 给出 $s$ 个模为一的数，保证 $1\le n\le s^h-2$ 时 $|f(n)|\le(h-1)/\sqrt{s}$。具体取 $\mathbb F_{s^h}$ 的乘法生成元 $\omega$，让 $x$ 遍历 $\mathbb F_s$，用 $\omega+x$ 关于 $\omega$ 的离散对数作相位编号，分母为 $s^h-1$。于是只须
$$
 s^h\ge N+2,\qquad s\ge4(h-1)^2 k/\epsilon .\tag{B8}
$$
这些相位不随查询表变化。要实现任意空白秩 $q$，只需与 $q$ 维恒等系统作张量积。要另存 0 与 1 两个来源值，可按 V43 将两套互不干扰的演化各自嵌入相应指针方向。此时计入来源和指针的总维数至多 $6s$，并不声称所有写错的输入方向也是允许的空白准备。

**超长的期限。** 若 $N$ 很大，也可令各相位独立均匀。任意固定 $n\ne0$，对实部、虚部分开用有界独立变量的 Hoeffding 界得 $\Pr(|f(n)|^2>u)\le4e^{-su/4}$。把这 $N$ 个平方的前 $k$ 大之和记作 $Z$。对 $a=(4/s)\ln(4N/k)$，有 $Z\le ka+\sum_{n=1}^N(|f(n)|^2-a)_+$。对尾界积分得
$$
 \mathbb E Z\le \frac{4k}s[1+\ln(4N/k)].
$$
故 $s\ge (16k/\epsilon)[1+\ln(4N/k)]$ 时存在一张相位表同时保证全部查询表成功。没有假定不同 $n$ 下的相位和相互独立。

## B6　哪些范围已经能给出最优量级和首项？

记 $D_*$ 为 B1 均匀空白准备下给定 $q$ 的最小 $d/q$，或要求所有空白态都合格时的同一最小值。以下两种口径均成立。令 $x=k/\epsilon$，$0<\epsilon\le\epsilon_0<1$。

1. 若 $N\le x^h$，$h\ge2$ 固定，则
$$
 \boxed{D_*=\Theta_{h,\epsilon_0}\!\left(\min\{M,x\}\right).}\tag{B9}
$$
下界用 B3，上界在 B1 的准确循环和 B5 中取小的一个。为满足 (B8)，取不低于 $4(h-1)^2x$ 的最小二的幂即可。
2. 若 $\epsilon\to0$ 且 $M/x\to0$，则 $D_*\sim M$，由 B4 和准确循环夹出。此结论允许 $k$ 等于 $N$。
3. 若 $k\epsilon\to0$、$N/x\to\infty$ 且 $N\le x^2$，则
$$
 \boxed{D_*\sim k/\epsilon .}\tag{B10}
$$
下界用 B4。上界在 B5 取 $h=2$，改用 $kb^2/(1-kb)^2$ 界。当 $s\ge(\sqrt x+k)^2$ 时，$k/(\sqrt s-k)^2\le\epsilon$，又有 $s^2\ge N+2$。由素数定理可取不小于该阈值、与其比值趋于一的素数 $s$。因 $k/\sqrt x=\sqrt{k\epsilon}\to0$，得所需首项。
4. 若 $k$ 和 $\epsilon\in(0,1)$ 固定，$N\to\infty$，则每个固定 $q$ 下 $D_*=\Theta(\ln N)$。上界用 B5 随机谱。下界不需均匀初态。选整数 $L\ge3$ 使 $\cos(2\pi/L)>\sqrt\epsilon$。去掉一条公共相位，把占据的 $s$ 个相位的其余 $s-1$ 个相对角各分成 $L$ 段。若 $M>L^{s-1}$，两个时刻落入同一小盒，差格的回归振幅模大于 $\sqrt\epsilon$，与 V43 的单次约束矛盾。

这些结论都不承诺可免费设置无限精细的能量差。若额外强制在每个单位时间内都可任意连续选时，离散差集的上界不自动适用。

## B7　超过多项式期限，能否把查询次数带入对数界？

**重返 B6 的第四项。** 取秩一空白，但允许任意概率权重和任意多重相位。令 $Z$ 为 $|f(1)|^2,\ldots,|f(N)|^2$ 的前 $k$ 大之和。在 (B7) 中，一行的差格互异，故 $\|L\|_F^2\le kZ$。选择取到 $Z$ 的表，若 $k\epsilon<1$，则
$$
 \sqrt Z\le(1+\sqrt{kZ})\sqrt\epsilon,\qquad
 Z\le\frac{\epsilon}{(1-\sqrt{k\epsilon})^2}.
$$
设 $y=(k/\epsilon)(1-\sqrt{k\epsilon})^2$。有 $|f(n)|^2>1/y$ 的正差格最多 $k-1$ 个。按时间先后给 $0,\ldots,N$ 着色，避开这些差格所连到的较早时刻的颜色，$k$ 种颜色就够。最大色类有 $J\ge M/k$ 个向量，互异两向量的内积模平方至多 $1/y$。

将每个向量作 $\ell$ 次张量幂，所得向量落在维数 $\binom{s+\ell-1}{\ell}$ 的对称空间内，$s$ 为实际占据的不同步进相位数。格拉姆矩阵迹为 $J$，平方迹至多 $J+J(J-1)y^{-\ell}$。故
$$
 \binom{s+\ell-1}{\ell}\ge \frac{J}{1+(J-1)y^{-\ell}}.
$$
若 $y\ge4e$ 且 $M/k\ge y$，取 $\ell=\lfloor\ln(M/k)/\ln y\rfloor$，右侧至少 $y^\ell/2$。由二项式上界 $(e(s+\ell-1)/\ell)^\ell$ 得 $s\ge\ell y/(4e)$。例如 $k\epsilon\le1/4$ 时 $y\ge x/4$，这在超长记录区补上了随查询数增加的代价。与 B5 随机谱上界相隔至多一个对数因子量级，尚未确定最优常数。

## B8　允许许多空白方向，却只用一个特殊初态

**重返 B3。** 现在只要求一个指定的 $\rho=Q\rho Q$ 工作。不能把对这个初态的保证直接替换成对空白基的平均。先证一条关于任意有序投影 $R_j=I-Q_j$ 的估计，不要求它们来自同一动力学。

假设从单位向量 $v$ 起步，$m$ 次查询的每个子表（保留原顺序）联合失败概率都不超过 $\epsilon$。则
$$
 \|R_m\cdots R_1v-v\|\le(2+\ln m)\sqrt\epsilon.\tag{B11}
$$
若只对一个初态纯分解的平均失败概率有保证，左侧改成向量差的均方根仍成立。

**证明。** 各次查询独立地以概率 $p$ 保留，成功路径向量的平均为 $T(p)v$，其中 $T(p)=A_m\cdots A_1$、$A_j=I-pQ_j$。写 $T_{<j}$ 和 $T_{>j}$ 表示保留相应范围的因子。首次失败概率求和，再对向量取 Jensen 界得
$$
 p\sum_j\|Q_j T_{<j}(p)v\|^2\le\epsilon.
$$
对纯分解平均时，此式左侧也只需对 $v$ 求平均。另一边用 $I-A_j^2=p(2-p)Q_j$ 作望远镜求和，
$$
 \sum_j T_{>j}(p)Q_j T_{>j}(p)^\dagger
 \le\min\{m,[p(2-p)]^{-1}\}I .
$$
对 $T(p)$ 求导，导数是 $-\sum_j T_{>j}Q_j T_{<j}$。将左侧因子横向拼成分块行算符，结合前两式，得
$$
 \|T'(p)v\|\le \sqrt{\epsilon/p}\min\{\sqrt m,1/\sqrt p\}
$$
（平均版用均方根范数）。从零积分到 $1/m$ 给 $2\sqrt\epsilon$，再积分到一给 $\sqrt\epsilon\ln m$。两端 $T(0)=I$、$T(1)=R_m\cdots R_1$，即证。论证也适用于未归一的起始向量，此时失败概率指起始平方范数减末端平方范数。

## B9　指定初态下的有限维数代价

沿用 B3 的 $m,L$ 和分组。对任意秩的初态与空白投影，只要 (B1) 成立，就有
$$
 \boxed{d\ge
 \frac{mL(1-\epsilon)^2}{1+(L-1)\epsilon(3+\ln m)^2}.}\tag{B12}
$$
因此即使允许特别挑选一个空白方向，也不能据此让保留任意多次查阅都降回单次的成本。

将 $\rho$ 作纯分解。每次取其中一份 $\psi$，同时用于所有组和所有起点。把 B2 中 $W_i$ 的空白列块改成只从 $U^{-t_i}\psi$ 起步得到的单列，拼成矩阵 $W_A$。则 $W_A W_A^\dagger\le I-T_A T_A^\dagger$。由 (B1) 对 $\psi$ 求平均有 $\mathbb E\|W_A\|_F^2\ge m(1-\epsilon)$。对组 $A$ 早于组 $B$，给定 $A$ 中任一列，以该列为起点，后面 $B$ 中每个子表增加的平均失败都不超过 $\epsilon$，因为连同产生该列的查询一共至多 $2m-1$ 次。用 B8 再对列求和，
$$
 \mathbb E\|T_BW_A-W_A\|_F^2\le m(2+\ln m)^2\epsilon .
$$
置 $J_B=W_B W_B^\dagger$。由 $T_B T_B^\dagger\le I-J_B$ 得
$$
 \|W_B^\dagger T_B W_A\|_F^2
 \le\operatorname{tr}J_B(I-J_B)\le m-\operatorname{tr}J_B.
$$
末步利用 $J_B$ 的秩至多 $m$。取均方根并用三角不等式，得 $\mathbb E\operatorname{tr}(J_A J_B)\le m(3+\ln m)^2\epsilon$。最后对 $J=\sum_A J_A$ 用 $(\mathbb E\operatorname{tr}J)^2\le d\,\mathbb E\operatorname{tr}(J^2)$，得 (B12)。这个推广还没有 B4 那样的首项，尤其不能把这里的对数损失当成物理必需。

## B10　三维记录器只查一次能拿到最优，连查两次却过不了一半

取 $d=3,N=6$，允许任选空白投影和初态。对一次查询，最优的最坏成功率恰为 $7/9$。**每一台**达到这个最优值的装置，若改在第 1 格和第 2 格连续查询，两次都成功的概率恰为 $35/81$。

**一次。** 对初态纯分解中每个 $\psi$，写 $f(n)=\langle\psi,U^n\psi\rangle$、$S=\sum_{t=0}^6|U^t\psi\rangle\langle U^t\psi|$。有
$$
 7+2\sum_{n=1}^6(7-n)|f(n)|^2=\operatorname{tr}(S^2)\ge49/3 .
$$
每个 $|f(n)|^2$ 至多为相应单次空白概率。对 $\psi$ 平均，单次最坏失败率至少 $2/9$。取 $z=e^{2\pi i/7}$、三个相位 $1,z,z^3$ 和均匀振幅，除零外模七的六个差值恰各出现一次，故 $|f(n)|^2=(3-1)/9=2/9$（$1\le n\le6$）。空白取这一方向即达标。

**为什么别的最优装置也一样？** 取等要求每个纯分量都满足 $S=7I/3$，且每个 $QU^n\psi$ 都平行于 $\psi$。所有轨道向量张成三维，故 $Q$ 只有这一维，初态必纯。再用 $USU^\dagger=S$ 知 $U^7\psi$ 与 $\psi$ 平行。去掉公共相位后，轨道张成性给出 $U^7=I$，三条相位互异，$S$ 的对角元给出权重都是 $1/3$。六个日期的空白概率只能都等于 $2/9$，作七点离散傅里叶逆变换，知三个相位编号的有序非零差各出现一次。平移并乘一个非零模七因子，把前两个编号化为 0、1，第三个只能为 3 或 5。后者经 $x\mapsto1-x$ 化为 3。

**再查一次。** 对 $D=\{0,1,3\}$，$\operatorname{Re}(\overline{f(2)}f(1)^2)=-1/27$。确实，把 27 项中 $x+y-2u$ 对七取余（$x,y,u\in D$），零恰有三项。映射 $x\mapsto 2x+1$ 置换 $D$，因此三个非零相反数对的总次数相等，各为八。实部之和是 $3+8\sum_{j=1}^3\cos(2\pi j/7)=-1$。平移和乘任意非零因子不改变这个实部。由 (B7)
$$
 1-|f(1)|^2-|f(2)-f(1)^2|^2
 =1-\frac{46}{81}=\frac{35}{81}.
$$
两次读取作用在同一台装置上。这个数不能靠把两次独立试验的成功率相乘得到。这里也没有假设所有三维装置针对两次查询的最优解都必须先把单次成绩做到最高。

[复算程序](queries.py) 检查首次回归矩阵、分组迹界、随机删表、有限域相位、不同空白秩、三维例子的全部最优相位组。解析证明中的全称结论不依赖随机抽样。
