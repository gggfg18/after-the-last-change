# E　把原来的答案留在机器里面

## E1　用一台机器完成两种验收

**重返 D1、D8、B03、B34、L21。** 不再给验收者提供外来的起点标签。设 $\rho_i^0,\rho_i^1$ 是等待前后各支，未归一且每列总质量为一。整机两态为 $\rho^j=\sum_i\rho_i^j$。设
$$
 V=\tfrac12\sum_i\|\rho_i^0-\rho_i^1\|_1,\qquad
 \Delta=\tfrac12\|\rho^0-\rho^1\|_1,\qquad
 e_j=1-\sum_i\operatorname{tr}M_i\rho_i^j.
$$
同一个正算符值测量 $\{M_i\}$ 必须不知自己处在两端中的哪一端就能认出旧标签。若改用两个依赖日期的解码器，实际上已给了待猜的答案。

若两次都绝不读错，标签对应的各支在两个日期都支撑于同一个 $M_i$ 的特征值一空间。不同答案的这些空间正交。对分块矩阵迹范数求和即得 $V=\Delta$。特别是整机平稳时，即使起点能分成会动的若干条件态，也没有一份同时满足以上要求的无误旧记录可供调用。

## E2　保留旧答案允许出错

无论两端由怎样的动力学联系，都有
$$
 \boxed{0\le V-\Delta\le l(e_0)+l(e_1),\qquad
 l(e)=\tfrac12\big(\sqrt{4e-3e^2}+e\big).} \tag{E1}
$$
左边来自丢标签。对每个整机态使用同一个数学比较通道 $X\mapsto\bigoplus_i\sqrt{M_i}X\sqrt{M_i}$。在每个真实分支先归一，设其读错率为 $e$。错误标签的全部输出迹为 $e$。正确标签块取一份纯化向量 $\psi$，与 $\sqrt{M_i}\psi$ 比较，后者平方范数为 $1-e$ 且内积至少 $1-e$。两秩一矩阵的迹范数差至多 $\sqrt{(2-e)^2-4(1-e)^2}$。丢掉纯化只会降低它。按先验平均，$l$ 的凹性给出每端的半范数误差至多 $l(e_j)$。两端比较通道相同，故中间一段至多 $\Delta$。这里通道只用于不等式，没有另向机器提供一次物理重置。

首阶系数不能统一降低。两位正交基的等权分支分别整体旋转 $-\theta$ 与 $+\theta$，沿原基猜。两端 $\rho^j=I/2$，$e_0=e_1=\sin^2\theta$，而 $V=\sin(2\theta)$，取小正角即见。两端能由固定旋转联系。此例的 $I/2$ 对非平凡旋转生成元在有限正温下并非其吉布斯态。

## E3　只有一开始无误，整机又平稳

再设 $\rho_i^1=U\rho_i^0U^*$、$\rho^0=\rho^1=\rho$，且起点完美可读。若按起点解码器到终点再读，恰有更强的
$$
 V^2\le e_1 .
$$
在 $\rho$ 支撑上起点解码器退化为各块的投影 $P_i$，它们与 $\rho$ 对易。终点实际分块为 $Q_i=UP_iU^*$，也与 $\rho$ 对易。在每个正特征值 $r$ 的空间中，两个投影秩相同，记为 $k_i$。$\|P_i-Q_i\|_1\le\sqrt{2k_i}\|P_i-Q_i\|_2$，后项平方为 $2(k_i-\operatorname{tr}P_iQ_i)$。乘 $r/2$ 再在标签和特征空间上用 Cauchy 不等式，第一因子平方为 $\sum r k_i=1$，第二因子平方为 $e_1$。等权二态从原基出发旋转任意小于直角的角度取等。

## E4　初始自由能里有多少真正用在计时

**重返 W33、M32、B73。** 现在 $\rho^0=\rho$、$\rho^1=U\rho U^*$，沿用 D1 的整机和时间。定义 $\bar\rho$ 为按 $H$ 的不同能量去掉跨块相干后的态，保留简并块。直接展开有
$$
 D(\rho\Vert\gamma)=A+D(\bar\rho\Vert\gamma),
 \qquad A=D(\rho\Vert\bar\rho).
$$
$\ln\bar\rho$ 与 $\ln\gamma$ 对能量都分块对角，迹可先用 $\bar\rho$，零特征值按支撑处理。$\bar\rho$ 是平稳态。时间演化后的相对熵 $D(\rho^1\Vert\bar\rho)$ 也等于 $A$。用两端的平均态 $\hat\rho$ 作中间参照，可把这两个散度的平均拆成两态相对 $\hat\rho$ 的平均散度与 $D(\hat\rho\Vert\bar\rho)$。前者至少为执行最优二元判别后得到的互信息。因此
$$
 D\ge A\ge\ln2-H_2((1-\Delta)/2)\ge\Delta^2/2 .
$$
这里 $H_2$ 用自然对数，第一处信息下界来自由是否猜错即可恢复二元真值。后一个不等式可对 $\Delta$ 连续求导两次核对。此界对所有等待一致。它还说明即使静止标签保存了大量自由能，只要没有跨能量相干，就不能从同一自由演化的单次整机态读出共同等待。

对 $m$ 个等间隔日期，同样分解给出 $A\ge\ln m-H_2(e)-e\ln(m-1)$，$e$ 为均匀日期的平均判错率。满分时 D8 内置装置恰有 $A=\ln m$，其余费用为 $\ln R_m$。这一分法针对整机随共同等待而变的能力，已装入机器的相对程序仍须另查。

## E5　固定一个很短的期限，界能否更紧

**重返 D5。** 只问整机的两日区分度至少为 $v$，不另外给分支。设最低相对熵的下确界为 $J_g(v)$。该题也描述 E1 中附有稳定标签的最省任务，因为单标签已被允许，而独立平衡的静态标签寄存器可加到任意装置上。对于 $g>0$ 记
$$
 K_g=\max_{z>0}\frac{\tanh z}{z}\sin^2(gz).
$$
最大值存在，正且小于一。则
$$
 \boxed{\lim_{v\downarrow0}\frac{J_g(v)}{v^2}=\frac1{2K_g}.} \tag{E2}
$$
另有任意 $v$ 都能用的下界
$$
 J_g(v)\ge \sup_{u\ge0}\{uv-\ln[1+u^2K_g/2+e^u-1-u-u^2/2]\}.
$$
可和 E4、D5 的下界取最大值。以下分别证明这两式。它们不宣称已经解出 $0<v<1$ 的全部整机最优曲线。

## E6　对所有维数统一控制误差

选自伴收缩 $S$ 使 $B=(S-U^* S U)/2$ 满足 $\operatorname{tr}\rho B=\Delta$。有 $\|B\|\le1$、$\operatorname{tr}\gamma B=0$。取 $\exp(\ln\gamma+uB)$ 归一化作为相对熵第二项，非负性给出 $D\ge u\Delta-\ln\operatorname{tr}\exp(\ln\gamma+uB)$。

用 Duhamel 展开该迹。第 $n$ 阶系数是单纯形积分，积分项形如 $\operatorname{tr}\gamma^{a_0}B\gamma^{a_1}\cdots B\gamma^{a_n}$，$a_j\ge0$ 且和为一。Schatten Hölder 不等式用指数 $1/a_j$ 及 $B$ 的无穷范数，各项模至多一。故三阶及以后余项至多 $e^u-1-u-u^2/2$，不依赖能谱或维数。一次项为零，二次系数乘二为
$$
 \int_0^1\operatorname{tr}\gamma^a B\gamma^{1-a}B\,da
 =\sum_{jk}\frac{w_j+w_k}{2}\frac{\tanh z_{jk}}{z_{jk}}
 \sin^2(gz_{jk})|S_{jk}|^2,
 \quad z_{jk}=\tfrac12|\ln(w_j/w_k)|.
$$
第一步可将两个相邻的外侧热幂在迹下合并，再将中间幂及其补数对称化。第二步积分得对数平均。零间隔项按连续值。用 $\operatorname{tr}\gamma S^2\le1$ 得该和至多 $K_g$。这证明 E5 下界。选 $u=v/K_g$ 给 $J_g(v)\ge v^2/(2K_g)-O_g(v^3)$。

## E7　只用两级达到小信号首项

选取 E5 中的任一最优 $z$，令 $\beta H=-zZ$，$X,Z$ 为 Pauli 矩阵。取
$$
 \gamma=(I+\tanh z\, Z)/2,\quad
 \rho=\gamma+bX/2,\qquad b=v/|\sin(gz)|.
$$
固定 $g$ 后，$v$ 充分小即有 $b^2+\tanh^2 z<1$。相干分量转过 $2gz$，故 $\Delta=v$。能量分布未变，费用为
$$
 D=H_2((1+\tanh z)/2)-
 H_2\big((1+\sqrt{\tanh^2 z+b^2})/2\big)
 =\frac{v^2}{2K_g}+O_g(v^4).
$$
这与 E6 合并证明式 E2。求 $K_g$ 时可只看首个半波的前半段，因为 $\tanh z/z$ 递减，而正弦平方从零到一已经取遍。这是一项可控制任意有限设备的局部优化结果。

## E8　没有独立的空白纸时还能断言什么

**重返 B34、B70、Z01。** 假如某次实验连同原始开关、准备程序、能源和纸张都在同一台机器里，其初态已经全热平衡。对任何固定的终端读数，早开始或晚开始的整机统计不变。若还声称自己有一份可从这台机器无误读出的开机条件，并且给定它后能观察到共同等待差别，那么 B2 排除这份分解。若把旧答案一直保存到终点，单用 E1 已足以排除这种差别。

这些结论没有把所有多时相关压成常数。A 篇给出同一台机器在不同格点的精确关联。它们也不能把已经允许的重新制备直接删掉。必须查明非选择操作究竟使整机偏离了热态多少、有没有把原始标签留给系统之外的人、所说的起点是否经过另一次筛选。只有所有内部前后文都无法区分等待与省略，才可引用 Z01。

## E9　接近最佳灵敏度会迫使哪些能级配对

**重返 E5–E7。** 新增二阶估计的近等号分析。固定 $g>0$，记
$$
 k(z)=\frac{\tanh z}{z}\sin^2(gz),\qquad
 K=K_g=k(z_*),\quad d=2z_*,\quad q=\sin(gz_*).
$$
最大点唯一且 $k''(z_*)<0$。由 E7 只需看 $0<z\le\pi/(2g)$。对数导数 $2g\cot(gz)-1/z+2/\sinh(2z)$ 严格递减，因为 $2g^2/\sin^2(gz)\ge 2/z^2$。两端导数异号。

取 E6 的最优 $S$ 为自伴酉，零特征值所在方向也选符号。令 $A=\ln\gamma$，$F(u)=\operatorname{tr}\exp(A+uB)$，$\delta=K-F''(0)$。按 $\gamma$ 的本征基设 $\omega_{jk}=\ln w_j-\ln w_k$。对 $B$ 作不改变 $F$ 的对角酉共轭，可将它写成
$$
 B_{jk}=i\sin(g\omega_{jk}/2)S_{jk}.
$$
这是因为 $U$ 略去标量后等于 $\gamma^{ig}$，故原乘子为 $(1-e^{-ig\omega_{jk}})/2$。E6 给出
$$
 \delta=\sum_{jk}w_j\big[K-k(|\omega_{jk}|/2)\big]|S_{jk}|^2 .
$$
以下各常数只依赖固定的 $g$ 和所选截断，不依赖维数或能谱。

用 $|Y|_\gamma^2=\operatorname{tr}\gamma YY^*+\operatorname{tr}\gamma Y^*Y$ 计误差。令 $f_+$ 为在 $d$ 附近取一、支撑在 $(3d/4,5d/4)$ 内的实光滑截断，$0\le f_+\le1$，$f_-(x)=f_+(-x)$。用乘子 $f_\pm(\omega_{jk})$ 作用在 $S$ 上得 $V_\pm$，其中 $V_-=V_+^*$，记 $V=V_++V_-$。再将上述正弦乘子分别作用在 $V$ 和 $S-V$ 上得 $G$ 和 $X$，于是 $B=G+X$。由最大点的严格二阶下降及远处的一致亏损，
$$
 |S-V|_\gamma+|X|_\gamma+
 \sum_{\sigma=\pm1}|[A,V_\sigma]-\sigma d V_\sigma|_\gamma=O_g(\sqrt\delta).
$$
对 $|a|\le 3$，$\gamma^a V_\sigma\gamma^{-a}$ 和 $\gamma^a G\gamma^{-a}$ 的算符范数一致有界。相应乘子含因子 $e^{a\omega}$，紧支撑且前两阶导数一致有界，所以其傅里叶变换的绝对积分一致有界。傅里叶反演把该乘法写成酉共轭 $\gamma^{it}S\gamma^{-it}$ 的加权积分。还有
$$
 \left|\gamma^a G\gamma^{-a}
 -\sum_{\sigma=\pm1}i\sigma q\,e^{a\sigma d}V_\sigma\right|_\gamma
 =O_g(\sqrt\delta),
$$
因为每条带上的乘子差在中心为零且斜率有界。

上述受控因子在左右乘法中保持误差的阶。确实 $|Y|_\gamma$ 用到 $\sqrt\gamma Y$ 和 $Y\sqrt\gamma$ 两个 Hilbert–Schmidt 范数，把 $\sqrt\gamma$ 穿过一个因子时只需控制其正负半次共轭。对 $S$ 自身不能这样做，但由
$V^2-I=(V-S)V+S(V-S)$ 可先估计右乘 $\sqrt\gamma$ 的范数，左侧用自伴性。故 $|V^2-I|_\gamma=O_g(\sqrt\delta)$。按能差分开，$V_+^2,V_-^2$ 和 $V_+V_-+V_-V_+-I$ 的支撑两两不交，所以三者分别都有同阶误差。

置 $P=V_+V_-, Q=V_-V_+$。由上述乘法规则得到 $|P^2-P|_\gamma+|Q^2-Q|_\gamma=O_g(\sqrt\delta)$，例如 $P^2-P=P(P+Q-I)-PQ$ 且 $PQ=V_+V_-^2V_+$。由对易子的乘积法则还有 $|[A,P]|_\gamma+|[A,Q]|_\gamma=O_g(\sqrt\delta)$。最后
$$
 (\operatorname{tr}\gamma P,\operatorname{tr}\gamma Q)
 =\frac{(e^d,1)}{1+e^d}+O_g(\sqrt\delta).
$$
两项之和由 $P+Q$ 得到，第一项减第二项的 $e^d$ 倍等于 $\sum_{jk}w_k(e^{\omega_{jk}}-e^d)|(V_+)_{jk}|^2$，用带内斜率和 Cauchy 不等式即得。

## E10　整机最小费用的四次项

**重返 E9。** 当 $g$ 固定且 $v\downarrow0$，
$$
 \boxed{
 J_g(v)=\frac{v^2}{2K}+
 \frac{q^4(\tanh z_*-z_*/\cosh^2 z_*)}{8z_*^3 K^4}v^4+O_g(v^6).} \tag{E3}
$$
下面比较 $F$ 与二能级模型的配分函数
$$
 F_*(u)=\frac{\cosh\sqrt{z_*^2+q^2u^2}}{\cosh z_*}.
$$
后者取 $\beta H=-z_* Z$，$S$ 为 Pauli 矩阵 $\sigma_x$。E9 的窄带分解在此恰为 $V_+=|0\rangle\langle1|$ 和 $V_-=V_+^*$。

使用 E6 的单纯形展开。迹内首尾的热幂合并后，每项都是若干个 $\gamma^{a_j} B$ 因子的迹，$a_j\ge0$ 且和为一。先把 $B$ 展成 $G+X$。只有 $G$ 的项可将热幂依次移到末尾，使各 $G$ 变为 $\gamma^a G\gamma^{-a}$，$a$ 是此前的累计幂。由 E9，每个可换为两条带的常数倍之和，总迹误差 $O_g(\sqrt\delta)$。三次和五次的每个循环符号串都有相邻同号。四次除交替串外也都如此。相邻同号若跨越首尾，可先在原来的迹中循环移位，把它放在内部，再按该顺序作上述替换。每个方向可先用 $G$ 对应的单条带展开。此时 $V_\pm^2$ 的估计使该项为 $O_g(\sqrt\delta)$。三次更强，任意三个带内能差之和不可能为零，故三次全 $G$ 项恒零。四次交替串只需计算 $P^2,Q^2$ 的热平均，由 E9 它们与二能级模型之差也是 $O_g(\sqrt\delta)$。

考虑含有 $X$ 的项。将每个 $X$ 后到下一个 $X$ 之前的热幂右移，经过的 $G$ 作相应共轭，得到 $\prod_j\gamma^{a_j} X W_j$ 的迹，$W_j$ 是受控因子的乘积或单位。若某个 $a_j\ge1/2$，取出 $\gamma^{1/2}X$ 用 Hilbert–Schmidt 范数，其余部分用 Schatten Hölder，得到 $O_g(\sqrt\delta)$。若每个 $a_j\le1/2$，则得到 $O_g(\delta)$。确实对 $0<a\le1/2$，
$$
 \|\gamma^a X\|_{1/a}^{1/a}
 \le\|X\|^{1/a-2}\operatorname{tr}X^*\gamma X .
$$
在 $X^*\gamma^{2a} X$ 的正交特征基上对每个单位向量 $v$，把 $\gamma^{2a}$ 的凹幂 Jensen 不等式用于 $Xv/\|Xv\|$，再取 $1/(2a)$ 次方并求和即得。故每个范数至多为常数乘 $\delta^a$，零幂用算符范数。以上已足够处理四、五次。

三次含有 $X$ 的项均为 $O_g(\delta)$，需另核对以下细节。

* 只有一个 $X$ 时写成 $\operatorname{tr}\gamma X W$，$W$ 为两个共轭 $G$ 的积。按 E9 替换 $W$，用 $|X|_\gamma=O_g(\sqrt\delta)$ 得迹误差 $O_g(\delta)$。同号项含 $V_\pm^2$，也是此阶。异号项如 $\operatorname{tr}\gamma X P$，在矩阵元中用 $|\sin(g\omega/2)|\le g|\omega|/2$，得上界 $(g/2)|S-V|_\gamma |[A,P]|_\gamma$，$Q$ 同理。
* 有两个 $X$ 时写成 $\operatorname{tr}\gamma^{1-a} X\gamma^a X W$。平分两端的热幂，第一因子 $\gamma^{(1-a)/2}X\gamma^{a/2}$ 的 Hilbert–Schmidt 范数由加权算术几何平均至多为 $|X|_\gamma$。第二因子 $\gamma^{a/2}XW\gamma^{(1-a)/2}$ 将末尾热幂移过 $W$，同样至多为常数乘 $|X|_\gamma$。
* 有三个 $X$ 且某个幂大于半时，把这个幂分给相邻两个 $X$，另两个较小的幂各留给其中一个，使这两个因子各带总计半次的热幂。沿用上一条的两个 Hilbert–Schmidt 估计，余下的 $X$ 用算符范数。

于是 $F'''(0)=O_g(\delta)$，四、五次导数与 $F_*$ 的相应导数之差为 $O_g(\sqrt\delta)$。高阶用 E6 的统一余项。充分小的正 $u$ 满足
$$
 F(u)-F_*(u)\le
 -\delta u^2/2+O_g(\delta u^3+\sqrt\delta\,u^4+u^6)
 \le O_g(u^6).
$$
最后一步把 $\sqrt\delta$ 当作变量配方。取 $u$ 满足 $(\ln F_*)'(u)=v$，则 $u=v/K+O_g(v^3)$。E6 给出下界 $uv-\ln F_*(u)-O_g(v^6)$。反向用二能级模型，取初态 $\rho=\exp(\ln\gamma+uB)/F_*(u)$，则 $\operatorname{tr}\rho B=v$ 已保证 $\Delta\ge v$，其相对熵恰为 $uv-\ln F_*(u)$。最后展开
$$
 \ln F_*(u)=Ku^2/2-
 \frac{q^4(\tanh z_*-z_*/\cosh^2 z_*)}{8z_*^3}u^4+O_g(u^6)
$$
即得式 E3。这里优化的是固定时间比例下的小信号极限，余项常数不要求对 $g$ 一致。
