# A　最后一只钟仍在走，多久以后读不出来？

**重返 [D64](../window-time/blank-time.md)、[M06–M08](../horizon-clock/quantum.md)、[Y05](../time-equivalence/classification.md)。** 把空白中的惰性记忆替换成一个可演化的量子系统。先只在两端接触它，中途既不读也不控制。M06 用平衡态假设比较两天，M08 关心固定读头能否永久报准年龄。本篇允许每道题重新选择最佳输入、辅助和读法，先求从整个晚期候选表能读出的信息，再求恢复判别所需的复制数。

## A1　定义一只钟的全部晚期信息

令 $\Phi_t$ 为从进入到出来的量子通道，输入输出维数固定为 $d$。允许在进入前准备与选项独立的输入和惰性辅助，出来后联合测量。环境不可访问，无免费后选择。允许任意有限的候选表、先验、辅助和答案，记
$$
 C_1(U)=\sup_{t_j\ge U} I(j;Y),\qquad
 v(s,t)=\tfrac12\|\Phi_s-\Phi_t\|_\diamond .
$$
互信息用自然对数，除以 $\ln 2$ 为比特。$v$ 是最大全变差，等先验二选一最佳正确率为 $(1+v)/2$。固定实际输入时可以纯化并把纯化空间交给读者，Schmidt 分解使所需辅助维数不超过 $d$。这也说明 $C_1\le2\ln d$，直接用输出与辅助的维数和 Holevo 界。通道辨别的操作解释见 [Watrous，第 3.3.2 节](https://johnwatrous.com/wp-content/uploads/TQI.pdf#page=174)。

取归一化最大纠缠态 $|\Omega\rangle=d^{-1/2}\sum_j|j,j\rangle$ 和 Choi 态
$$
 J_t=(\Phi_t\otimes{\rm id})(|\Omega\rangle\langle\Omega|),\qquad
 D(s,t)=\|\sqrt{J_s}-\sqrt{J_t}\|_2,\qquad
 R_0(U)=\sup_{s,t\ge U} D(s,t)^2 .
$$
这里二范数是 Hilbert–Schmidt 范数。对任意通道族，常数仅依赖 $d$，
$$
 \boxed{c_d R_0(U)\le C_1(U)\le C_d R_0(U).} \tag{A1}
$$
这个估计保留了近零概率的贡献，不需要通道趋近一个满秩输出。

**下界。** 对两份密度矩阵 $\rho,\sigma$，记 $F=\|\sqrt\rho\sqrt\sigma\|_1$ 为根保真度。存在测量使两份概率律的平方根重叠为 $F$。满秩时在 $M=\rho^{-1/2}(\sqrt\rho\,\sigma\sqrt\rho)^{1/2}\rho^{-1/2}$ 的本征基测量即可，因为 $M\rho M=\sigma$。奇异时加少量满混合态后取收敛子列。另有 $F^2\le\operatorname{Tr}\sqrt\rho\sqrt\sigma$。取实现迹范数的幺正 $V$，对 $\rho^{1/4}\sigma^{1/4}$ 和 $\sigma^{1/4}V\rho^{1/4}$ 用 Hilbert–Schmidt 的 Cauchy 不等式，第二项模方至多为一。因而上述测量的平方根距离平方 $2-2F$ 至少为 $\|\sqrt\rho-\sqrt\sigma\|_2^2/2$。用两者等先验，记混合律为 $m$。每个相对熵 $D_{\rm KL}(p\Vert m)\ge\sum(\sqrt p-\sqrt m)^2$，再用三角不等式，互信息至少为两律平方根距离平方的四分之一。取最大纠缠输入即证。

**上界。** 每个纯输入可由 $I\otimes B$ 作用在 $|\Omega\rangle$ 上得到，$\operatorname{Tr}B^\dagger B=d$。测量拉回后有 $p_j(y)=\operatorname{Tr}E_y J_{t_j}$，$E_y\ge0$，$\sum E_y=I\otimes B^\dagger B$。固定答案 $y$，$\sqrt{p_j(y)}=\|\sqrt{E_y}\sqrt{J_{t_j}}\|_2$ 的振幅至多 $\sqrt{\operatorname{Tr}E_y\,R_0}$。对非负随机数 $X=p_j(y)$ 和独立副本 $X'$，用 $\ln u\le u-1$ 得
$$
 \mathbb E X\ln(X/\mathbb EX)
 \le\frac{\mathbb E(X-X')^2}{2\mathbb E X}
 \le 2\,\operatorname{osc}(\sqrt X)^2 .
$$
全零项略去。对 $y$ 求和得 $2d^2 R_0$。式 (A1) 也适用于任意指定日期子集。

## A2　有限维时齐动力学会不会在某一秒彻底停住？

设 $\Phi_t=e^{t\mathcal L}$ 对 $t\ge0$ 都完全正且保迹，$\mathcal L$ 为固定的有限矩阵。没有假定详细平衡。关于这种演化的长期结构，参见 [Baumgartner 与 Narnhofer](https://arxiv.org/abs/0806.3164)。以下给出这里用到的谱论证。

通道在有限维中一致有界。因此 $\mathcal L$ 的特征值实部非正，虚轴上没有非平凡 Jordan 块。按不同实数 $\omega$ 写虚轴特征投影 $P_\omega$，则
$$
 \Psi_t=\sum_\omega e^{i\omega t}P_\omega,\qquad
 \Phi_t=\Psi_t+O((1+t)^m e^{-a t})
$$
若有衰减项，这里 $a>0$ 是最小衰减率，$m$ 是该速率下最大 Jordan 块长度减一。否则余项严格为零。把整数时刻的相位点放在有限维环面，取彼此越来越近且相隔越来越远的子列差，得到 $t_j\to\infty$、所有相位同时趋一。于是 $\Psi_t=\lim_j\Phi_{t+t_j}$ 对每个实数 $t$ 都是通道，$\Psi_0=P$ 幂等，$\Psi_s\Phi_t=\Phi_t\Psi_s=\Psi_{s+t}$。下文将 $\Psi_t$ 称为保留下来的演化。

由 A1、有限维紧性及上述回归，
$$
 \boxed{C_1(U)\to0\quad\Longleftrightarrow\quad
 \operatorname{spec}(\mathcal L)\cap i\mathbb R=\{0\}.} \tag{A2}
$$
若有非零频率，取相位不同的两个固定时刻，同时加 $t_j$，两通道差不会消失。若只有零频率，$\Phi_t\to P$，$P$ 可以保留初态的部分记忆。记忆存在与还能看出等待长短是两个问题。

若从某个有限 $T$ 起通道恒定，则 $\Phi_T(\Phi_s-I)=0$ 对每个 $s>0$ 成立。矩阵指数可逆，左乘逆矩阵得到 $\Phi_s=I$，故 $\mathcal L=0$。逆矩阵不必是可实施的通道。这里用到的是有限维时齐半群，不能把结论自动用于 [D 篇](exact-end.md) 的约化动力学。

## A3　残留频率给出多少种时间区别？

令 $G$ 为相位向量 $(e^{i\omega t})_\omega$ 的闭包。每个 $g\in G$ 给出通道 $\Psi_g=\sum g_\omega P_\omega$。按 A1 的实验定义，令 $C(G)$ 为任取有限个此类通道的可读信息上确界。则
$$
 \lim_{U\to\infty} C_1(U)=C(G).
$$
下界由回归和任意固定有限实验的连续性。对上界，固定先验和输入后，测量可限于 $d^4$ 个结果。若有更多非零测量效果，它们在实向量空间线性相关，可沿此依赖对各效果正比例增减，分解成两个结果更少的测量。信息对固定先验的条件概率表凸，选择较好者并重复。现在将每个通道换成其 $\Psi_t$，整个表每行的全变差一致趋零。有限答案熵一致连续，同时控制总熵和各条件熵的平均。这也避免了把一个小概率差乘以没有上限的候选表长。

指定两段长等待 $s,t$ 的差，仅在所有残留相位都相同时才渐近不可见。准确地说，$v(s,t)\to0$ 等价于每个 $|e^{i\omega s}-e^{i\omega t}|\to0$。必要性在相应特征向量上检验即可。即使一个频率永久存在，也可能把相隔整个周期的日期完全混淆。

## A4　为什么只看衰减最慢的振幅还不够？

先取只有零频率的情形。令 $J_\infty$ 为 $P$ 的 Choi 态，$\Pi$ 为其支撑投影。定义
$$
 L(t)=\operatorname{Tr}[(I-\Pi)J_t],\qquad
 B(t)=\|J_t-J_\infty\|_2^2+L(t).
$$
则对一切充分大的 $t$，
$$
 \|\sqrt{J_t}-\sqrt{J_\infty}\|_2^2\asymp B(t).
$$
下界把平方根差乘回去，另用 $L(t)=\|(I-\Pi)(\sqrt{J_t}-\sqrt{J_\infty})\|_2^2$。上界将 $X=\sqrt{J_t}-\sqrt{J_\infty}$ 代入 $\sqrt{J_t}X+X\sqrt{J_\infty}=J_t-J_\infty$。右侧以 $J_\infty$ 的正特征向量为列时，反解范数统一有界，零特征向量对应的列平方和正好为 $L(t)$。

当 $\mathcal L\ne0$，定义 $R(U)$ 如下。第一项固定为 $(1+U)^{2m}e^{-2aU}$。若 $L$ 不恒为零，把 $L$ 的有限指数多项式合并同频项，取最慢实衰减率 $\beta$ 及该率下最高幂 $p$，再加 $(1+U)^p e^{-\beta U}$。恒零时略去第二项。则
$$
 \boxed{ C_1(U)\asymp R(U),\qquad
 R(U)=(1+U)^{2m}e^{-2aU}
 +\mathbf1_{\{L\not\equiv0\}}(1+U)^p e^{-\beta U}.} \tag{A3}
$$
第一项的下界在 Jordan 标准基中取最高次的矩阵元，再用 Choi 线性变换的范数等价。第二项中，最慢最高幂的系数是非零有限三角多项式。平移后各频率的系数只改变相位。它们在任意长度一的区间上的平方积分有统一正下界，因为有限个不同频率的 Gram 矩阵正定。因此 $[U,U+1]$ 上的上确界达到所列量级。再用极限点 $J_\infty$ 比较直径与半径，套 A1。$L\equiv0$ 只在这里表示所追踪的支撑外概率总为零。

## A5　两个看似同速的钟

以 $\lambda>0$ 为单位。第一只钟令非对角元乘 $e^{-\lambda t}$，对角元不变。极限 Choi 支撑由 $|00\rangle,|11\rangle$ 张成，$L=0$，故 $C_1\asymp e^{-2\lambda U}$。

第二只钟先让激发人口留存率为 $p=e^{-\lambda t}$，损失的人口全部回到底态，相干项另乘到同一个 $p$。这是普通振幅阻尼（相干因子 $\sqrt p$）再接独立相位阻尼（因子 $\sqrt p$）。极限通道重置到底态。用最大纠缠输入，支撑外概率恰为 $p/2$，所以 $C_1\asymp e^{-\lambda U}$。

两者偏离各自极限的通道范数都按 $e^{-\lambda t}$ 衰减。第一只要估计接近五五开的概率到底偏了多少。第二只只要见到一次幸存激发，就拿到了极限下不可能出现的证据。后者的平方根概率尺度较大。

## A6　纯退相干的精确二元公式

令对角元不变，第 10 元在两个候选下分别乘 $z,z'$，$|z|,|z'|\le1$。第 01 元取相应的共轭因子。纯输入写成 $|0\rangle u+|1\rangle v$，其中 $\|u\|^2+\|v\|^2=1$，允许任意辅助。输出差只剩两个互为伴随的块，所以半迹范数为 $|z-z'|\|u\|\,\|v\|\le |z-z'|/2$，等幅输入即取等。因此
$$
 P_{\rm best}=\tfrac12+\tfrac14|z-z'|.
$$
若 $z(t)=e^{-\gamma t+i\omega t}$、$\omega>0$，两选项相差半周期，短者为 $u$，则
$$
 P_{\rm best}(u)=\tfrac12+\tfrac14(1+e^{-\gamma\pi/\omega})e^{-\gamma u}.
$$
$\gamma>0$ 时任意有限 $u$ 都比猜测更好，达到给定优势 $\eta>0$ 的最后可用年龄为 $\gamma^{-1}\ln[(1+e^{-\gamma\pi/\omega})/(4\eta)]$，负值表示起初也达不到。这个期限随要求精度改变。$\gamma=0$ 时半周期差可以无误区分。关掉噪声后再等无限久，与固定任何正噪声再等无限久，结果不同。
