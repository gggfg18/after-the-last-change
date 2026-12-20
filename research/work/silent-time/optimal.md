# J　等待效应消退得有多快，至少要有多少初始能量？

## J1　固定目标曲线时，式 (A7) 的下界还差一项

沿用 [A5–A8](disappear.md) 的闭系统和实验规则，取 $\hbar=1$。总哈密顿量 $H$ 的谱底已移到零。起始态为 $\rho$，平均能量为 $E=\operatorname{tr}(\rho H)$。在年龄 0 和 $T_0>0$ 复测某一可读投影 $P$，要求翻转概率 $q_0(P,T_0)=1$。设 $\mathcal D(T)$ 是在任一年龄 $t\ge T$ 才开始实验时，比较保留等待和删掉全部等待所得完整记录分布的总变差上确界，允许任意有限次局部操作与经典反馈。

给定非减的有限值函数 $w\ge1$，要求 $\mathcal D(T)\le e^{-w(T)}$ 对每个 $T\ge T_0$ 成立。记
$$
I(w)=\int_{T_0}^{\infty}\frac{w(t)}{t^2}\,dt<\infty ,
$$
并记全部满足要求的实例中平均能量的下确界为 $E_*(w)$。这里将 [式 (A7)](disappear.md) 加强到
$$
\boxed{
\frac1\pi\left[I(w)+\frac{1-e^{-w(T_0)}}{T_0}\right]
\le E_*(w)\le24 I(w).
}
\tag{J1}
$$
上界直接引用 A7–A8。下界给出一个严格正的差额。J4 将证明，若允许更换整条目标曲线，$1/\pi$ 仍是乘在 $I(w)$ 前面最好的统一下界系数。

**证明。** 若 $E$ 有限，令 $g(t)=\operatorname{tr}(\rho e^{-itH})$。由 A6 的完美翻转条件，$|g(t)|^2\le\mathcal D(t)$ 对 $t\ge0$ 成立。在 A6 使用泊松积分后，保留 $(0,T_0)$ 这一段。利用 $|g(-t)|=|g(t)|$，取虚部深度趋于零的极限，单调收敛给出
$$
\pi E\ge\int_0^\infty\frac{-\ln|g(t)|^2}{t^2}\,dt
\ge I(w)+\int_0^{T_0}\frac{1-|g(t)|^2}{t^2}\,dt .
$$
对每个实数 $r$ 都有
$$
\int_0^1\frac{1-\cos(rs)}{s^2}\,ds\ge1-\cos r .
$$
当 $|r|\le\pi$ 时，$\sin x/x$ 在 $[0,\pi/2]$ 递减，被积函数至少为右端。当 $|r|\ge\pi$ 时，只积到 $\pi/|r|$，用 $1-\cos(rs)\ge 2r^2s^2/\pi^2$ 得下界 $2|r|/\pi\ge2$。

从初态的能量分布抽两个独立数 $\xi,\xi'$，则 $|g(t)|^2=\mathbb E\cos[(\xi-\xi')t]$。这里只是计算两个积分的乘积，实验仍用同一个系统。取 $r=T_0(\xi-\xi')$，交换非负积分与期望，得
$$
\int_0^{T_0}\frac{1-|g(t)|^2}{t^2}\,dt
\ge\frac{1-|g(T_0)|^2}{T_0}
\ge\frac{1-e^{-w(T_0)}}{T_0}.
$$
$E$ 无穷时下界自动成立。对所有实例取下确界即得 (J1)。

## J2　环境不可直接读取时，反馈实验的误差可以按振幅的平方估计

为逼近最优系数，需要比 A8 的一次估计更细的界。使用 A7 的二能级读者，允许改变环境能谱。令 $H_0$ 为环境上谱底为零的有界非负算子，$\psi$ 为单位向量，
$$
\begin{gathered}
E=\langle\psi,H_0\psi\rangle,\quad G=H_0-EI,\quad
\sigma=\|G\psi\|,\quad \psi_s=e^{-isH_0}\psi,\quad
f(s)=e^{iEs}\langle\psi,\psi_s\rangle,\\
P_\psi=|\psi\rangle\langle\psi|,\qquad
V=I+P_\psi\otimes(X-I),\qquad H=V(H_0\otimes I)V .
\end{gathered}
$$
$X$ 交换二能级的 $|0\rangle,|1\rangle$。初始态 $\psi\otimes|1\rangle$ 的实际平均能量也等于 $E$。年龄 $s$ 时的自由态是 $V(\psi_s\otimes|0\rangle)$。只允许直接读取二能级及其辅助记忆，不提供信息性的时戳。$f$ 可以是复值。

定义
$$
b(s)=2\sigma |f(s)|+2|f'(s)|,\qquad
A_t(s)=\sqrt2\,|f(t)|+\int_t^s b(v)\,dv .
$$
则对任意给定的起始年龄 $t$，所有允许的有限实验树都有
$$
\boxed{
\operatorname{TV}\big(\text{有等待},\text{全零等待}\big)
\le A_t(\infty)^2+\sqrt2\,|f(t)|^2
+4\int_t^\infty |f(s)f'(s)|\,ds .
}
\tag{J2}
$$
若右边的积分发散，该界没有约束力。下面的谱族使各项都有限。

**两个算子估计。** 写 $\Delta H=H-H_0\otimes I$。由于 $P_\psi G P_\psi=0$，
$$
\Delta H=(G P_\psi+P_\psi G)\otimes(X-I).
$$
沿参考环境向量 $\psi_s$，用 $\langle\psi,G\psi_s\rangle=i e^{-iEs} f'(s)$ 得
$$
\begin{aligned}
\|\Delta H(|\psi_s\rangle\otimes I)\|&\le b(s),\\
\|(\langle\psi_s|\otimes I)\Delta H(|\psi_s\rangle\otimes I)\|
&\le4 |f(s) f'(s)|.
\end{aligned}
$$
第二行里环境矩阵元是 $2\Re(i\overline{f(s)}f'(s))$，若 $f$ 为实值还恰好为零。上式的恒等算子可包含任何不自行走时的辅助记忆。

**把有限反馈树放在同一条实时间轴上。** 固定外加的随机种子。每个节点在它那条分支上的执行时刻已经确定。把全树的有限个执行时刻排序，同时刻有先后关系时按原顺序处理。每次仪器用等距映射保留全部结果和必要的辅助标签。例如分支算子 $K_j$ 满足 $\sum_jK_j^\dagger K_j=I$ 时，映射为 $v\mapsto\sum_j K_jv\otimes|j\rangle$。以后各次操作由已有标签控制，对未到执行时刻的分支作用恒等，整串结果始终保留在相互正交的子空间。先结束的分支继续自由演化到共同末端，不再修改已存记录。这保持每条原始记录的概率。这里只是将经典反馈的概率计算写成纯态形式，各段自由演化在所有分支上都相同，记录之间没有干涉测量。独立的混合辅助态可事先纯化，最后对外加随机数取平均。

**只累积能传回读者的部分。** 以 $\psi_t\otimes|0\rangle$ 和 $H_0\otimes I$ 为参考。参考纯态在时刻 $s$ 为 $\psi_s\otimes v_s$，其中 $v_s$ 包括读者和全部辅助标签。在实际态减去参考态所得的向量 $e_s$ 中，取出沿参考环境的分量
$$
r_s=(\langle\psi_s|\otimes I)e_s .
$$
起点有 $\|e_t\|=\sqrt2|f(t)|$ 和 $\|r_t\|=\sqrt2|f(t)|^2$。每次局部等距操作保持这两个范数。每段等待中，记实际态为 $\Psi_s$，有
$$
i e_s'=H e_s+\Delta H(\psi_s\otimes v_s),\qquad
i r_s'=(\langle\psi_s|\otimes I)\Delta H\Psi_s .
$$
第一式用幺正演化的积分公式，第二式代入 $\Psi_s=\psi_s\otimes v_s+e_s$，逐段积分得到
$$
\begin{aligned}
\|e_s\|&\le A_t(s),\\
\|r_s\|&\le\sqrt2|f(t)|^2+4\int_t^s|f(v)f'(v)|\,dv
+\tfrac12[A_t(s)^2-2|f(t)|^2].
\end{aligned}
$$
最后一项来自 $\int_t^s b(v)A_t(v)\,dv$。迹掉环境后，两个交叉项变成 $|v_s\rangle\langle r_s|$ 及其伴随，二次项是迹为 $\|e_s\|^2$ 的正算子。因此读者一侧的迹距离至多为 $\|r_s\|+\|e_s\|^2/2$。提取最终记录不能增加这个界。

参考实验的全部读数与等待无关。在全零等待实验中，实际二能级的起始约化态与参考的迹距离恰为 $|f(t)|^2$，因为两个标签对应正交的环境分量。把这一项加到刚才的界上，令积分上限延至无穷，即得 (J2)。若能直接检查环境，交叉项就不能这样控制。

## J3　有界的截断指数谱给出一族可实现的目标曲线

先用 $T_0=1$ 的时间单位。取整数 $m\ge3$，记
$$
\beta=m^{-1/3},\qquad L=3\ln m,\qquad c=e^{-L}=m^{-3},\qquad b_0=\pi/2 .
$$
用以下概率分布定义一份环境能谱。令 $Y_1,\ldots,Y_m$ 独立同分布，密度为 $e^{-y}/(1-c)$，$0\le y\le L$。另取独立变量 $Z$，等概率为 0 或 $\pi$。令 $\mu$ 是 $\xi=Z+\beta\sum_jY_j$ 的分布。取 $L^2(\mu)$ 上的乘法算子 $H_0=\xi$ 和常数向量 $\psi=1$，套用 J2。这里的独立变量只定义谱分布，实验不需要制备 $m$ 份系统。

每个固定的 $m$ 都给出一台固定的闭系统，谱底为零，上界为 $\pi+m\beta L$。不要求各台机器共用统一的谱上界。由直接积分，
$$
\begin{aligned}
E_m&=b_0+m\beta\left(1-\frac{Lc}{1-c}\right),\\
f(t)&=e^{i(E_m-b_0)t}\cos(b_0t)
\left(\frac{1-ce^{-i\beta L t}}{1-c}\right)^m(1+i\beta t)^{-m}.
\end{aligned}
\tag{J3}
$$
余弦因子使 $f(1)=0$。读者在 0 和 1 时读 $|1\rangle\langle1|$，第一次必得 1，第二次必得 0，故完美翻转成立。

**统一控制整个未来。** 令 $A_j^0(t)=(1+\beta^2 t^2)^{-j/2}$。截断修正因子 $\big[(1-ce^{-i\beta Lt})/(1-c)\big]^m$ 的模至多为 $e^{2mc/(1-c)}\le2$，对数导数的模至多 $m\beta Lc/(1-c)\le m\beta$。利用 $b_0\le m\beta$ 及 $\mathbb E Y_j^2\le2/(1-c)$，有
$$
|f|\le2 A_m^0,\qquad |f'|\le8m\beta A_m^0,\qquad
\sigma^2\le b_0^2+2m\beta^2/(1-c)\le(4m\beta)^2 .
$$
所以 $b(s)\le32m\beta A_m^0(s)$。对 $j\ge2$，分出一个因子 $(1+\beta^2s^2)^{-1}$，得
$$
\int_t^\infty A_j^0(s)\,ds\le\frac{\pi}{2\beta}A_{j-2}^0(t)
\qquad(t\ge0).
$$
于是 $A_t(\infty)\le52m A_{m-2}^0(t)$，且 $4\int_t^\infty|f f'|\le32\pi m A_{2m-2}^0(t)$。由 (J2) 及 $52^2m^2+6+32\pi m\le4096m^2$，对所有 $T\ge1$ 同时有
$$
\boxed{
\mathcal D(T)\le4096m^2(1+\beta^2T^2)^{-(m-2)}
=e^{-w_m(T)},\quad
w_m(T)=(m-2)\ln(1+\beta^2T^2)-\ln(4096m^2).
}
\tag{J4}
$$
该函数单调递增，$w_m(1)\sim m^{1/3}$。因此只选充分大的整数 $m$，每条曲线就都满足 $w_m\ge1$。它们各自至多按对数增长，所以 $I(w_m)$ 有限。

## J4　固定曲线不能取等，跨曲线的最优系数恰为 $1/\pi$

对 (J4) 分部积分，得到
$$
I(w_m)=w_m(1)+2(m-2)\beta\left(\frac\pi2-\arctan\beta\right)
\sim\pi m\beta .
$$
由 (J3)，$E_m\sim m\beta$。对充分大的 $m$，(J1) 和同一台系统满足整条 (J4) 给出
$$
\frac1\pi<\frac{E_*(w_m)}{I(w_m)}
\le\frac{E_m}{I(w_m)}\longrightarrow\frac1\pi .
$$
因此对任意固定 $T_0>0$ 有
$$
\boxed{
\inf_{\substack{w\ge1\ \text{非减、有限值}\\ I(w)<\infty}}
\frac{E_*(w)}{I(w)}=\frac1\pi,\qquad
\frac{E_*(w)}{I(w)}>\frac1\pi\quad\text{对每条固定的允许曲线}.
}
\tag{J5}
$$
一般时间单位下将 $w_m(T)$ 改为 $w_m(T/T_0)$，哈密顿量除以 $T_0$，能量与积分都除以同一个数。恢复 $\hbar$ 时，能量下界和系数相应乘 $\hbar$。

这确定了 [式 (A7)](disappear.md) 的最佳统一下界系数。上界 $24$ 未在这里优化，也未求出任意一条指定曲线的确切最小能量。渐近逼近中目标曲线和装置都随 $m$ 改变，但对任意一个固定的 $m$，只有一套哈密顿量、一份初态和一条完整未来。

[数值核验](optimal.py)检查早期积分、反馈树上的二次估计、截断分布的特征函数及一列能量比值。无穷尾段的上界和最优系数由上面的解析证明给出。
