# V　把没显示出来的跳动也交给机器自己完成

## V1　每一对时间与活动的折中

沿用[自治平衡系统 U1–U3](hidden.md)的全部记号。允许两次计数之间有任意多的未计数跃迁，每个状态的总离开率至多为 1。取 $\alpha>2$，写

$$
m_\alpha=\max_{x>0}\frac{(1-e^{-x})^\alpha}{x},\qquad
c_\alpha=\frac{(\alpha-1)^{\alpha-1}}{\alpha^\alpha}.
$$

对成功率 $P$、计数活动 $B=AT$ 有联合界

$$
\boxed{\quad
(P-A2^{-n})_+^\alpha
\le \frac{B}{2}\,c_\alpha^{n-1}\,m_\alpha(1-A)^{\alpha-1}.
\quad}
\tag{V1}
$$

其中 $x_+=\max(x,0)$。这给出两个单项下界。给定目标 $p_*>2^{-n}$，

$$
B\ge\frac{2p_*^\alpha}{c_\alpha^{n-1} m_\alpha},\qquad
T\ge\frac{2(p_*-2^{-n})^\alpha}{c_\alpha^n m_\alpha}.
\tag{V2}
$$

第一项直接引用 [U 的谱凹性证明](hidden.md)。第二项用式 (V1) 和 $\max_{0\le A\le1}A(1-A)^{\alpha-1}=c_\alpha$。这两个非渐近界与[每一跳均计数的证明](auto.md)相同。上界由该处不隐藏任何跳跃的构造给出。

## V2　从首跳之前的停留时间里减去一项

令 $D$ 仍为计数率对角矩阵，$\mathbf1$ 为全一列向量，$H=D-L$，$g=\int_0^T e^{-tH}\mathbf1\,dt$。新方法是按每个**初始状态**扣掉它自身计数率所占的比例。置

$$
w=(I-H)g=\int_0^T e^{-tH}(\mathbf1-D\mathbf1)\,dt\ge0 .
$$

逐项非负用到总速率上界和矩阵半群的非负性。又 $g-w=Hg=\mathbf1-e^{-TH}\mathbf1$，逐项都在 0 与 1 之间。由式 (U3) 在指数 2 的情形（该证明取等号边界仍成立）及 Cauchy 不等式，

$$
\begin{aligned}
\langle\mathbf1,Cu_{n-1}\rangle
&=\sum_i\pi_i b_i u_{n-1}(i)\\
&\le\sqrt{(A/2)\sum_i\pi_i b_i u_{n-1}(i)^2}
\le A\,2^{-n}.
\end{aligned}
$$

因此 $P\le A2^{-n}+\langle w,Cu_{n-1}\rangle$。在式 (U4) 及其后的插值中只需 $w\ge0$，可原样应用，得到

$$
\langle w,Cu_{n-1}\rangle^\alpha\le
\frac A2 c_\alpha^{n-1}
\langle \mathbf1,Hw\rangle^{\alpha-2}\langle w,Hw\rangle .
\tag{V3}
$$

这里将正向率 $a$ 放宽到总计数率，且 $\langle\mathbf1,Hw\rangle=\sum_i\pi_i(a_i+b_i)w_i$。若 $A=1$ 则 $D=I$ 在正支撑上成立，$w=0$。若 $A=0$ 则没有计数。以下设 $0<A<1$。

## V3　一个谱测度同时估计两项

取 $H$ 对全一向量的谱概率测度 $\nu$，即 $\langle\mathbf1,h(H)\mathbf1\rangle=\int h(\lambda)\,d\nu$。注意 $I-H$ 虽然逐项非负，却可能有负特征值。为免把有符号权重当成概率，改取平方。由 $0\le D_{ii}\le1$ 有

$$
Q=\int(1-\lambda)^2\,d\nu
=\sum_i\pi_i(1-D_{ii})^2\le1-A .
$$

把质量 $(1-\lambda)^2d\nu/(1-A)$ 推到 $y=e^{-T\lambda}$，不足 1 的质量补在 $y=0$。令这个概率分布的均值为 $d'$。一方面，

$$
\begin{aligned}
\langle \mathbf1,Hw\rangle
&=1-A-\int(1-\lambda)e^{-T\lambda}\,d\nu\\
&\le(1-A)(1-d').
\end{aligned}
$$

不等号成立是因为两种权重的差在积分后恰为
$\langle\mathbf1-D\mathbf1,e^{-TH}D\mathbf1\rangle\ge0$。另一方面，令 $f(y)=(1-y)^2/\ln(1/y)$，端点补零。由 $f(y)=(1-y)\int_0^1 y^s\,ds$ 可见其凹性。故

$$
\langle w,Hw\rangle
=T\int(1-\lambda)^2 f(e^{-T\lambda})\,d\nu
\le T(1-A)f(d').
$$

将这两项放入 (V3)，使用 $(1-d')^{\alpha-2}f(d')\le m_\alpha$ 得式 (V1)。整个过程中未要求内部跳跃瞬间完成，也没有把首次计数等待时间假定成单一指数分布。

## V4　最优常数与代价的含义

固定 $0<p_*<1$，令 $K_*=\ln(1/p_*)$，$\alpha=n/K_*$，$C_n=2e^{-1-K_*/2}\alpha^{n-1}\ln n$。由式 (V2) 和[自治全计数的上界构造](auto.md)，

$$
B_{\min}\sim C_n,\qquad T_{\min}\sim e\alpha C_n .
$$

这里 $\sim$ 表示比值趋于 1，两种最小值均指各自的下确界。为核对展开，$\ln c_\alpha^{-1}=\ln\alpha+1-1/(2\alpha)+O(\alpha^{-2})$。$m_\alpha\sim1/\ln\alpha$，可取 $x=\ln\alpha+2\ln\ln\alpha$ 得下界，上界将 $x$ 在 $(1-\epsilon)\ln\alpha$ 处分段，较小一段用 $(1-e^{-x})/x\le1$ 和余下 $\alpha-1$ 个因子。最后令 $\epsilon\downarrow0$。$n2^{-n}\to0$ 使微小成功率扣除不影响常数。

进一步，若 $\alpha A\to b\ge0$ 为有限值，式 (V1) 给出 $\liminf B/C_n\ge e^b$。自治全计数构造可使该极限取等。若 $\alpha A\to\infty$，活动之比发散。时间最优要求 $\alpha A\to1$，因为 $e^b/b$ 在正轴上仅于 1 取最小值，趋零或无穷的子列都使时间比发散。活动最优则要求 $\alpha A\to0$。两项下确界不能由同一组装置同时按相对误差趋零达到。

这些是平衡初态、固定通道选择与固定物理速率下的联合结论。带外部时间表时 [N31](ladder.md) 的结果不同。两者都把原程序运行到确定时限，绝不允许在完成后无代价地冻结个别历史。
