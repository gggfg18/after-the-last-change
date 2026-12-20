# G　让同一套方程容纳微弱的恢复力

## G1　固定一套光滑物质规律

**重返 HM24–29、HM35、HM76。** 今后一直固定 F2。取 $j=2,3,\ldots$，记
$$
 \theta_j=4+2\pi j,\qquad X_j=e^{\theta_j},\qquad
 \varepsilon_j=\exp(-X_j),\qquad
 h_+(\lambda)=\sum_{j\ge2}\varepsilon_j\,\rho(4j^2(\lambda-1/j)),\quad
 h_-(\lambda)=h_+(-\lambda).
$$
$\rho$ 为非负光滑函数，绝对自变量至多 $1/2$ 时为一，至少一时为零。各支撑互不相交，因为两相邻半宽之和小于中心距。任意固定阶 $l$ 的导数受常数乘 $\varepsilon_j j^{2l}$ 控制，比 $j^{-1}$ 的任意次幂更快趋零。故两函数全局光滑，在零处全部导数为零，但不实解析。$X_j$ 在本章表示尺度，信号 $X$ 另按 F2 定义。

取 $\lambda(0)=0$ 或 $1/j$ 或 $-1/j$，$\lambda'(0)=0$。方程 $\lambda''+3H\lambda'+V_\lambda=0$ 使 $\lambda$ 恒定。这个场是控制物质响应的常量初值，持续变化的干扰来自 F4 的内部角。不是使物质在某个指定时间才打开势。平台间距与强度由我们选定，未给出真实材料来源，不能据此声称一般扰动都产生下述效果。

## G2　只对两个输出施加恢复力

本章考察正支 $\varepsilon=\varepsilon_j$，$V=U+\varepsilon |m|^2/2$。沿用 HM16 的 $\mathcal A=(A_i)$、$D_i=\partial_zA_i$、$G=\nabla U$。令 $\mathcal A_y,\mathcal A_m$ 为角行和输出行，$\sigma=(\sigma_y,\sigma_m)$，$\Pi=v-\mathcal A^T\sigma$。变分给
$$
 \begin{aligned}
 \sigma'&=-3H\sigma-(v_iD_i)^T\sigma-(0,\varepsilon m),\\
 \Pi'_i&=-3H\Pi_i-G_i-\sigma\cdot(\partial_i A_l)v_l,\\
 v'&=-3Hv-G+B-\varepsilon\mathcal A_m^T m,\qquad
 |B|\le C|\sigma|(|v|+|\sigma|).
 \end{aligned}
$$
$\partial_i$ 固定 $z$ 对 $q_i$ 求导。$B$ 的原式见 HM16，$\Pi$ 方程没有直接势项是因为新增势在固定物质坐标下与 $q$ 无关。新增两处力的功恰为 $-\varepsilon m\cdot m'$，保留 F6 耗散及引力约束。这里以及下文估计的 $C$ 为与充分大 $j$ 无关的常数，不是比较输出 $C$。

## G3　不要求转动时也能证明的衰减

每个固定 $\varepsilon>0$ 下，所有保持 $\lambda$ 为该平台常值的合规初态都满足 $m\to0$。确实，HM18 的加速度界仍适用，未来某时起 $0<h\le H\le H_{\max}$。由 F6 得 $v,\sigma,m'\in L^2$。取 $(0,1)$ 上积分一的光滑紧支非负函数 $\psi$。在 $[s,s+1]$ 用 $\psi(t-s)$ 平均 $\sigma_m'$ 方程，左边分部积分只剩 $\sigma_m$ 与 $\psi'$ 的积分，趋零。阻尼项由 $H$ 有界也趋零，交叉项由 $|v||\sigma|$ 可积趋零。于是 $\varepsilon\int_0^1\psi(u)m(s+u)\,du\to0$。由 Cauchy 不等式，窗内变化至多是该窗 $m'$ 的二范数，也趋零，得证。

这一步不保证信号还在运行，不能到此就把记录消失归因于记录通道。下面把信号能否继续转动也一并证明。

## G4　选择一份固定的零支历史，再让初值逼近它

在反弹面固定 HM26 的 $q,v$，取充分大的 $x_0$，令 $d=-(\theta-\log x)/b$ 从 $(1/8,1/2)$ 内部起步，初角在第一窗前的空白截面。估计辅助量 $Y'=1-3HY$，$Y(0)=1/(3H_{\max})$，初始 $v+YG=0$。置 $m=\sigma=0$，固定任意三个初角和全部原场数据。初始 $V$ 与 $\varepsilon$ 无关，反弹约束给同一原标量通量。选择一次后不随着 $j$ 再调整这些量。取 $j$ 足够大使待用空窗在起点很久之后。

正支只改变 $\lambda(0)$，更换了完整初值。光滑方程对初值在任一固定有限固有时窗上连续依赖，故整份物质和几何可与 F5 的零支任意接近。由于 $V\ge0$，F6 和 HM18 给统一膨胀界、两端完备及正规延拓。角目标紧，其他速度受能量控制，有限窗无逃逸。此处不声称宇宙从同一份完整过去突然选择了两个结局。

## G5　抵达长空窗以前

重用 HM25–26 的陷域。令 $R_0=v+YG$，在 $1/8\le d\le1/2$ 及 $|R_0|,|\sigma|\le w^{3/2}$ 下，$|G|\le Cw$，$\|\nabla^2 U\|\le C x^k w$ 对某固定整数 $k$ 成立，$|v|\le Cw$。在 $\theta\le\theta_j-1$，恒有
$$
 x=e^\theta+d+O(1/x)\le X_j/e+O(1),\qquad
 \varepsilon(1+\theta_j)=o(w^{3/2})
$$
且后式对整段一致，因为 $3/(2e)<1$。先用 $dz/d\theta=(1+r)F+\sigma/\theta'$ 和 $\theta'\ge cwb$ 得 $|m|\le C(1+\theta_j)$；角速度界只用 $R_0$ 和 $d$，未先用到该结论。新增力除以两条陷域边界的尺度均趋零。

具体地，$\sigma'$ 的范数增长除阻尼外至多 $C|v||\sigma|+\varepsilon|m|$；$R_0'=-3HR_0+Y\nabla^2 U\,v+B-\varepsilon\mathcal A_m^Tm$。除以 $w^{3/2}$ 后，边界对数导数至多 $-3h+O(x^k\sqrt w)+o_j(1)$，把 $k$ 取得足够大。先取 $x_0$ 所在小环带足够窄，再取 $j$ 大。反弹后固定短窗到 $H\ge h$ 的接入由 HM26 的严格余量和连续依赖保证。径向外缘仍由初始能量小于外缘势下界排除。HM26 两侧 $d$ 的严格内向性、$\theta'\ge cwb$ 及有限角必达直接沿用。

## G6　入口的能量和记录幅度

记 $\xi=e^\theta$。由 $x-\xi=d+O(1/x)$ 和 $cwb\le\theta'\le Cwb$，$(e^\xi)'$ 有统一正上下界。因此到入口 $\theta_j-1$ 的时长至多 $C\exp(X_j/e)$。G5 后半程 $\sigma$ 有净阻尼至少 $2h$，故由零初值及固定短窗估计
$$
 \sup|\sigma|\le C\varepsilon(1+\theta_j),\qquad
 \int^{s_{\rm in}}_0 |\sigma|ds
 \le C\varepsilon(1+\theta_j)e^{X_j/e}=o(1).
$$
因 $|m|\ge6$ 时两记忆行皆为零，越过六以后的额外增长至多是上面的积分。故 $|m|\le6+o(1)$，代回还可将 $\sup|\sigma|$ 改为 $C\varepsilon$。沿轨迹 $\int r\,d\theta\le e^{-\theta_0}$。对每圈从实际状态使用 HM29 的固定长度 Gronwall 比较，全部圈的最大误差之和受常数乘 $e^{-\theta_0}+\int|\sigma|ds$ 控制。选定足够晚的起始角，再取 $j$ 大，F4–5 的余量适用于入口以前所有完整轮。可完成的可靠轮数随 $j$ 无界增长。

## G7　让反馈项在空窗中降到足够小

当 $\theta\in[\theta_j-1,\theta_j+2]$，模 $2\pi$ 为 $[3,6]$，$\mathcal A$ 及全部导数恒为零。$q$ 仅经 $H$ 受其他物质影响，$R_0$ 与角域继续按 HM25–26 保持。$\sigma_y$ 自由阻尼，$m'=\sigma_m$，$\sigma_m'=-3H\sigma_m-\varepsilon m$。对 $0<\varepsilon\le1$ 取固定 $0<c_0<\min(1/2,3h/(2+9H_{\max}^2))$，令
$$
 \mathcal L_0=(|\sigma_m|^2+\varepsilon|m|^2)/2+
 c_0\varepsilon m\cdot\sigma_m .
$$
它与括号内的能量一致等价；微分并对 $3H|m||\sigma_m|$ 用平方配方，得 $\mathcal L_0'\le-c_1\varepsilon\mathcal L_0$，其中 $c_1>0$ 与 $j$ 无关。具体可用 $3H|m||\sigma_m|\le\varepsilon |m|^2/2+9H_{\max}^2|\sigma_m|^2/(2\varepsilon)$。

由 G6 的 $(e^\xi)'$ 界，空窗后半段时长至少是 $c\exp(2 X_j)$，故 $\varepsilon$ 乘时长至少为 $c\exp(X_j)$。出口的 $|m|,|\sigma|$ 比任意固定的 $\exp(-K X_j)$ 还小，而 $x_{\rm out}=e^2X_j+O(1)$。这个空窗每圈都存在，未经人为停机。离开空窗后力的反馈会重新出现，须用下一章的不同估计。
