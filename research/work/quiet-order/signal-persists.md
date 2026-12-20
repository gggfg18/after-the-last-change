# H　记录消失后，信号还会继续吗

## H1　使收信物质与输入分开计算

**重返 G3、HM25–29、HM35–37。** G3 只能证明两个输出趋零。本章证明同一批正支解的输入信号依旧反复改变，且局部物质能量的时间积分有统一上界。不能把 $\sigma$ 在后半程仍按零势时的指数衰减处理。

用 $\chi=m'$，$N=I+\mathcal A_m\mathcal A_m^T$，$D=I+\mathcal A_m^T\mathcal A_m$。由 G2 精确得
$$
 \begin{aligned}
 v&=D^{-1}(\Pi+\mathcal A_m^T\chi+\mathcal A_y^T\sigma_y),
 \qquad \sigma_m=\chi-\mathcal A_m v,\\
 \chi'&=-3H\chi-\varepsilon N m-\mathcal A_m G+O((|v|+|\sigma|)^2).
 \end{aligned}
$$
最后余项来自 $\mathcal A_m'v,\mathcal A_m B$ 和 $\sigma_m'$ 的速度乘积，因所有导数有界而一致成立。设
$$
 R=\Pi+YG,\qquad Z=m+\varepsilon^{-1}N^{-1}\mathcal A_m G .
$$
出口在空窗内，$R=R_0$，$Z=m$。第二个平移项使 $\chi'$ 的主要回复项恰为 $-\varepsilon NZ$。

## H2　对越来越小的恢复系数保持有效的估计

取 $\eta=c_0\varepsilon$，缩小 G7 的 $c_0$，置
$$
 \mathcal L=\tfrac12(|\chi|^2+\varepsilon Z^T NZ)+\eta Z\cdot\chi .
$$
因 $I\le N\le C I$，它与 $|\chi|^2+\varepsilon|Z|^2$ 一致等价。在 $x\ge6X_j$ 和旧角域中，先假设
$$
 |R|\le w^{3/2},\qquad|\sigma_y|\le w^{3/2},\qquad
 \sqrt{\mathcal L}\le w^{3/2}.
$$
由 H1 有 $v=-Y D^{-1}G+O(w^{3/2})$，$|v|+|\sigma|+|z'|\le Cw$。$N'=O(w)$。$\mathcal A_m$ 在径向为零，故 $|\mathcal A_m G|\le Cwb$，从而
$$
 |m|\le C(wb/\varepsilon+w^{3/2}/\sqrt\varepsilon).
$$
$|x'|\le C x^2 w$。$R'$ 和 $\sigma_y'$ 除各自 $-3H$ 倍原变量外的余项至多 $C x^k w^2$。又有
$$
 Z'=\chi+O(\varepsilon^{-1}x^k w^2),\qquad
 \chi'=-3H\chi-\varepsilon N Z+O(w^2).
$$
$k$ 以下始终为固定的多项式次数，可按需要增大。

## H3　出口后的解不会离开这些界

对 $\mathcal L$ 微分。主交叉项抵消，剩
$$
 -(3H-\eta)|\chi|^2-\eta\varepsilon Z^TNZ-3H\eta Z\cdot\chi
 +\tfrac{\varepsilon}2 Z^TN'Z
$$
及绝对值至多 $C\sqrt{\mathcal L}\,\varepsilon^{-1/2} x^k w^2$ 的余项。对第三项用 G7 的配方，第四项至多 $Cw\mathcal L$，而 $w\le\varepsilon^6$。于是
$$
 (\sqrt{\mathcal L})'\le -c\varepsilon\sqrt{\mathcal L}
              +C\varepsilon^{-1/2} x^k w^2.
$$
在上边界，误差除以 $\varepsilon w^{3/2}$ 至多 $C x^k e^{-x/2+3X_j/2}\to0$，对 $x\ge6X_j$ 一致。移动边界的对数导数绝对值 $3|x'|/2=o(\varepsilon)$。另两项按 G5 即得更强的严格内向性。G7 保证入口条件，$R=R_0$ 即使取等也立即向内。以下须同时检查角域。

## H4　反馈怎样改变转动

$\mathcal A_m=F_m e_\theta^T$，$e_\theta$ 为单位切向量。因此 $D^{-1}$ 对径向不变、对切向乘 $\kappa=(1+|F_m|^2)^{-1}\in[\kappa_0,1]$。代回 HM26 的极坐标计算，
$$
 \begin{aligned}
 x'&=Yw x^2[1/4+d^2/2-d+o(1)],\\
 \theta'&=Ywb[\kappa d+o(1)],\qquad
 d'=(1+d/x)x'-\theta'/b .
 \end{aligned}
$$
角速度有统一正下界 $cwb$，$d=1/8$ 和 $1/2$ 两个边界由第一项严格指向内部。因此 $\theta$ 只增，$d>0$ 给 $x\ge e^\theta\ge e^2 X_j>6X_j$，关闭 H2 的全部假设。由 G6 的 $(e^\xi)'$ 正上下界一直成立，得 $\theta\to\infty$，$x=\log s+O(1)$。正规解覆盖所有所需时刻。没有用改变后的相位速度偷换先前的时间对齐。

## H5　输出趋于零，输入仍反复变化

在出口以后，$a_1,a_2$ 的速度换元到角度为 $(1+r)(\alpha,\beta)g_2+\sigma_{(a_1,a_2)}/\theta'$。所有附加项绝对可积。确实 $\int r\,d\theta<\infty$，并且
$$
 \int w^{3/2}ds\le C\int x e^{-x/2}d\theta<\infty .
$$
上式由 $x=e^\theta+O(1)$ 得。于是按圈的输入角仍为常数加 $n(\alpha,\beta)+o(1)$，可直接引用 HM36–37。即使空窗造成任意初相偏移，两种相反的上次输入、当前都接近零的事件各重现无穷次。同时 $\int|m'|ds<\infty$ 且 $m\to0$。干扰角 $c$ 仍每圈推进 $\pi/3+o(1)$，其余输入没有全部消失。

具体任务在 $|X_{\rm old}|\ge0.3$ 的样本上判断旧信号正负。只给同一触发相位模 $2\pi$、当前 $X$ 和两输出 $M,C$，不给圈号或固有时。每项绝对误差至多 $0.01$，所以零支由 F5 保证成功。正支即使换作任意更小的固定正误差，也会有下述困难。对任意晚的起点，选两次更晚的报告，旧输入分别离 $0.35$ 和 $-0.35$ 不到 $0.01$，三份当前真值在各自精度以内都接近零。给出同一份零报告完全合法。任何单次判号法至少错一例。若另给两输入角，凭已知的迟后增量及趋零误差，可以判断充分晚且有上述余量的旧符号；若给完整精确状态，还可用正规解唯一性。因此这一步没有证明宇宙中一切历史信息消失。

## H6　为什么微弱的作用不能按次数忽略

由 H1–2 和 $N^{-1}\mathcal A_m=\mathcal A_m D^{-1}$，有
$$
 \varepsilon m=Y^{-1}\mathcal A_m v+O(w^{3/2}),\qquad
 \sigma_m=-\mathcal A_m v+O(w^{3/2}).
$$
$Y$ 在此有统一正上下界。$\mathcal A_m v=(1+r)\theta' F_m$。无穷多轮的第一窗开始时 $|X|>0.3$；第一窗中两输入角的偏移只来自绝对可积的尾误差，$M$ 趋零而干扰幅度至多 $0.008$。故充分晚的这些窗内 $|F_M|\ge0.2 k g_1$。因每窗 $g_1$ 积分一，
$$
 \int^\infty|\mathcal A_m v|ds=\int^\infty|\sigma_m|ds
 =\int^\infty\varepsilon |m|ds=\infty,\qquad
 \int^\infty|m'|ds<\infty .
$$
前式只主张三者都发散。写入速度和偏离速度互相抵消。虽有 $\varepsilon |m|\to0$，其长期作用不能靠点值判断。

## H7　同一上界下的局部能量

在三段上都有 $\int wb^2 ds\le C\int b\,d\theta\le C e^{-\theta_0}$。入口前 $E_*\le C(wb^2+\varepsilon)$，多出的时间积分至多 $C\varepsilon\exp(X_j/e)$。空窗内 $q$ 项仍是 $O(wb^2)$，角动量项指数降。G7 给
$$
 \int_{\rm blank}\mathcal L_0\,ds
 \le C\mathcal L_{0,\rm in}/\varepsilon
 \le C(|m_{\rm in}|^2+|\sigma_{m,\rm in}|^2/\varepsilon)\le C .
$$
出口后 H2 给 $\varepsilon|m|^2\le C(w^2 b^2/\varepsilon+w^3)=o(w b^2)$。原五场按 FE43 衰减，回信区体积由固定的膨胀上下界按 FE54 控制。故含零支及所有充分大 $j$ 的正支，局部物质能量的固有时积分有同一有限上界。不包括宇宙学常数。没有证明各支积分相等。

## H8　有限观察不能保证永久可靠

恢复力在整条未来满足
$$
 \sup_s|\varepsilon m|\le\sqrt{2\varepsilon E_*(0)},\qquad
 \int_0^\infty|\varepsilon m|^2ds\le2\varepsilon\int_0^\infty E_*ds .
$$
两者随 $j$ 一起趋零，H6 的绝对积分仍发散。结合 G4 与 H5 得到一个稳定性反例。零支在 F5 的任务上一直成功。任一固定有限窗、任何固定的正状态误差下，都有任意接近它的同律初态在该窗内与它相容，而在足够晚时不能保证辨出上次符号。甚至允许连续检查整段有限窗，只要观测是有限组连续量且有统一正容差，结论仍成立，由紧窗上一致连续性即得。

这没有将统计相似性偷换成相同完整过去。若能精确给出 $\lambda$、全部物质规律和初态，未来由正规解唯一确定。比较跨越的是可验证性与初值稳定性的边界。
