# 体积不变，能否只是膨胀与收缩相抵

**第 873 轮。** 固定 SS05 的空间度规与全部瞬时物质资料。SS10 证明完全删去几何变化率会有歧义。现在只补充总体积沿未来法向的变化率是否为零，不问各地分别有多快。与 SS01 相比，物质输入更多，速率输入更少。

## SS11　只给全局零值就够

令 $h=h_\lambda$，$0<\lambda\le1/10$。额外给 $\int_\Sigma\tau\,d\mathrm{vol}_h=0$。这是切片沿单位法向变化时总体积的一阶导数。**则 $K=0$，唯一最大未来静止。**

先查空间曲率。对 $h=F^{-2}\gamma$，$F=\cosh(\sqrt\lambda\,z)$，有
$$ \mathrm{Ric}_h=2\gamma+F^{-1}\nabla_\gamma^2 F+
  (F^{-1}\Delta_\gamma F-2F^{-2}|\nabla_\gamma F|^2)\gamma . $$
用 $\nabla_\gamma^2 z=-z\gamma$、$F''=\lambda F$ 及 $|F'/F|\le\lambda$，得 $\mathrm{Ric}_h\ge(2-4\lambda-2\lambda^2)\gamma>0$。

在紧致无边界空间解 $\Delta f=\tau$，均值取零。SS05 动量约束和分部积分给
$$ \int K:\nabla^2 f=-\int d\tau\cdot df=\int\tau^2 . $$
又 $\int|\nabla^2f|^2=\int(\Delta f)^2-\int\mathrm{Ric}_h(df,df)$。这是积分 Bochner 公式，方法可对照 [Cheng 的对称张量不等式](https://arxiv.org/abs/1208.2152)。由 SS05 的 $|K|^2=\tau^2$，得精确等号
$$ \int_\Sigma\big(|K-\nabla^2 f|^2+\mathrm{Ric}_h(df,df)\big)=0 . $$
故 $df=0$，进而 $K=0$。由 NR35、FD04 与 SS03 得到结论。

# 连统一的局部计时速度也不需指定

## SS12　迹不能同时有正有负

若 $\tau$ 在不同地点有正有负，令 $K'$ 在正区等于 $K$，在负区等于 $cK$，零点处为零。选
$$ c=\frac{\int_{\tau>0}\tau}{\int_{\tau<0}(-\tau)}>0 . $$
则 $\tau'=\mathrm{tr}K'$ 均值为零，且 $|K'|^2=(\tau')^2$。要沿用 SS11，必须验证截断没有引入新的源。

令 $P=\tau h-K$。SS05 给 $\mathrm{div}\,P=0$ 及 $|P|=\sqrt2|\tau|$。以光滑函数 $b_\epsilon(\tau)$ 在 $[-\epsilon,\epsilon]$ 内从 $c$ 过渡到 1，导数有界于 $C/\epsilon$。则
$$ |\mathrm{div}(b_\epsilon P)|\le C'|d\tau|\,1_{\{0<|\tau|<\epsilon\}} . $$
右侧依支配收敛趋于零，故极限动量约束在分布意义成立。$K'$ 有界，均值零的泊松解在 $H^2$ 中，用光滑函数逼近即可保留 SS11 的两个积分恒等式。于是 $K'=0$，矛盾。这个截断张量只用于反证，不要求它产生物理解。

所以允许的 $\tau$ 要么恒零，要么全域同一弱符号且某处严格。任何处处正的平滑法向速率 $a(x)$ 都给相同的零值判断，
$$ \int_\Sigma a\tau\,d\mathrm{vol}_h=0\quad\Longleftrightarrow\quad K=0 . $$
任意切向挪动只贡献散度，积分为零。这个判据不需指定各地钟速。它仍然给了全片的一项一阶事实，不等于从静态图像就能推出静止。SS10 还说明，充分小的固定正 $\lambda$ 下，“恰好为零”和“任意接近零”不能互换。