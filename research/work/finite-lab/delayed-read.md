# C　实际准备能量能否约束一个很早的读数

## C1　不用对称时间区间的频率估计

**重返 EQ61–EQ65、EQ79。** 在 EQ61 的未来代数 $M$ 上，$\sum_i\phi_i=\omega|_M$，全域热态的时间单位为 $\beta\hbar$。读头 $A_i$ 为一组和为单位的正效应，$\sum_i\phi_i(A_i)=1-\epsilon$。假设 $A_i\in\alpha_\delta M$，$\delta>0$，于是读数平移 $t\ge-\delta$ 仍在 $M$。本篇只用 EQ63 的详细平衡，D 篇另给更细的时间估计。

令 $a=\min(1,\delta)$，构造自伴测试量
$$
 B_i=\int_0^a\frac{e^{-t}}{2t}(\alpha_t A_i-\alpha_{-t} A_i)\,dt
 +\int_a^\infty\frac{e^{-t}}{t}(\alpha_t A_i-A_i)\,dt .
$$
第一项先以正下限截断，各测试量按超弱积分定义。只取它们作用在热向量上的极限，无须断言极限是有界算符。乘子为
$$
 m(x)=i\arctan x+\int_a^\infty e^{-t}(\cos tx-1)\,dt/t.
$$
虚部由积分对 $x$ 微分得到。截断虚部关于频率一致有界，因为换成 $u=|x|t$ 后，在 $u\le1$ 上绝对积分有界，其余部分用单调振幅与正弦的有界原函数分部积分。故可用支配收敛。令 $k(x)=\min(1,|x|)$，低频实部至多 $x^2/2$，一般情形实部绝对值至多 $2\ln(1/a)+2/e$，因此 $|m|\le(4+2\ln(1/a))k$。

## C2　延迟再短，也能给出统一上界

令 $\mu$ 是 $A_i\Omega$ 的谱测度之和，$\nu$ 是折叠到绝对频率的测度，$R^2=\int k^2d\nu$。对每个截断的 $B_i$，$\sum\phi_i(B_i)$ 为实数。按 EQ62 的 Cauchy 不等式，得到
$$
 \left|\operatorname{Im}\sum_i\omega(A_i B_i)\right|
 \le\sqrt{2\epsilon}\left(\sum_i\omega(B_i^2)\right)^{1/2}.
$$
取极限，左边由详细平衡等于 $\int_0^\infty\arctan x\tanh(x/2)\,d\nu$，至少为 $cR^2$，其中 $c=(\pi/4)\tanh(1/2)$。两个因子在 $[0,1]$ 凹且递增，在一以上均不减。右边至多 $\sqrt{2\epsilon}(4+2\ln(1/a))R$。令 $T(s)=\frac12\sum_i\|\phi_i\circ\alpha_s-\phi_i\|$，由 EQ62 得
$$
 T(s)\le\sqrt{2\epsilon}
 \left[2+\max(2,s)\frac{4+2\ln(1/a)}{c}\right],\qquad s\ge0 .
$$
因为 $|e^{isx}-1|\le\max(2,s)k(x)$。$R=0$ 时同样成立。这条路线不要求相互作用有界。EQ66–EQ69 的半轴波包允许 $\delta=e^{-2n}$、$\epsilon=O(n^{-2})$，故固定等待中对很小余量的对数损失在一般情形下无法换成更小的增长阶。

## C3　只用一次短时校验，把正能量接到余量上

即使原读头贴着边缘，只要能稍后再读同一个起点标签，$\alpha_\delta A_i$ 就是 C1 的延迟读头。设 $q(t)=\sum_i\phi_i(\alpha_t A_i)$。另有一个实际装置，分支由带权向量 $\xi_i$ 给出，$\sum\|\xi_i\|^2=1$，用同一个读头 $M_i$ 在任一时刻解码，演化为 $e^{-itH}$，$H\ge0$。混态可在辅助空间纯化。假设在 $0,\delta$ 两处其总成功率分别与 $q(t)$ 相差至多 $r$。令 $E=\sum_i\|H^{1/2}\xi_i\|^2$，即实际准备好各支后的平均能量，单位和时间配对。

把所有 $(I-M_i)^{1/2}e^{-itH}\xi_i$ 放在直和里。其范数是实际错读率的平方根。由 $2(1-\cos x)\le2|x|$，
$$
 \sqrt{1-q(\delta)}
 \le\sqrt{\epsilon+r}+\sqrt{2\delta E}+\sqrt r .
$$
在 C2 中用右端替代 $\sqrt\epsilon$，因为要界定的 $T$ 仅由原分支与动力学决定。若整个小时间窗都满足精度 $r$，取 $\delta=(\epsilon+r)/(1+E)$，对每个固定 $S$ 有
$$
 \sup_{0\le s\le S}T(s)
 \le C_S\sqrt{\epsilon+r}\left[1+\ln\frac{1+E}{\epsilon+r}\right]
 \quad(0<\epsilon+r\le1).
$$
两误差均零时直接用 EQ63。固定非零信号要求 $\ln(1+E)$ 至少按 $(\epsilon+r)^{-1/2}$ 的量级增加，因 $\sqrt x\ln(1/x)\to0$。这是短时读数的必要条件，未从两次吻合推断两个全系统相同。

## C4　为什么这没有让静止宇宙多出一架钟

若 $q$ 只是数学分解给出的量，尚未制备相应的实际分支，C3 的 $E$ 就没有由总背景能量给定。A9 的真空和 B 篇的测量账本说明这种替换的危险。若实际标签由整机在同一动力学下运行至少 $\delta$ 后留下，而且最后的效应本就在 $M$，把它推回程序开始处就直接有 $\alpha_\delta M$ 的条件。若控制器从外界携入、在不同日期切换解码器，或靠外界保存整条历史，上述推论不自动成立。

对于 EQ60 中近热的非选择态，令其距热态的半范数为 $\zeta$。先在实际态上完成这次延迟读出，再搬运分解，错读率平方根增加至多 $\sqrt{2\zeta}$，最终 $T$ 的界加 $2\sqrt{2\zeta}$。取 $\delta=(\epsilon+r+\zeta)/(1+E)$，同阶结论成立。此处只检查一种读出条件。P–T 的宇宙学证明不需要装置存在。
