# D　标量钟的读数有上限，量子几何会停住吗

## D1　先看标量读数在哪儿用尽

**重返 L31、LC26 和 QM76。** 上一版有一张经典时空给每条共动线提供固有时。这里把空间的整体体积也量子化。保留齐次平直 FLRW 的一个几何自由度和一个无质量自由实标量 $\phi$，取 $\Lambda>0$。这是微型超空间模型，略去了非均匀模式。固定一个共动单元，$V$ 表示它的物理体积。所有比较都沿用这一单元及同一套单位，$\hbar=c=1$。

先用经典解分辨两种极限。令 $p_\phi=V\,d\phi/d\tau>0$，$\tau$ 是经典共动固有时，$s=\sqrt{12\pi G}\,\phi$。由 Friedmann 方程和标量方程，
$$
 \left(\frac{dV}{d\tau}\right)^2=3\Lambda V^2+12\pi G p_\phi^2,
 \qquad V(s)=\frac{\sqrt{4\pi G}\,p_\phi}{\sqrt\Lambda\,\sinh(s_*-s)}
 \quad(s<s_*).
$$
这里只取膨胀支。$d\tau/ds=V/(\sqrt{12\pi G}\,p_\phi)$ 在 $s_*$ 附近正比于 $1/(s_*-s)$，积分发散。**标量读数有有限上确界，沿这条共动线却没有在有限固有时抵达的最后一刻。** 它也没有在膨胀中先抵达某个读数再停在那里。可对读 [Pawłowski 与 Ashtekar 的式 (2.8)–(2.10)](https://arxiv.org/pdf/1112.0360#page=4)。

## D2　完整量子方程还要指定一个边界

采用同文 [式 (3.1)–(3.3) 的 Wheeler–DeWitt 排序](https://arxiv.org/pdf/1112.0360#page=6)。体积方向翻转取偶对称，原有符号体积坐标满足 $V=2\pi\gamma\lambda G|v|$。令
$$
 z=\gamma\lambda\sqrt{\Lambda/12}\,|v|,\qquad x=\log z,\qquad
 \psi(x)=\sqrt{2|v|}\,\Psi(v)\quad(v>0).
$$
这是从偶函数空间到 $\mathcal H=L^2(\mathbb R,dx)$ 的幺正换元。本章 $x$ 指对数体积，与原文式 (3.9) 的对偶坐标不同。代入并除以 $12\pi G$，得到
$$
 (\partial_s^2+\Theta)\psi=0,\qquad \Theta=-\partial_x^2-e^{2x}. \tag{D1}
$$
这里 $\phi$ 与体积同属约束中的变量。没有在量子方程右侧再给一条外部时间轴。

将 $\Theta$ 先定义在光滑紧支函数上。在谱值 $-\nu^2$，方程化为阶数 $\nu$ 的 Bessel 方程。取非实谱值且 $\operatorname{Re}\nu>0$，左端只有 $J_\nu(z)$ 方向平方可积，右端两解都按 $z^{-1/2}$ 量级振荡衰减。因 $dx=dz/z$，左端属极限点，右端属极限圆，亏指数为 $(1,1)$。令 $W(f,g)=fg'-f'g$，撇号对 $x$ 求导。右端自伴条件可以完整地写成
$$
 \lim_{x\to+\infty} W(r_\theta,\psi)=0,\qquad
 r_\theta=\cos\theta\,J_0(z)+\sin\theta\,Y_0(z),
 \quad \theta\in\mathbb R/\pi\mathbb Z .
$$
取 $\psi,\psi'$ 局部绝对连续且 $\psi,\Theta\psi\in\mathcal H$。右端的两项 Wronskian 极限存在，由分部积分和右端平方可积性可见。两个基解的 Wronskian 为 $2/\pi$，截断到右端附近可实现任意两项边界数据。Green 边界型的极大零子空间恰为一个实方向的复倍数，给出上述全部条件。以下只比较这样固定的、与 $s$ 无关的几何自伴扩张 $\Theta_\theta$。

记 $\chi=z-\pi/4$，$r_\theta$ 的首项是 $\sqrt{2/(\pi z)}\cos(\chi-\theta)$。故负谱本征向量为
$$
 g_n(x)=J_{\nu_n}(e^x),\quad \nu_n=\nu_0+2n,\quad
 0<\nu_0\le2,\quad \pi\nu_0/2\equiv\theta\pmod\pi,\quad n=0,1,\ldots
$$
本征值为 $-\nu_n^2$。零点的两支在左端分别以常数及线性函数为首项，都不正规化。负半轴其余点无谱，亦可由左端平方可积解与右端满足边界解的 Green 核验证。它们的 Wronskian 非零，核在两坐标都负时受常数乘 $e^{-\nu|x-y|}$ 控制，均正时受常数乘 $e^{-(x+y)/2}$ 控制，在 $x<0<y$ 时受常数乘 $e^{\nu x-y/2}$ 控制，故逆算符有界。上述分类与 [Dereziński 和 Lee 第 3.3 节](https://arxiv.org/pdf/2409.14994#page=15) 的负指数势对照，本文直接以实驻波相位定义边界。

## D3　正谱与标量钟的一支解

设 $k>0$，$q=\pi k/2$，取实广义本征函数
$$
\begin{aligned}
 f_{\theta,k}(x)&=N_\theta(k)\operatorname{Re}\!\left[C_\theta(k)J_{ik}(z)\right],\\
 C_\theta(k)&=\frac{\cos\theta}{\cosh q}-i\frac{\sin\theta}{\sinh q},\\
 N_\theta(k)^2&=\frac{k}{\tanh q\cos^2\theta+\coth q\sin^2\theta}.
\end{aligned} \tag{D2}
$$
取 $N_\theta>0$。谱值是 $k^2$。由 [Bessel 幂级数](https://dlmf.nist.gov/10.2#E2)及[大参数展开和导数](https://dlmf.nist.gov/10.17)，右端首项是 $N_\theta\sqrt{2/(\pi z)}\cos(\chi-\theta)$，左端则有
$$
 f_{\theta,k}=B_\theta(k)e^{ikx}+\overline{B_\theta(k)}e^{-ikx}+O(e^{2x}),
 \qquad B_\theta(k)=\frac{N_\theta C_\theta\,2^{-ik}}{2\Gamma(1+ik)} .
$$
由 $|\Gamma(1+ik)|^2=\pi k/\sinh(\pi k)$ 得 $|B_\theta|^2=1/(2\pi)$。这些渐近式在任何正的紧频带上一致。右端一致性也可将 $J_{ik}$ 乘 $\sqrt z$，其方程相对单位频率振子的扰动为 $(k^2+1/4)/z^2$，从无穷端积分即可统一控制余项。实基解可对读 [Andrianov 等式 (4)–(11)、(21)–(22)](https://link.springer.com/article/10.1140/epjc/s10052-018-6255-5)，这里的归一化按 $dk$ 独立核算。

**核对谱测度。** 设 $l=\Gamma(1-ik)2^{-ik}J_{-ik}(z)$，在左端以 $e^{-ikx}$ 为首项。从 $\operatorname{Im} k>0$ 逼近，$l$ 是左端平方可积的一支。实轴上 $f=B_\theta\bar l+\bar B_\theta l$，$W(l,f)=2ikB_\theta$。预解式 $(\Theta_\theta-k^2-i0)^{-1}$ 的核为
$$
 -\frac{l(\min(x,y)) f(\max(x,y))}{2ikB_\theta}.
$$
右端解在 $k$ 的局部复邻域用 $J_{ik},J_{-ik}$ 的线性组合延拓即可。上下边值之差为 $i f(x)f(y)/(2k|B_\theta|^2)$。由 Stone 公式，乘 $d(k^2)/(2\pi i)$ 后正好得到 $f(x)f(y)\,dk$。在正紧频带上对紧支试函数，边值连续一致，故没有遗漏奇异谱。由稠密性扩展到整个正谱空间。谱变换的像是被所有频带截断保持的闭子空间，因而为某个可测子集上的 $L^2$。若漏掉正测集，用各紧区间上可数稠密的试函数检验，就会迫使对应 $f_{\theta,k}$ 几乎处处为零，与左端振幅矛盾。

令 $P_\theta=\mathbf1_{(0,\infty)}(\Theta_\theta)$，$\mathcal H_\theta^+=P_\theta\mathcal H$。以下按 [Pawłowski 与 Ashtekar 式 (3.30)–(3.36)](https://arxiv.org/pdf/1112.0360#page=11) 选 $p_\phi>0$ 的频率支。每个读数 $s$ 对应的条件几何波函数为
$$
 \psi_s(x)=\int_0^\infty a(k)e^{iks}f_{\theta,k}(x)\,dk,
 \qquad \|\psi_s\|^2=\int_0^\infty |a(k)|^2dk . \tag{D3}
$$
积分按 $L^2$ 极限理解，约束方程按弱解理解。$k^2a\in L^2$ 时有二阶强导数。负谱会给出 $e^{\pm\nu_n s}$，与实标量动量的物理解选取不相容。下文借负谱向量检验正交性，未给宇宙加入这些随 $s$ 增长或衰减的模式。

## D4　任意两次不同的标量读数都对应不同的完整条件态

**重返 R02。** 固定 $\theta$、频率支及一张正规密度算符 $\rho$，由式 D3 唯一给出 $\rho_s=U(s)\rho U(s)^*$，其中 $U(s)$ 在谱空间乘 $e^{iks}$。最大关系解覆盖全实线，每个有限读数都可继续。R02 已排除了先变后永久停止。本模型还能同时排除平稳正规态和精确重现。

若某个 $d\ne0$ 有 $\rho_{s+d}=\rho_s$，则 $\rho$ 的任一非零特征值的非零有限维特征空间被 $U(d)$ 保持，必含 $U(d)$ 的特征向量。给定一个相位，$e^{ikd}$ 只在可数个 $k$ 上等于它，不能支撑非零 $L^2$ 向量。

再由 Riemann–Lebesgue 引理，$U(d)$ 在 $|d|\to\infty$ 时弱趋零。任取有限秩投影 $Q$ 使 $\operatorname{Tr}Q\rho>1-\epsilon$。逐项检验 $\rho$ 的谱分解得 $\operatorname{Tr}Q\rho_d\to0$。因此
$$
 \tfrac12\|\rho_{s+d}-\rho_s\|_1>0\quad(d\ne0),\qquad
 \lim_{|d|\to\infty}\tfrac12\|\rho_{s+d}-\rho_s\|_1=1.
$$
没有声称任何有限读数差都对应正交态。

## D5　只问体积是否超过一个固定门槛

**撤掉 D4 的全套几何检验。** 固定任意 $0<R<\infty$，只问 $z>R$。相应效应为 $P_\theta\mathbf1_{\{e^x>R\}}P_\theta$。记其在 $\rho_s$ 中的概率为 $p_R(s)$。每个有限 $s$ 都有 $p_R(s)>0$。

证明只需排除非零 $\psi\in\mathcal H_\theta^+$ 支撑在 $0<z\le R$。它与 D2 的全部 $g_n$ 正交。定义有界数列
$$
 m_n=\int_0^R\psi(\log z)(z/R)^{\nu_n}\frac{dz}{z},
 \qquad |m_n|\le\|\psi\|/\sqrt{2\nu_n}.
$$
展开 $J_{\nu_n}$ 的幂级数，除去首项的常系数，得
$$
 m_n=-\sum_{j\ge1}\frac{(-R^2/4)^j m_{n+j}}
 {j!\,(\nu_n+1)\cdots(\nu_n+j)} .
$$
绝对值系数和至多 $\exp(R^2/[4(\nu_n+1)])-1$，也保证逐项积分合法。取 $N$ 使该数对 $n\ge N$ 一致小于 $1/2$。取尾部上确界即得 $m_n=0$ 对所有 $n\ge N$ 成立。将 $\psi(\log z)(z/R)^{\nu_N}dz/z$ 推到 $u=(z/R)^2$，所得有限复测度的全部多项式矩都为零。由多项式稠密性，$\psi=0$。混态的结论由正权求和得到。

## D6　同一门槛的概率在两端都趋零

固定 $0<k_1<k_2<\infty$。从这段谱带到 $x>\log R$ 的积分核 $f_{\theta,k}(x)$ 是平方可积的，因为大 $x$ 处它一致为 $O(e^{-x/2})$。对应紧算符把 D4 的弱收敛送到范数收敛。用谱带截断逼近任意纯态，误差受幺正性一致控制，再对混态用支配收敛，得到
$$
 \lim_{s\to\pm\infty} p_R(s)=0 .
$$
结合 D5，从任何有限读数出发，**只看这一项体积概率就足以排除未来永久恒定**。它不必单调，也未必能单独认出任意两次读数。结论适用于正规态的有界效应，不从概率极限推出无界的平均体积有相同极限，更不把 $s=+\infty$ 当成已到达的零体积态。

## D7　不同边界之间有一组可以直接计算的重叠

现在比较 $\theta\not\equiv\eta\pmod\pi$。取 $\eta$ 边界的负谱向量 $g_n=J_{\nu_n}(z)$，这里 $\nu_n=\nu_0+2n$ 按 $\eta$ 取值。与 $\theta$ 正谱模式 $f=f_{\theta,k}$ 比较有
$$
 \langle g_n,f_{\theta,k}\rangle
 =\frac{(-1)^n b(k)}{k^2+\nu_n^2},\qquad
 b(k)=\frac{2}{\pi}N_\theta(k)\sin(\pi\nu_0/2-\theta). \tag{D4}
$$
事实上 $W(f,g_n)'=(k^2+\nu_n^2)fg_n$。左端 Wronskian 为零，右端由 D2、D3 的余弦相位及导数得到式 D4 的分子。两端乘积可积，对紧频带一致，故先配对紧频带波包即可识别此谱系数。因 $N_\theta$ 在零附近有界且在无穷远为 $O(\sqrt k)$，式 D4 右侧属于 $L^2(dk)$，于是推广到任意正谱波包。关键是 $b(k)$ 对每个 $k>0$ 都非零。

## D8　给定一张完整条件几何态，两种边界能否都合法

**条件定理。** 用同一对数体积表示对应两边的全部几何态，则
$$
 \mathcal H_\theta^+\cap\mathcal H_\eta^+=\{0\}
 \qquad(\theta\not\equiv\eta\pmod\pi).
$$

设交集中向量在 $\theta$ 正谱的系数为 $a(k)$。由它与所有 $\eta$ 负谱向量正交，式 D4 给出有限复测度
$$
 d\mu(k)=\frac{a(k)b(k)}{k^2+\nu_0^2}\,dk,\qquad
 \int d\mu=0,\qquad
 \int\frac{d\mu(k)}{k^2+\nu_n^2}=0\quad(n\ge1).
$$
最后一个等式由将 $(k^2+\nu_0^2)/(k^2+\nu_n^2)$ 分成常数项和余项得到。令 $F(t)=\int\cos(kt)\,d\mu(k)$，连续且有界。用余弦的 Laplace 变换并令 $u=e^{-2t}$，
$$
 0=\int_0^\infty e^{-\nu_n t}F(t)\,dt
   =\tfrac12\int_0^1u^{n-1}u^{\nu_0/2}F(-\tfrac12\log u)\,du\qquad(n\ge1).
$$
全部多项式矩为零，故 $F$ 恒为零。将 $\mu$ 偶延拓后用 Fourier 唯一性得 $\mu=0$，再用 $b(k)\ne0$ 得 $a=0$。若两边给出同一正规密度算符，它的非零值域便落入这个交集，也不可能。

因此在所指定的对应下，哪怕只给出一个标量读数处的精确完整条件态，也至多相容一条边界。**交集为零不表示两子空间互相正交。** 只给一个体积分布、同一窄带中心或一份带误差的数据，不能直接使用本定理。

## D9　入射与出射波包

为检验 D8 对误差有多敏感，定义 $b_\theta=\sqrt{2\pi} B_\theta$，其模为一。写
$$
 \mathcal F_+ h(u)=(2\pi)^{-1/2}\int_0^\infty h(k)e^{iku}\,dk .
$$
将 $h$ 在负半轴补零，变换按 $L^2$ 定义。式 D3 满足
$$
\begin{aligned}
 \|\psi_s-(\mathcal F_+(a\bar b_\theta))(s-x)\|_{L^2(dx)}&\longrightarrow0
 &&(s\to-\infty),\\
 \|\psi_s-(\mathcal F_+(a b_\theta))(s+x)\|_{L^2(dx)}&\longrightarrow0
 &&(s\to+\infty).
\end{aligned}
$$
先限于正紧频带。在 $x<0$，D3 的左端余项 $O(e^{2x})$ 给出平方可积核，作用于弱趋零的谱波包后范数消失。两项平面波中，一项在该半轴的范数趋零，另一项在 $x>0$ 的范数趋零，均由平移后 $L^2$ 尾部消失得到。原解在 $x>0$ 部分由 D6 处理。利用三个等距映射的一致范数界，去掉频带限制。

## D10　门槛都失去灵敏度后，体积分布还有差别吗

令 $w_s(x)$ 为条件态对数体积概率密度。由 D9 和 $\||f|^2-|g|^2\|_1\le(\|f\|_2+\|g\|_2)\|f-g\|_2$，存在归一化密度 $w_+$ 使 $\|w_s-w_+(s+\cdot)\|_1\to0$。纯态时 $w_+=|\mathcal F_+(a b_\theta)|^2$，混态时用谱分解的凸组合。于是对任意固定 $d\ne0$，
$$
 \lim_{s\to+\infty}\frac12\|w_{s+d}-w_s\|_1
  =\tfrac12\|w_+(\cdot+d)-w_+\|_1>0 .
$$
等号右边若为零，一个可积的概率密度就有非零周期，矛盾。换回体积坐标不改变总变差。D6 中任意一组有限固定正门槛最终都把概率集中在最小那格。这里若要保留差别，可以选择形如 $z>e^{u-s}$ 的门槛，某个固定 $u$ 足以区分极限分布及其平移。这要求门槛随比较日期缩小，尚未提供能自行调整的物质仪器。

## D11　无限长的近似过去也可能不足以判断边界

任意固定 $0<\theta=-\eta\le\pi/8$。对每个 $\epsilon>0$，存在这两种边界的两条正规纯态历史，使两者在所有 $s\le0$ 上迹距离都小于 $\epsilon$，而 $s\to+\infty$ 时迹距离趋于一。这里沿用 D8 的共同体积表示，在同一个 $L^2(\mathbb R,dx)$ 中比较两张条件密度算符，迹距离取差的迹范数的一半。

先匹配 D9 的入射谱 $h$，每边取 $a_\theta=h b_\theta$ 和 $a_\eta=h b_\eta$。出射谱分别为 $h b_\theta^2$ 和 $h b_\eta^2$。由 D3，
$$
 \bar b_\theta^2 b_\eta^2=e^{i\alpha_\theta(k)},\qquad
 \alpha_\theta(k)=4\arctan\!\left(\frac{\tan\theta}{\tanh(\pi k/2)}\right).
$$
$\alpha_\theta$ 严格递减，值域为 $(4\theta,2\pi)$。选 $|h|^2dk$ 在相位坐标中均分到以 $3\pi/4$、$7\pi/4$ 为中心、半宽 $\pi/16$ 的两个均匀小窗。两窗始终位于值域内。对固定的 $\theta$，谱带紧且避开零。两窗相隔 $\pi$，故出射内积恰为零。D9 给出过去无穷远处两态范数差趋零、未来无穷远处内积趋零。纯态迹距离为 $\sqrt{1-|\langle\psi,\varphi\rangle|^2}$。同时把两份谱乘以 $e^{-ikT}$，取充分大的 $T$，便得所述一致估计。

若令 $\theta\downarrow0$，以上构造的入射谱包须随之改变。由反函数 $k=(2/\pi)\operatorname{arctanh}[\tan\theta/\tan(\alpha_\theta/4)]$ 可见两窗均移向零频。若固定同一归一化入射谱 $h$，每个 $k>0$ 都有 $\alpha_\theta(k)\to0$。支配收敛给出出射内积 $\int |h(k)|^2e^{i\alpha_\theta(k)}dk\to1$，故出射态迹距离反而趋零。

差异甚至能留在出射的体积分布上。为使出射轮廓的 $u=s+x$ 有有限绝对一阶矩，可在两个相位窗上用相同的光滑紧支振幅并归一化，取相应的光滑谱包 $h$。抵消仍然精确。由 Plancherel，出射轮廓的均值差为
$$
 \langle u\rangle_\eta-\langle u\rangle_\theta
     =-\int_0^\infty |h(k)|^2\alpha_\theta'(k)\,dk>0 ,
$$
因为在本 Fourier 约定下 $u$ 对应 $i\partial_k$。这项差别依赖模型和谱包。两边的边界条件不同，初态也没有精确相等，不能据此声称同一套完整规律允许两个未来。

## D12　什么条件真正承担了结论

**重返 L27、LC30、E42、E73、E78 和 QM76。** 这里几何与标量之间有非平凡关系，连 D5 的单项几何概率都不能自某个读数起永久静止。于是这个模型排除了题设中“一切关系上的区别都已失去”的未来。它没有为一个满足那项强假设的宇宙证明时空仍然延续。

* 若撤掉固定频率方向，允许 $e^{-iks}$ 一支，同一张条件波函数可以朝相反方向推进。由 D4，选择同一非零正规纯态后，任何非零相对读数的两种推进都给出不同射线。两边的标量动量符号不同。固定同一自伴扩张后，指定频率支即可消除这个歧义。若同时保留两支，限于两份谱系数 $a_\pm$ 均满足 $a_\pm,k^2a_\pm\in L^2(dk)$ 的强解类，给定同一读数处波函数和一阶导数也足以唯一确定解，因为在每个 $k>0$ 处对应的两列行列式为 $-2ik$。
* 若撤掉共用体积表示，只按抽象谱坐标认同两边，各自都是 $L^2(\mathbb R_+,dk)$ 上乘 $e^{iks}$。相同谱系数始终相同，代价是相应体积效应需要分别按各自的核变换。D8 使用的是固定体积表示中的完整密度算符。
* 若限定为与谱乘法对易的效应，其单次概率始终相同。D4 允许全部有界几何效应，D5 只用一个体积效应。E42 限定归来后的实验，E73 加入前后操作，E78 还保留早先记录。此处三种操作许可都没有预先加入。要谈连续实验还需给出同一约束下的制备、耦合及记录自由度。
* 若改变用作钟的自由度或内积，需另证物理解空间与效应之间的对应。[Gielen 与 Menéndez-Pidal](https://arxiv.org/abs/2109.02660) 在含流体的模型中比较了不同选择。本章的延续是同一标量钟下条件几何的延续，不能解释为一条经典类时曲线穿过了无限固有时，也没有推导出独立运动的“现在”。
