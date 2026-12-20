# C　密度随位置变化的静态宇宙

## C1　给整个三维球面一组解

**重返 LC01、LC11、LC33。** 这次把空间均匀性去掉，并给出满足热力学要求的物质函数。静态球对称宇宙可以有非恒定密度和压力，这类背景已有 [Böhmer 与 Fodor 的研究](https://arxiv.org/abs/0711.1450)。以下构造同时检验整个紧致空间的正则性、声速、平衡条件和停止以前的物质史。解有球对称性，未要求候选未来或测量区域也有同样的对称性。

取 $8\pi G=c=1$、$\Lambda=3/2$，$G_{ab}+\Lambda g_{ab}=T_{ab}$。在单位三维球面上记圆度规为 $\gamma$，$z=\cos\chi$ 为嵌入高度，$0\le\chi\le\pi$，$w=z^2$。选定一个 $0<\lambda\le1/10$，从现在起固定。写
$$
 F=\cosh(\sqrt\lambda\,z),\quad Y=\cosh(\sqrt{2\lambda}\,z),
 \quad N=Y/F,\quad h=F^{-2}\gamma,
 \quad g=-N^2 ds^2+h .
$$
时空为 $\mathbb R\times S^3$，流体四速度 $U=N^{-1}\partial_s$。两个极点和赤道都是内点，$F,N$ 在整球上光滑，$N\ge1$。压力各向同性可以直接核对。静态度规的 Ricci 张量有
$$
 R_{ss}=N\Delta_h N,\quad R_{si}=0,\quad
 R_{ij}=\operatorname{Ric}_{ij}(h)-N^{-1}\nabla^h_i\nabla^h_j N .
$$
这些式子用时间方向的联络系数 $\Gamma^s_{si}=\partial_i\ln N$、$\Gamma^i_{ss}=Nh^{ij}\partial_jN$ 即得。撇号在此对 $z$ 求导。用 $\nabla_\gamma^2 z=-z\gamma$，在 $h=F^{-2}\gamma$ 的联络中，$\operatorname{Ric}(h)$ 和 $\nabla_h^2N$ 的无迹部分分别为 $F''/F$ 和 $N''+2F'N'/F$ 乘同一个 $(dz\otimes dz)^{\rm TF}$。所以
$$
 R_{ij}^{\rm TF}
 =\left(2F''/F-Y''/Y\right)(dz\otimes dz)_{ij}^{\rm TF}=0 .
$$
Hamilton 约束和 $ss$ 方程遂给出完整完美流体源，
$$
 \rho=3F^2+2F\Delta_\gamma F-3|\nabla_\gamma F|^2-\Lambda,\qquad
 P=\frac{2\Delta_hN/N-\rho+2\Lambda}{3},\qquad W=\rho+P .
$$
此处 $\Delta_\gamma F=(1-z^2)F''-3zF'$，$\Delta_hN=F^2\Delta_\gamma N-FF'(1-z^2)N'$。收缩 Bianchi 恒等式给出 $P_w=-W N_w/N$，在特殊纬度按连续性取值。所有上式对 $w$ 解析。

## C2　能量条件与声速不靠小量展开

由 $F'^2=\lambda(F^2-1)$，
$$
 \rho=3F^2-6zFF'+\lambda(1-w)(3-F^2)-3/2,\qquad
 \rho_w=-5\lambda F^2-\lambda(1-w)FF'/z .
$$
在 $z=0$ 按极限取 $F'/z=\lambda$。$F\le e^{\lambda/2}\le20/19$，$0\le F'/z\le\lambda F$。对 $x=\sqrt{\lambda w}$，
$$
 \frac{N_w}{N}
 =\frac{\lambda}{2x}\left(\sqrt2\tanh(\sqrt2 x)-\tanh x\right).
$$
用 $\tanh$ 在正半轴的凹性作上界，用 $x-x^3/3\le\tanh x\le x$ 作下界，得到
$$
 5\lambda\le-\rho_w\le6\lambda,\qquad
 13\lambda/30\le N_w/N\le\lambda/2 .
$$
赤道处 $\rho(0)=3/2+2\lambda$、$P(0)=1/2$。向极点积分，在 $W>0$ 的第一段，$\rho,P$ 递减，$W\le 2+2\lambda$。故 $\rho\ge3/2-4\lambda\ge1.1$，$P\ge1/2-(1+\lambda)\lambda\ge0.39$，排除了 $W$ 的第一个零点。全域有
$$
 1.1\le\rho\le1.7,\qquad 0.39\le P\le0.5,\qquad
 \frac1{10}<\frac{P_w}{\rho_w}\le\frac{11}{50}.
$$
密度从赤道到极点至少相差 $5\lambda$。最后的比值目前只是沿平衡剖面的斜率，下面把它落实为固定熵与成分的声速平方。

## C3　全空间共用一条物质律

取比容 $V=1/n$，$n$ 是粒子数密度。先规定平衡曲线上的比容
$$
 V_0(w)=\frac{2}{N(w) W(w)},\qquad
 \frac{(V_0)_w}{V_0}=-\frac{\rho_w}{W}>0 .
$$
因此可对 $V_0$ 求逆。令 $E_0(V_0(w))=V_0(w)\rho(w)$。在整个闭区间 $V_0([0,1])$ 及其稍大的开邻域有单一解析函数 $E_0$，这是由导数严格正及端点解析性得到的。直接微分，
$$
 E_0'=-P,\qquad E_0''=\frac{W}{V_0}\frac{P_w}{\rho_w}>0 .
$$
以上对比容求导。引入单位粒子熵 $\sigma$ 和一个内部反应量 $q$，令
$$
 \eta=\sigma+q^2,\qquad a=1+\eta/2,\qquad
 E(V,\sigma,q)=a E_0(V/a)+\frac{\kappa}{2}\eta^2,\qquad \kappa>0.
$$
只用 $a>0$、$V/a$ 在上述开邻域内的物态，固定 $\lambda,\kappa$ 后函数中没有空间坐标或日期。取 $\rho=E/V$，$P=-E_V$，$T=E_\sigma$。在 $\eta=0$ 时恢复全部 C1 数据。固定 $\sigma,q$ 时 $\partial_V\rho=-W/V$，故 $c_s^2=VE_{VV}/W$，在本历史上严格等于 C2 的比值。正温、正焓和亚光速的严格界由连续性延至附近。这里的声速只指冻结成分的热力学偏导，不单凭此量推出含任意反应的偏微分方程适定。

## C4　红移平衡与严格切平面同时成立

在终态取 $V=V_0,\sigma=q=0$。定义化学势 $\mu=E+PV-T\sigma$，这里熵零点按终态选定。微分 C3 的物质律给
$$
 T=(E_0+PV_0)/2=1/N,\qquad
 \mu=2/N .
$$
因此 $NT=1$、$N\mu=2$。关于静态引力场中的温度与化学势条件，可参照 [Klein 的原文](https://doi.org/10.1103/RevModPhys.21.531)。在同一终态，比能的 Hessian 二次型是
$$
 E_0''(V_0)(\delta V-V_0\delta\sigma/2)^2
 +\kappa(\delta\sigma)^2+2T(\delta q)^2 .
$$
它在整个平衡曲线上一致正定。由紧致性，在每个平衡点的一致小邻域内，有与位置无关的常数 $m>0$，
$$
 E(V,\sigma,q)-E_0(V_0)+P(V_0)(V-V_0)-T(V_0)\sigma
 \ge m\left((V-V_0)^2+\sigma^2+q^2\right).
$$
这里 $P(V_0),T(V_0)$ 指该位置的平衡值。非零的平衡压力梯度并不破坏这个局部严格下界。等价地，沿平衡曲线以 $N$ 作为坐标，有 $dP/dN=-W/N$，红移后的热力学系数是同一对常数。

## C5　宇宙曾发生真实的反应，且反应在整片空间结束

**重返 LC03–LC06。** 几何与应力现在可以从来不动，但内部反应量和熵曾发生过变化。固定 $k=4$，取 $0\le q<e^{-k}$。以 $D=U^b\nabla_b$ 写自主反应律
$$
 Dq=-q\big(\ln(1/q)-k\big)^2
$$
在 $q=0$ 时右端取零。给定完整过去与未来如下，
$$
 V=V_0(w),\qquad
 q(s,x)=
 \begin{cases}
 \exp[-k+1/(N(x)s)],&s<0,\\
 0,&s\ge0 ,
 \end{cases}
 \qquad \sigma=-q^2 .
$$
每条静止流线的固有时以 $N(x)s$ 计，逐点微分即得反应律。$N$ 光滑且上下有界，任意混合导数中的逆幂都被负指数压住，故接面光滑。$s<0$ 时 $Dq<0$、$D\sigma=-2qDq>0$。数密度和流速不变，$\nabla_b(nU^b)=0$，$\nabla_b(n\sigma U^b)=nD\sigma\ge0$。过去各处 $\eta=0$，能量密度、压力和温度仍由 C1–C4 给出，局部第一定律中的两项 $T D\sigma+E_q Dq$ 恰好抵消。过去无须化学平衡。全过程都没有任何外加开关。

这是一种没有热传导的反应流体。非负的 $q$ 从零不可能再自行增加。内部反应律在零附近斜率无界，所以允许不同历史在未来汇合。仅靠这条事实还不能禁止重新形成流动、密度扰动或引力波，排除那些变化必须另用整套耦合方程的论证。这个例子也没有声称几何曾经膨胀，或证明真实微观物质有此种反应律。

## C6　自由下落的轨道与停在原地的流体

**重返 LC12、LC33。** $N$ 正且有共同上下界，$h$ 是紧致球面的光滑正定度规。以 $s$ 参数化因果曲线有 $|dx/ds|_h\le N$，每张切片是柯西面。整个时空满足 LC33 的平稳度规估计，两向类时测地完备，因而由 LC12 所用的 [Galloway、Ling 与 Sbierski 定理](https://arxiv.org/pdf/1704.00353#page=1) 已经连续不可延拓。有限的空间光学直径还使任意两个静止位置有充分时间传递因果影响，未出现把它们隔开的视界。这只是一条几何事实，不额外假定可操纵的信号源。

静止流体的四加速度是 $\nabla_h\ln N$，通常不为零，由压力梯度平衡。放入一颗新的自由落体会改变初始资料。已经存在的测地线作为几何对象，与原解中自动产生并记录轨道的实际试验有不同前提。

## C7　短间隔的几何时距由当地速率决定

**重返 LC14、LC27、LC29。** 固定反应停止切片 $\Sigma=\{s=0\}$。同一位置的静止路径长 $N(x)s$，从 $\Sigma$ 上任意位置到 $(s,x)$ 的最大固有时记作 $D_\Sigma(s,x)$。设 $M=\max N$，$L=\max|\nabla_hN|$。任意未来类时曲线以 $s$ 为参量，速率记为 $v(t)=|\dot x(t)|_h$。则
$$
 0\le D_\Sigma(s,x)-sN(x)\le ML^2 s^3/6 .
$$
下界用原地路径。上界用 $\sqrt{N^2-v^2}\le N-v^2/(2M)$ 和 $N(x(t))-N(x)\le L\int_t^s v(r)\,dr$。换积分顺序后逐点最大化 $Lrv-v^2/(2M)$，上界就是 $\int_0^s ML^2r^2/2\,dr$。所以 $D_\Sigma(s,x)/s$ 在 $s\downarrow0$ 时一致趋于 $N(x)$。两个位置经历同一个静态坐标间隔，其原地固有时之比恒为两地 $N$ 的比值。这件事不依赖于一个还能自行运转的物质钟。

## C8　很长的几何时距由全空间最快的位置决定

再取 $A$ 为南北两极的集合，令 $d_*(x)$ 为从 $A$ 到 $x$ 的加权最短路长，线元为 $\sqrt{(M/N)^2-1}\,dl_h$。按径向积分即可求出，
$$
 d_*(x)=\int_0^{\min(\chi,\pi-\chi)}
 \sqrt{(M/N)^2-1}\,\frac{d\theta}{F(\cos\theta)} ,
$$
式中 $N$ 在 $\theta$ 处取值。任一路径都要走过相应纬度，沿最近极点的子午弧达到此值。由 C2，
$$
 \frac{13\lambda}{30}\sin^2\chi\le M-N\le
 \frac{M\lambda}{2}\sin^2\chi,\qquad
 \sqrt{(M/N)^2-1}\le M\sqrt\lambda\sin\chi .
$$
故 $d_*(x)\le M\sqrt\lambda(1-|\cos\chi|)\le C(M-N(x))$，可取 $C=30M/(13\sqrt\lambda)$。对任意 $s\ge0$，
$$
 0\le D_\Sigma(s,x)-Ms+d_*(x)\le d_*(x)e^{-s/C}.
$$

为证明，定义缺额 $\Delta=Ms-D_\Sigma(s,x)$。Cauchy 不等式给
$$
 M-\sqrt{N^2-v^2}\ \ge\ v\sqrt{(M/N)^2-1}.
$$
沿任一路径的固有时缺额至少为其加权路长。在最短子午弧上用 $v=N\sqrt{1-(N/(M+\delta))^2}$，$\delta>0$，以 $M+\delta$ 代替 $M$ 时上述不等式取等。该弧运行时间有限。若可用时间长于运行时间，在极点先静止补足，按 $M$ 计算的缺额不超过按 $M+\delta$ 计算的弧长。先固定 $\delta$ 后令 $s$ 趋于无穷，再令 $\delta\downarrow0$，由支配收敛得 $\limsup_{s\to\infty}\Delta\le d_*(x)$。静态性允许把长路径的任何末段平移回从 $\Sigma$ 出发，舍弃首段只会减小非负缺额，所以 $\Delta$ 随 $s$ 不减，给出全部 $s$ 的上界。极点自身取静止路径即可。

最后，沿任一终点为 $x$ 的候选路径记 $c(t)$ 为到 $t$ 为止的累计缺额，$b=d_*(x)-c(s)$。余下路径至少付出 $d_*(x)-d_*(x(t))$，故 $d_*(x(t))\ge c(t)+b$。于是
$$
 c'(t)=M-\sqrt{N(x(t))^2-v(t)^2}
 \ge M-N(x(t))\ge \frac{c(t)+b}{C}.
$$
从 $c(0)=0$ 积分，$d_*(x)=c(s)+b\ge b e^{s/C}$。对全部候选路径取缺额下确界，得到所需上界。因此短段的初始时距增长率为当地 $N(x)$，长段的平均增长率则为全空间的 $M$。两者都使用了给定的起点切片，未在静止宇宙中引入能自动测量它们的读者。
