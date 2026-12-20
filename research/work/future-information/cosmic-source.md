# F　把膨胀史代回引力方程

**从 A1 与 R19 返回物理。** 不再随意指定一个钟的速率。用爱因斯坦方程和物质运动方程决定几何，场的读出权限仍按 A1。单位 $c=\hbar=1$，$G$ 为牛顿常数，真空能可并入物质势。这里解的是经典引力与物质，再在其上放一个共形真空测试场。未解含探测器、量子应力反馈的半经典爱因斯坦方程。背景材料见[平直 FLRW 标量场方程](https://link.springer.com/article/10.1007/s10714-018-2402-4)和 [Rendall 对正势下限及晚期条件的研究](https://arxiv.org/abs/gr-qc/0403070)。

## F1　从可见半径和能量密度写出门槛

取空间平直 FLRW 膨胀解，总密度和压力为 $\rho,p$，满足
$$
 H^2=\frac{8\pi G}{3}\rho,\qquad
 -\dot H=4\pi G(\rho+p)=:g\ge0,\qquad H(t)\downarrow h>0.
$$
共动观察者的未来事件视界在时刻 $t$ 的物理半径是
$$
 R_e(t)=\int_0^\infty \exp[-\int_0^u H(t+v)dv]\,du .
$$
立刻得到 $1/H(t)\le R_e(t)\le1/h$，$\dot R_e=HR_e-1\ge0$。故半径、面积、面积总增量均有限。每一时刻球内物质能量按共动切片积分，
$$
 E_{\rm ball}(t)=\tfrac{4\pi}3\rho(t)R_e(t)^3
 \le H(0)^2/(2Gh^3).
$$
这是随时刻变化的区域内的物质账，不能当作全局守恒荷。把指数核记为 $K_t(u)$，再对它积分一次，
$$
 R_e(\infty)-R_e(t)=h^{-1}\int_0^\infty K_t(u)[H(t+u)-h]\,du .
$$
上界为 $(H(t)-h)/h^2$。固定任意 $\tau>0$，下界为 $[1-e^{-H(0)\tau}][H(t+\tau)-h]/[hH(0)]$。半径平方差与半径差又相差一个有正上下界的因子。令 $A_e=4\pi R_e^2$，由 A1 得严格等价
$$
 \boxed{\ \sup_T C_T<\infty
 \iff \int_0^\infty [A_e(\infty)-A_e(t)]^2dt<\infty
 \iff \int_0^\infty [\rho(t)-\rho(\infty)]^2dt<\infty .\ } \tag{F1}
$$
面积只用作几何变量。未假设面积除以普朗克面积就是可用于报时的比特数。A1 在每个模型内测试起始日，不将不同宇宙彼此当作日期。

## F2　累计的物质代价该怎样计

由 $H(t)-h=\int_t^\infty g(u)du$、非负积分换序和三角不等式，
$$
 \int_0^\infty (H-h)^2dt
 =\iint\min(u,v)g(u)g(v)du\,dv
 \le\left(\int_0^\infty\sqrt t\,g(t)dt\right)^2 . \tag{F2}
$$
故有可以核算的资源充分条件
$$
 C_T\le\frac{(4\pi G)^2}{24h}
 \left[\int_0^\infty\sqrt t\,(\rho+p)\,dt\right]^2 .
$$
普通的 $\int(\rho+p)dt$ 在这里总是有限，只有 $(H(0)-h)/(4\pi G)$。它不足以代替带权条件。F3 会给出对每个低于 $1/2$ 的幂权均失败的同一个例子。平方根权是这一族简单充分条件中的临界者，单个模型不必满足它。例如 $H-h=b(2+t)^{-1/2}/\ln(2+t)$ 的平方可积，但平方根权的积分发散。

若真空能给定 $h>0$，另有正密度流体满足 $\rho_m+p_m\ge\epsilon \rho_m$，$\epsilon>0$，且与真空能无交换，则连续性方程给 $\rho_m(t)\le \rho_m(0)e^{-3h\epsilon t}$。因此在 A 的读出权限下总日期信息有限。此项覆盖普通尘埃或辐射与常数真空能共存的理想模型。

## F3　两种相同能量上下界的自洽物质解

用一个均匀正则标量 $\varphi$ 做物质源，它与被读的测试场 $\phi$ 不同。选
$$
 H=h+b(1+t)^{-\gamma},\quad h,b,\gamma>0,\qquad
 \dot\varphi=\sqrt{\frac{b\gamma}{4\pi G}}(1+t)^{-(\gamma+1)/2},\qquad
 V(\varphi(t))=\frac{3H^2+\dot H}{8\pi G}.
$$
$\varphi$ 严格递增，可消去 $t$ 得一条固定势。两条 Friedmann 方程逐项成立，对密度求导并除以 $\dot\varphi$ 即得 $\ddot\varphi+3H\dot\varphi+V_{,\varphi}=0$。这是精确解，不使用慢滚近似。若 $b\gamma<3h^2$，势在整段为正，满足主导能量条件。若 $b\gamma<h^2$，则 $\ddot a>0$。令时间单位固定，比较 $\gamma=1$ 和 $\gamma=1/2$，取同一个 $b<h^2$。

两者有同样的 $H(0),h$，同样的总积分 $\int\dot\varphi^2dt=b/(4\pi G)$，同样的最终事件视界面积和 F1 的球内能量上界。将动能密度乘球体积再对整个未来积分，也都有限。前者在 A1 下有 $C_T\le b^2/(24h)$，后者由 E3 得 $C_T=\ln\ln T+O(1)$。后者每个幂次 $\alpha<1/2$ 都满足 $\int(1+t)^\alpha\dot\varphi^2dt<\infty$。这就证明 F2 的临界性。两例的物质势不同，比较的是同一批粗资源约束能否保证同一结论。

前者的 $\int |\dot\varphi|dt$ 也发散，不能用场走过的总路程直接判定信息。后者也许看起来利用了无界场值。下一步把场关在一个有限的取值区间内。

## F4　若物质势实解析，有限场值给出正面结论

给有限多个正则实标量 $\boldsymbol\varphi$，动能为 $|v|^2/2$，$v=\dot{\boldsymbol\varphi}$。仍设 $H\downarrow h>0$。若场值轨道闭包紧，且势 $V$ 在这个闭包的某开邻域上实解析，则
$$
 \int_0^\infty (H-h)\,dt<\infty
 \quad\Longrightarrow\quad \sup_T C_T<\infty . \tag{F3}
$$
不要求各个场单调，不要求临界点孤立。以下用 [Łojasiewicz 梯度不等式](https://arxiv.org/abs/1708.09775)，阻尼系统的方法背景见[二阶梯度系统](https://www.sciencedirect.com/science/article/pii/S0022039615002314)。

令 $V_\infty=3h^2/(8\pi G)$，$E=|v|^2/2+V-V_\infty\ge0$。有 $\dot E=-3H|v|^2$。由有界轨道、势及总密度，速度有界，$\dot v=-3Hv-\nabla V$ 有界。速度平方可积和一致连续性给 $v\to0$。又 $\ddot v$ 有界，故 $\dot v\to0$，否则沿某个分量会有长度一致为正的区间使速度改变固定大小。于是所有聚点都在 $\nabla V=0,V=V_\infty$。用这些聚点的有限覆盖，取共同 $0<\theta\le1/2$，晚期有 $|V-V_\infty|^{1-\theta}\le K|\nabla V|$。

取小 $\epsilon>0$，置 $F=E+\epsilon\,\nabla V\cdot v$。由于
$$
 \dot F=-3H|v|^2+\epsilon
 \left[\nabla^2V(v,v)-3H\nabla V\cdot v-|\nabla V|^2\right]
 \le -c(|v|^2+|\nabla V|^2),
$$
最后一步用 Hessian 有界与 $H\ge h$，而 $F\to0$，所以 $F\ge0$。由 $2(1-\theta)\ge1$ 和梯度不等式，晚期 $F^{1-\theta}\le K'(|v|+|\nabla V|)$。从而 $\dot F\le-c' F^{2(1-\theta)}$。当 $\theta=1/2$ 时指数衰减，否则 $F=O(t^{-1/(1-2\theta)})$。两者皆可积。又 $|\nabla V\cdot v|$ 可积，故 $E$ 可积。用 $E=3(H+h)(H-h)/(8\pi G)$ 得 (F3)。证明还适用于沿轨道满足同一梯度不等式的非解析势。

## F5　无限光滑、单调、有界的势也能给相反答案

这里专门检查 F4 的势条件。只用一个场 $x$，取 $x_0>0$ 充分小和 $0<x\le x_0$，
$$
 f(x)=e^{-1/x}\sin^2(1/x)+e^{-5/x},\quad
 \dot x=-f(x),\quad H(x)=h+4\pi G\int_0^x f(z)dz,\quad
 V(x)=\frac{3H(x)^2}{8\pi G}-\frac12 f(x)^2 .
$$
$x\le0$ 处延拓 $f=0$。右边各阶导数在零点全消失，$V$ 光滑，在零点不实解析。可在 $x_0$ 之外光滑截断 $f$，保持 $|f'|<3h$ 和 $f\ge0$，得到全局有界的正势。$V'=f(3H-f')$ 在经过的区间严格为正。$\dot H=-4\pi G f^2$，并且 $\ddot x+3H\dot x+V'=0$。初始解一直下降，无限时间后趋零，总场路程恰为 $x_0$，从任意小的场范围就能开始。

令 $v=1/x$。由在 $[v,v+2\pi]$ 上积分，
$$
 H(x)-h=4\pi G\int_v^\infty
 [e^{-z}\sin^2 z+e^{-5z}]z^{-2}dz
 \ge c\,e^{-v}v^{-2}.
$$
在 $v_n=n\pi$ 附近取 $|v-v_n|\le e^{-2v_n}$，有 $f(1/v)\le C e^{-5v_n}$。由 $dt=dv/[v^2 f(1/v)]$，每个这样的小区间对 $\int(H-h)^2dt$ 的贡献至少为
$$
 c'\,e^{v_n}/v_n^6 .
$$
故积分发散。由 A5，即使窗宽和间距固定，只增加符号个数也可越过任一容量上限。这个构造需要势在越来越小的场区间内保留特别精细的形状，及精确的经典演化。它没有证明量子涨落、探测器反作用等存在时仍能实现。它严格排除了从有限场范围、有限路径、无限光滑和有限累计动能直接推出 A1 所需界。

**整个例族的精确边界。** 更一般地将 $e^{-5/x}$ 改为 $e^{-p/x}$，$p\ge1$。有 $H-h\asymp e^{-v}/v^2$。于是对 $r=1,2$，
$$
 \int^\infty(H-h)^r dt\asymp
 \int^\infty\frac{e^{-(r-1)v}v^{-2r-2}}{\sin^2 v+e^{-(p-1)v}}\,dv .
$$
对每个以 $n\pi$ 为中心长 $\pi$ 的区间，指数及幂次可用中心值代替，误差仅为固定倍数。用 $\tan y$ 换元，$\int_{-\pi/2}^{\pi/2}(\sin^2 y+\delta^2)^{-1}dy=\pi/(\delta\sqrt{1+\delta^2})$。每段贡献与 $e^{[(p-1)/2-(r-1)]n\pi}(n\pi)^{-2r-2}$ 同阶。故一次积分仅在 $p=1$ 有限，日期容量恰在 $1\le p\le3$ 有限。这既说明实解析性仅是充分条件，也把 F4 的一次可积和 A1 的平方可积严格区分。

## F6　有信息可读，等待还留下什么

按 F4 取任一合格模型。A1、A6 和 J49–J51 共同限制起始日期。但 X02 仍给两种固定等待 $s_1<s_2$ 的同号概率差趋向正数。对任意给定误差要求，甚至可以用足够多相互独立准备的场把两种等待分开，每份场都要计入资源。单份上有非零差别已经足以排除“所有等待都等同于省略”。沿该世界线固有时可无限延长。这个例子在同一几何和同一读出权限内把三件事分开了。

* 任意长的未来能泄露的起始日信息有统一上限。
* 两个等待间隔仍然可以在统计上分出区别。
* 该世界线有无限长固有时。

在 F5 的反例里，若实验仅限每次固定长度，E6 的准确日期次数界仍成立。A1 的无界性是允许把实验长度也加到无界后得到的。没有一项论证要求有某个最后瞬间，也没有假设或证明真实宇宙会达到零温。
