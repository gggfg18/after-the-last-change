# O　允许读完就重置，原来的能量限制还成立吗？

[N3](read-energy.md) 对忽略结果后保持单位算符的两台仪器给出了匹配的能量代价。现在保留同一场、真空、严格类时分离的读区、每次独立制备和单独计量场能量的约定。只要求每台有 $\sum K_i^*K_i=I$，撤去 $\sum K_iK_i^*=I$。固定非空开读窗和两种不同的后窗平移，允许使用窗内任意光滑紧支撑源，不要求第二台源与第一台同形。记两台无量纲预算 $x_i=\ell E_i$，最优输出总变差为 $D_*(x_1,x_2)$。

**结论。** 令 $x\downarrow0$。撤去第二归一式后出现严格的中间情形
$$
 \frac{D_*(x,x)}x\longrightarrow\infty,\qquad
 \frac{D_*(x,x)}{\sqrt x}\longrightarrow0.
$$
因此固定正预算仍不足以在任意短尺度维持固定优势。但 N3 的线性上界已经失效。这两条极限没有给出精确等价阶。这里允许一般局域测量，重置只是一种直观的动机，不声称任意简单复位器都能带来改善。

## O1　普适收敛

按 H 的缩放取 $\ell=1$。设两台的正结果效应为 $P,Q$，真空期望为 $p,q$。第一台正结果的非归一化后态
$$
 \rho_+=\sum_{i\in+}|K_i\Omega\rangle\langle K_i\Omega|
$$
有迹 $p$、平均能量至多 $x_1$。跨窗对易给出
$$
 \langle PQ\rangle-pq=\operatorname{tr}\rho_+(Q-qI).
$$
若 $p>0$，对归一化态使用 [H2](energy.md) 的 $\beta=1$ 结论，绝对值至多 $Cp\min(1,\sqrt{x_1/p})\le C\sqrt{x_1}$。为零时显然成立。H1 的证明对任何固定有界双锥适用。两台对换亦然。用 N2 的二元表关系，
$$
 D_*\le C\min(1,\sqrt{x_1},\sqrt{x_2}).
$$
只要任一台预算为零就完全无效。未用反向 Kraus 能量。单独任一台不随另一台改变的边际仍由对易与保概率保证。

**另一个直接的常数界。** 将第一台输出纯化为 $\Psi=\sum K_i\Omega\otimes|i\rangle$。移动后窗 $\tau=\ell|s_2-s_1|$ 等价于用同一联合测量读 $\Psi$ 或 $(e^{-i\tau H}\otimes I)\Psi$，其中辅助空间仅保留分组下标。纯态总变差上界不超过两向量距离，而 $2(1-\cos z)\le2|z|$。跨窗对易时还可互换两台，得到
$
 D_*\le\min(1,\sqrt{2\tau\min(E_1,E_2)}).
$

## O2　为什么两台都省能时，平方根界还可严格改善？

给定 $x_2\to0$，写 $A=Q-qI$。先证这族有界算符在真空表示下弱趋于零。选与后窗类空分离的固定开双锥 $B$。对任意局域有界 $T\in\mathcal M(B)$，O1 的后态论证给 $|\langle\Omega,TA\Omega\rangle|\le C_B\|T\|\sqrt{x_2}$，将实部虚部分开即可。因 $A$ 与该双锥对易，这也控制 $T_1\Omega,T_2\Omega$ 间的矩阵元。真空对任一非空开双锥循环，故弱收敛。此处用 [Reeh–Schlieder 定理](https://arxiv.org/abs/1803.04993)，在本模型也可用 O3 的单粒子稠密性与指数向量展开直接证明。

需要把弱收敛变成能量有界时的一致控制。对任意固定 $M<\infty$，令 $P_\lambda$ 为能量不超过 $\lambda$ 的投影。由 H1 的正规序展开，有
$$
 \sup_{0<\lambda\le M}\lambda^{-1}\|P_\lambda A P_\lambda\|\longrightarrow0 .
$$
给出细节以免把弱收敛误作范数收敛。对 $k\le M$，在 H1 第二步中先把每个平面波乘 $\sqrt{k}$。所得实部与虚部的柯西数据随 $k\in[0,M]$ 和方向连续，截断后相应的实 Riesz 向量构成范数紧集。每个固定阶的正规序核乘 $\prod_i\sqrt{k_i}$，都是 H1 的 $F_A$ 在这些方向上的固定阶导数。导数为有限个连续依赖方向的有限粒子矩阵元之和，故在这些紧集上一致趋零。对一般局域算符，先用等范数界的 Weyl 有限和强逼近，逐固定阶同样有一致收敛，H1 的可和主界使核公式传至弱闭包。H1 的 $j$ 阶估计将 $C$ 换为只依赖 $M$ 的常数，除以 $\lambda$ 后由 $(2C_M)^j j^{j/2}M^{j-1}/j!$ 一致控制，和可收敛。零阶为零，断言得证。

对 $\rho_+$ 重用 H2 的分层估计。能量至多 $M$ 的项至多 $o_M(1)\sqrt{M x_1}$ 加首层 $o_M(1)x_1$，这里 $o_M(1)$ 指 $M$ 固定时随 $x_2\to0$ 趋零。高于 $M$ 的部分及交叉项至多 $3\sqrt{x_1/M}$，因为 $\operatorname{tr}\rho_+\le1$。先令两预算趋零再取 $M$ 大，互换两端，得到
$$
 D_*(x_1,x_2)=o\big(\sqrt{\min(x_1,x_2)}\big)\quad\text{当两预算同趋零}.
$$
若只有一台预算趋零，另一台固定为正，N3 和 O1 已给出匹配的平方根阶。

## O3　两种方向的能量可以差很多

记 $h_f(\mathbf k)=\widehat f(k,\mathbf k)/\sqrt{2k(2\pi)^3}$，时间 Fourier 号取正，即积分中用 $e^{ikt}$。允许复测试源 $f$，并写 $D_f=\phi(f)$，其厄米共轭是 $D_{\bar f}$。实际耦合将在 O4 拆成两个实源。令
$$
 e(f)=\|H^{1/2}D_f\Omega\|=\|\sqrt{k} h_f\|_2,\qquad
 r(f)=h_f+h_{\bar f}.
$$
两种时间平移在单粒子空间之差记为 $U=e^{iks_2}-e^{iks_1}$。要证
$$
 \sup_{e(f)=e(g)=1}
 |\operatorname{Re}\langle r(f),U r(g)\rangle|=\infty ,
$$
$f$ 固定支撑于前开窗，$g$ 于后窗平移前的开集内。支撑条件使候选两对始终严格类时分离。

**稠密性。** 任一非空开窗内复 $g$ 的 $\sqrt{k}h_g$ 在 $L^2(d^3 k)$ 中稠密。设一向量与它们全正交。在窗内取时间小段乘空间小球。对任一该球内光滑紧支撑空间函数，其傅里叶变换与这个向量之积可积。正交性说明相应的单边频率积分在实时间小段为零。它在上半平面全纯、连续到边界，沿零段反射后由恒等定理恒零。按半径分解并用傅里叶唯一性，取空间测试函数的可数稠密集，得到几乎每个半径上的球面波叠加在小球恒零。它关于空间点实解析，故处处为零，球面测度 Fourier 唯一性给原向量为零。去掉 $\sqrt{k}$ 的版本同理，因三维原点可积。实测试向量的复线性张成因而稠密，真空与局域 Weyl 指数向量的循环性可逐阶极化得到。

**只保留一项。** 四个内积中，两窗对易使
$$
 \langle h_{\bar f},U h_{\bar g}\rangle=\overline{\langle h_f,U h_g\rangle},\qquad
 \langle h_f,U h_{\bar g}\rangle=\overline{\langle h_{\bar f},U h_g\rangle}.
$$
这些恒等式可将每个平移的场乘积换序后取共轭逐项验证。第一对由 $|e^{iks_2}-e^{iks_1}|\le k|s_2-s_1|$ 控制，总模至多 $2|s_2-s_1| e(f)e(g)$。其余两项的实部之和，在 $e(g)=1$ 时由上述稠密性可任意逼近
$$
 2\|k^{-1/2}U^* h_{\bar f}\|_2 .
$$

**选择前源。** 取实、紧支、非负非零光滑包络 $\psi$ 在前窗内，$f_K=\psi(t,\mathbf x)e^{iK(t-\mathbf n\cdot\mathbf x)}$，$|\mathbf n|=1$。正频壳上时间频率为 $k+K$，故 $e(f_K)$ 比任意逆幂更快地趋零。另一方面 $h_{\bar f_K}$ 在 $\mathbf k=K\mathbf n$ 附近命中包络的零频。取 $K\to\infty$ 使 $K(s_2-s_1)$ 为奇数倍 $\pi$。在该处固定小球中 $|U|$ 与包络傅里叶模都有统一正下界，故上述范数至少为 $c/K$。可取 $e(f_K)>0$ 的序列，例如令 $K$ 在上述中心附近稍作变动，避开 $\widehat\psi(2K,2K\mathbf n)$ 的离散零点。除以 $e(f_K)$ 后得到所需无界性。

## O4　把复源变成实际有界的二值仪器

令 $f=a+ib$，其中 $a,b$ 实。把一只新比特置于 $|0\rangle$，用通常的 Pauli 矩阵作如下局域幺正操作
$$
 V_f(\lambda)=\exp(-i\lambda\,\sigma_x\otimes\phi(b))\,
                \exp(i\lambda\,\sigma_y\otimes\phi(a)).
$$
因为 $\sigma_y|0\rangle=i|1\rangle$，$|1\rangle$ 支的首项为 $-\lambda(\phi(a)+i\phi(b))=-\lambda D_f$。将两支向量分别记作 $L_0\Omega,L_1\Omega$，则
$$
 L_0\Omega=\Omega+O(\lambda^2),\qquad L_1\Omega=-\lambda D_f\Omega+O(\lambda^2)
$$
在 $H^{1/2}$ 的图范数中成立。理由是每个矩阵元都是有限个 Weyl 算符的线性组合，作用于真空成为相干向量，光滑源给有限能量并允许逐项求导。故非选择测量增加能量为 $\lambda^2 e(f)^2+o(\lambda^2)$。这是局域代数中理想可用的操作，不额外要求每个因子本身的峰值能量也受限。

读出辅助比特的 $\sigma_x$，两 Kraus 算符是 $(L_0\pm L_1)/\sqrt2$，自动保概率。正结果效应作用在真空上为
$$
 P_+(\lambda)\Omega=\tfrac12\Omega-\tfrac\lambda2 r(f)+O(\lambda^2)
$$
其中单粒子向量按 Fock 嵌入。给第二台用 $g$ 和同一强度。由 $P_+=(I+L_0^*L_1+L_1^*L_0)/2$ 可直接求导。完整 Fock 时间平移之差消灭真空，故平移不变性使所有单台项相消，两个候选正正格之差为
$$
 \tfrac{\lambda^2}4 \operatorname{Re}\langle r(f),U r(g)\rangle+o(\lambda^2).
$$
先按 O3 选固定的一对归一源使系数任意大，再令 $\lambda=\sqrt{x/2}$。对该对固定源，充分小的所有 $x$ 都能让两台成本各自不超过 $x$。由二元表公式，$D_*(x,x)/x$ 最终大于任意预定常数。此极限的次序正是为何须允许随预算优化源。并未证明同一个固定形状和固定耦合的实体设备可达无界改进。
