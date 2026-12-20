# B　完全热平衡中能读出怎样的分支

## B1　把启动和记录计入同一平衡态

**重返 L17、L18、B34。** 旧例给出平稳的初态，在读第一答后重新产生等待差别。这里把启动器、能量来源、记忆和被测物一起纳入同一个热态。新增条件是第一答在整机里实际可读。我们只问选定这个分支以后，自由等待能否改变预测。第二次若再接入新的制备器就须重新核算。

设全体可观测量构成冯诺依曼代数 $\mathcal N$，物理时间演化为自同构群 $\alpha_t$，$\omega$ 是忠实正规 KMS 态，逆温度 $0<\beta<\infty$。在有限维这意味着整机处于相互作用已计入的 Gibbs 态。给定有限个正规正泛函及读数效应
$$
 \sum_i\phi_i=\omega,\qquad
 A_i\ge0,\qquad\sum_i A_i=I,\qquad
 p=\sum_i\phi_i(A_i).
$$
$\phi_i(I)$ 是标签 $i$ 的概率，$p$ 是读对概率。标签可以是某次启动、刚写下的答案，或一份完整历史。任何分支操作只要忘记标签后整机仍是原热态，都给出这种分解。我们甚至放宽到所有这样的分解，不保证它们都能由内部装置制备。

为给出上限，另让调查者免费知道真实标签。定义
$$
 T(t)=\frac12\sum_i\|\phi_i\circ\alpha_t-\phi_i\|,
 \qquad g=\frac{|t|}{\beta\hbar}.
$$
在等待与不等待等可能时，知道标签后的最佳正确率为 $(1+T)/2$。若无标签且只看平均态，平稳性已给出零优势。可读性 $p$ 检验记录是否存在于整机内，不要求在等待前实际执行一遍有扰动的测量。

## B2　无错可读的分支都是静止标签

若 $p=1$，令 $P_i$ 为 $\phi_i$ 的支撑投影。由 $\phi_i(I-A_i)=0$ 得 $A_iP_i=P_i$。其余 $A_jP_i=0$。于是不同的支撑相互正交。因 $\omega$ 忠实，它们的和是单位，故 $A_i=P_i$，且对一切 $X\in\mathcal N$，
$$
 \phi_i(X)=\omega(P_iXP_i)=\omega(P_iX)=\omega(XP_i).
$$
所以 $P_i$ 在 $\omega$ 的中心化子中，即与所有 $X$ 交换次序时保持期望。这不要求它在代数中心。

在有限非零逆温下，中心化子正是 $\alpha_t$ 的不动点代数。直接证明如下。把满足 $\omega(PX)=\omega(XP)$ 的投影 $P$ 代入 KMS 条件。以 $\omega(X\alpha_t(P))$ 为下边界的有界解析函数，上边界为 $\omega(\alpha_t(P)X)$，由平稳性及中心化子条件，两边界在每个实 $t$ 都相同。沿虚方向周期延拓，通过 Morera 定理接合边界，得到有界整函数，故为常数。取 $X=(\alpha_t(P)-P)^*$ 并用忠实性，得 $\alpha_t(P)=P$。反过来若 $P$ 固定，则下边界为常数，边界唯一性使上边界也为同一常数。

因此可无错读取的分解恰好来自一组固定正交投影，所有 $\phi_i$ 都平稳，$T(t)=0$。零温基态或无限温度迹态不满足这套前提。例如在二态系统的迹态里，可取任意一组相互正交的纯态作等权分解，它们可以在给定动力学下转动。

## B3　从对易代数到频率权重

**重返 L18。** 现在不限制仪器的 Kraus 形式，不用平均功作输入，改由整机记录的可读性来约束每个分支。以下以第二个变量为内积线性变量。

取 $\omega$ 的标准 GNS 表示，循环分离向量 $\Omega$，模共轭 $J$，模算符 $\Delta$，$L=\ln\Delta$，则
$$
 U_t=e^{-itL/(\beta\hbar)},\quad
 \alpha_t(X)=U_t X U_t^*,\quad
 J\mathcal N J=\mathcal N',\quad
 J L J=-L,\quad JU_t=U_tJ .
$$
这些关系可对照 [Pillet 第 72–73 页命题 12](https://pillet.univ-tln.fr/data/pdf/qds.pdf#page=72) 及 [Dereziński 与 Pillet 第 2 页定理 6、8](https://pillet.univ-tln.fr/data/pdf/Tomita-Takesaki_theory.pdf#page=2)。因 $J$ 反线性，最后一个等式没有改变 $t$ 的符号。

每个 $\phi_i\le\omega$。在稠密向量 $X\Omega,Y\Omega$ 上，正型 $\phi_i(X^*Y)$ 由 Cauchy 不等式受 $\|X\Omega\|\|Y\Omega\|$ 控制，故由一个正收缩 $E_i'$ 表示。把 $Z$ 从 $Y$ 前移至 $X$ 的一侧得到 $E_i' Z=ZE_i'$。这些算符之和为 $I$，
$$
 \phi_i(X)=\langle\Omega,X E_i'\Omega\rangle,\qquad E_i=J E_i'J\in\mathcal N .
$$
$E_i'$ 只用于表示泛函，并未给实验者增加一个测量通道。

对自伴 $B,X\in\mathcal N$，写 $b=B\Omega$，$x=X\Omega$，$C=\operatorname{sech}(L/2)$。有
$$
 \langle b,Jx\rangle=\operatorname{Re}\langle b,Cx\rangle. \tag{B1}
$$
确实，$Jb=e^{L/2}b$，$Jx=e^{L/2}x$，且 $JCJ=C$。将右侧内积及其共轭平均，后者等于 $\langle e^{L/2}b,C e^{L/2}x\rangle$。谱定理和 $(1+e^s)\operatorname{sech}(s/2)/2=e^{s/2}$ 给出公式。这里用的是二次型，$b,x$ 在 $\Delta^{1/2}$ 的定义域内即可。由于 $U_tx=\alpha_t(X)\Omega$，平移后的向量也满足同一公式。

## B4　二值标签的精确上限

固定 $g>0$，要求二值读对概率至少为 $p_0\in[1/2,1]$。令 $u_*$ 为 $(0,\pi/(2g))$ 内唯一的根，令 $u$ 取下式中的较小值，约定分母为零时第二项为无穷。
$$
 \tan(gu_*)\tanh u_*=g,\qquad
 u=\min\left\{u_*,\operatorname{arcosh}\frac1{2p_0-1}\right\}.
$$
在 B1 的全部热态分解中，允许选取整机系统，有
$$
 \boxed{\sup T(t)=\operatorname{sech}u\sin(gu)
 \le 2g\sqrt{p_0(1-p_0)}.} \tag{B2}
$$
$g=0$ 时直接取零。

取 $x=(E_+-E_-)\Omega$，有 $\|x\|\le1$。用式 B1 和自伴收缩 $A_+-A_-$ 得 $2p_0-1\le\|Cx\|$。两分支平移前后之差互为相反数。对 $\phi_+-\phi_-$ 的平移差用全部自伴收缩取上确界，得
$$
 T(t)\le\tfrac12\|C(U_{-t}-I)x\|.
$$
取 $x$ 对 $L$ 的谱测度，以 $y=\operatorname{sech}^2(s/2)$ 推到 $[0,1]$，总质量若不足一，在 $y=0$ 补齐。则
$$
 \mathbb E y\ge(2p_0-1)^2,\quad T^2\le\mathbb E f(y),\qquad
 f(\operatorname{sech}^2 v)=\operatorname{sech}^2 v\sin^2(gv),\quad f(0)=0,\quad v\ge0.
$$
用 $|\sin(gv)|\le g\sinh v$ 便得较简的上界。为取精确值，把 $f$ 在 $y\le\operatorname{sech}^2 u_*$ 的部分改为常数 $f(\operatorname{sech}^2 u_*)$。这是上界。第一峰由求导得到，根唯一由两个正增函数的乘积得出。$v\ge\pi/(2g)$ 的部分受 $\operatorname{sech}^2(\pi/(2g))$ 控制。

改后的函数单调不增且凹。在 $0<v<u_*$ 上，
$$
 \frac{df}{dy}=\sin^2(gv)-\tfrac g2\sin(2gv)\coth v .
$$
该导数对 $v$ 的导数为
$$
 g\sin(2gv)\left(1+\frac{1}{2\sinh^2 v}\right)-g^2\cos(2gv)\coth v .
$$
余弦非正时上式非负。余弦为正时用 $\tan(2gv)\ge g\tanh(2v)$ 即可。$y$ 随 $v$ 减小且接合处斜率为零，故可用 Jensen 不等式，得到式 B2 的上界。

取 Pauli 矩阵 $Z,X$，令整机二态热密度为 $\rho=(I+\tanh u\, Z)/2$，哈密顿量为 $-\ln\rho/\beta$。两支的次归一密度取
$$
 \sigma_\pm=\sqrt\rho\,\frac{I\pm X}{2}\sqrt\rho .
$$
读 $X$ 得正确率 $(1+\operatorname{sech}u)/2\ge p_0$，两支归一后的横向分量为 $\pm\operatorname{sech}u$，平移的相位差大小为 $2gu$，故取等。这个构造实现的是热态分解和可读率，未证明分解所对应的制备过程无需外界帮助。固定 $g>0$ 且 $p_0\uparrow1$ 时，最优值渐近为 $2g\sqrt{1-p_0}$。若让 $u\downarrow0$ 且 $g=\pi/(2u)$，则可读率和等待可辨度同时趋于一。这说明固定间隔的结论不能直接对所有等待取上确界。


## B5　罕见启动和多种标签

有时只关心一次极其罕见的启动。省去标签下标，记 $r=\phi(I)>0$，$q=\omega(A)$，$c=\phi(A)$。召回率 $c/r$ 表示实际启动中有多少次能够报出，阳性可信度 $c/q$ 表示报出时有多大概率确实启动。若 $q=0$，涉及该比的乘积取零。

定义 $K'(0)=0$，对 $g>0$ 定义
$$
 K'(g)=\sup_{s>0}\frac{4\sin^2(gs/2)}{\tanh^2(s/2)},\qquad
 4\le K'(g)\le4+4g^2 .
$$
下界取 $s=\pi/g$，上界用 $\coth^2 v=1+1/\sinh^2 v$。则单支和全体分别满足
$$
 \boxed{\frac{\|\phi\circ\alpha_t-\phi\|}{2r}
 \le\sqrt{K'(g)\left(1-\frac cr\frac cq\right)},\qquad
 T(t)\le\sqrt{K'(g)(1-p^2)}.} \tag{B3}
$$
两式还都可截到一。单支结果不要求启动概率有共同的正下界。

证明取 $x=E\Omega$，$z=E'\Omega=Jx$，$a=\|x\|^2\le r$。由式 B1，$d=\|Cx\|^2\ge c^2/q$。因 $JU_t=U_tJ$ 且 $1-C^2=\tanh^2(L/2)$，有
$$
 \|(U_{-t}-I)z\|^2\le K'(g)(a-d).
$$
$\phi$ 等于向量 $z$ 给出的泛函加上由 $E'-(E')^2$ 给出的正泛函，后者质量为 $r-a$。向量部分平移差的半范数至多是 $\sqrt a\,\|(U_{-t}-I)z\|$，只需在前后两项各加减一个交叉项。故对 $g>0$，
$$
 \tfrac12\|\phi\circ\alpha_t-\phi\|
 \le\sqrt{a K'(g)(a-d)}+r-a
 \le\sqrt{rK'(g)(r-c^2/q)}.
$$
最后一步因为 $\sqrt{a(a-d)}$ 在 $a>d$ 的导数至少为一，端点由连续性处理。按 $r_i$ 加权求和，再用 $\sum_i c_i^2/q_i\ge(\sum_i c_i)^2=p^2$ 即得全体界。

若只保证报出时绝不出错，结论会改变。取满秩二态 $\rho$，$v$ 为跨越两能级的单位向量。令 $r=1/\langle v,\rho^{-1}v\rangle$，用 $r|v\rangle\langle v|$ 和余下的正矩阵分解 $\rho$。投影到 $\rho^{-1}v$ 方向不可能在另一支上报出，因为余矩阵消去该向量。但真启动有漏报，且第一分支会随等待转动。

## B6　标签很多时能否去掉短时损失

二值界随 $g\downarrow0$ 线性趋零。固定 $m\ge2$ 个标签也可以做到这一点。取 $x_i=(E_i-I/m)\Omega$，$b_i=(A_i-I/m)\Omega$，则两组平方范数之和各自至多 $w=1-1/m$。记 $p\ge1/m$。由 B3 节，
$$
 (p-1/m)^2\le w\sum_i\|Cx_i\|^2,\qquad
 T(t)^2\le\tfrac m4\sum_i\|C(U_{-t}-I)x_i\|^2 .
$$
第一个不等式使用中心化后各项内积之和，第二个对每支的平移差取自伴收缩再用 Cauchy 不等式。以 $w$ 归一化各支谱测度之和，沿用 B4 的补零和凹上界，得
$$
 T(t)\le\sqrt{m-1}\operatorname{sech}u\sin(gu),\qquad
 u=\min\left\{u_*,\operatorname{arcosh}\frac{m-1}{mp-1}\right\}
$$
（$g>0$）。可与式 B3 取小。这里未主张多值最优。

若不限制标签数和能带，不能指望任意精度下都有对 $m$ 一致的短时衰减。取 $0<r<1$，
$$
 \rho=\operatorname{diag}\left(r,\frac{1-r}{m-1},\ldots,\frac{1-r}{m-1}\right),
 \qquad \sigma_i=\sqrt\rho\,|v_i\rangle\langle v_i|\sqrt\rho ,
$$
其中 $v_i$ 是离散 Fourier 基。令哈密顿量为 $-\ln\rho/\beta$，在同一 Fourier 基读出。因各矩阵元模相同，每支权重均为 $1/m$，归一化后在首个能级的概率为 $r$。所以
$$
 p=\frac{(\sqrt r+\sqrt{(m-1)(1-r)})^2}{m},\qquad
 T(t)=2\sqrt{r(1-r)}
 \left|\sin\left(\tfrac g2\ln\frac{r(m-1)}{1-r}\right)\right|.
$$
固定任意小的正 $r$ 并令 $m\to\infty$，读对概率趋近 $1-r$。选 $g=\pi/\ln[r(m-1)/(1-r)]$，则 $g\to0$，但 $T$ 恒为 $2\sqrt{r(1-r)}$。整机和能隙随 $m$ 改变，不违反每个固定系统的连续性。

## B7　整机只接近平衡

现在 $\sigma=\sum_i\sigma_i$ 为一般正规态。用同一读法，误读率 $\epsilon=1-\sum_i\sigma_i(A_i)$，定义 $T_\sigma$ 如 B1。设 $\xi,\Omega$ 分别为 $\sigma,\omega$ 的标准正锥向量，$r=\|\xi-\Omega\|$。由 [Dereziński 与 Pillet 第 3 页定理 13](https://pillet.univ-tln.fr/data/pdf/Tomita-Takesaki_theory.pdf#page=3) 的首个不等式，$r^2\le\|\sigma-\omega\|$。有
$$
 T_\sigma(t)\le 2r+\sqrt{2K'(g)}(\sqrt\epsilon+r). \tag{B4}
$$
在 $\overline{\mathcal N\xi}$ 上按 B3 节构造 $\sigma_i$ 对应的 $E_i'$。这空间约化 $\mathcal N$，在正交补上把单位分给任一标签，得到整个空间中和为单位的对易代数效应。用同一组 $E_i'$ 和 $\Omega$ 形成热态分解 $\phi_i$。联合分布的任意判别效应由 $0\le B_i\le I$ 形成 $0\le\sum_i B_i E_i'\le I$。因此两组带标签态的半范数距离至多为两单位向量纯态的迹距离，进而至多为 $r$。

取失败效应 $F=I-\sum_i A_iE_i'$，则
$$
 \sqrt{1-p}=\|F^{1/2}\Omega\|\le\|F^{1/2}\xi\|+r=\sqrt\epsilon+r .
$$
用式 B3 和三角不等式即得式 B4。这里控制了失败概率的平方根，避免再损失一个平方根。

若 $\sigma$ 也忠实，还可用 $r^2\le D(\sigma\Vert\omega)$。按 [Araki 的相对熵定义及相对模算符](https://ems.press/content/serial-article-files/41836?nt=1)，$\Delta_{\omega,\sigma}^{1/2}\xi=\Omega$，$D=-\langle\xi,\ln\Delta_{\omega,\sigma}\xi\rangle$。对 $\xi$ 的谱概率用 Jensen 得 $\langle\xi,\Omega\rangle\ge e^{-D/2}$，故 $r^2\le2(1-e^{-D/2})\le D$。这里的相对熵比较整机与热态，未将一次查询的实际功耗等同于它。

## B8　从今天起和任意晚才开始

**重返 B66。** 设未来可用观测代数 $\mathcal M_s=\alpha_s(\mathcal M_0)$ 随 $s\ge0$ 递减，$\mathcal T=\bigcap_s\mathcal M_s$。对同一分解，$p_s$ 是允许在 $\mathcal M_s$ 内任选 POVM 的最优读对率。各代数中效应组的集合是弱星紧的，归一条件及正性在此拓扑下封闭。用 B66 的递减紧集论证，
$$
 \lim_{s\to\infty}p_s=p_{\mathcal T},\qquad
 \lim_{s\to\infty}\frac12\sum_i
 \|(\phi_i\circ\alpha_t-\phi_i)|_{\mathcal M_s}\|
 =\frac12\sum_i\|(\phi_i\circ\alpha_t-\phi_i)|_{\mathcal T}\| .
$$
$\mathcal T$ 在全时间群下不变，所以 $\omega|_{\mathcal T}$ 仍满足 KMS 条件，可在极限中用 $p_{\mathcal T}$ 代入本篇的界。一般的 $\mathcal M_s$ 只有单向包含，不能直接用这个理由。这里各 $\phi_i$ 从一开始就在全域上定义且总和为同一个全域热态。只给出某个 $\mathcal M_s$ 上的分解时，不保证有这种联合延拓。

还有更强的精确结论。若某一个 $s$ 有 $p_s=1$，最优测量由紧性取得。B2 给出的投影 $P_i\in\mathcal M_s$ 在整机动力学下固定，因此都属于 $\mathcal T$。反过来 $\mathcal T$ 内任一组固定正交投影分拆都给出一份无错可读的热态分解。可见决定这类读数的是 $\mathcal T$ 中的固定部分。只要某一刻能在允许区域无错取得这些标签，所有更晚时刻就都还能取得，标签所选的整机分支自身平稳。


## B9　带耦合的静态区热态

**重返 B23–B27、B34、B71。** 此前常以热场与单独准备的装置做乘积起步。现在将包括相互作用的整台装置置于 KMS 态。先处理低频位移本身发散的问题。

沿用前版 C1–C5、F12 的严格四维德西特静态区模型。取无量纲时间，$\hbar=1$，$\beta=2\pi$，自由场的 KMS 态为 $\omega_B$。第 $i$ 个装置方向有裸频率 $\varepsilon_i$，条件场能量为
$$
 H_B+\varphi(f_i)+F_i,\qquad
 \xi_i=K^{-3/2} f_i/\sqrt2,\qquad
 F_i=\tfrac12\int_0^\infty\rho_i(k) k^{-2}\,dk .
$$
此处 $K^2=-\Delta_{\mathbb H^3}-1$，$\rho_i$ 为 $f_i$ 对 $K$ 的谱密度，耦合已吸入紧支光滑实函数 $f_i$。由 B24，$\rho_i(k)=a(f_i) k^2+O(k^4)$，故 $F_i$ 有限，$\xi_i$ 却可能不是单粒子向量。不存在不同方向间的新跃迁。

令 $\chi_n=1_{[1/n,n]}(K)$。按 B26 把源与补偿同时截断，记 $D(z)$ 为物理场 Weyl 位移，
$$
 V_n=\sum_i |i\rangle\langle i|\otimes D(\chi_n\xi_i),\qquad
 \alpha_t^{(n)}=\operatorname{Ad}_{V_n^*}\circ
 \alpha_t^{\rm free}\circ\operatorname{Ad}_{V_n}.
$$
约定 $\operatorname{Ad}_U(X)=UXU^*$。自由演化包含装置裸频率。因能量配方后就是这一共轭，截断整机的忠实正规 KMS 态为
$$
 \omega_n(X)=\sum_i q_i\,\omega_B\!\left(D(\chi_n\xi_i)
 X_{ii}D(\chi_n\xi_i)^*\right),\qquad
 q_i=\frac{e^{-\beta\varepsilon_i}}{\sum_j e^{-\beta\varepsilon_j}} .
$$
自由乘积态的 KMS 条件可逐对装置矩阵单位用 $q_i/q_j$ 和自由场条带关系核对。上式中的共轭保持这个条件。能量表达式仅用来指定相对自由场的作用，不假定整个热场能量是有限实数。

## B10　低频截断后的极限仍为热平衡

物理场的双份热表示见前版 C13、F8，背景见 [Dereziński 的正则对易关系讲义](https://arxiv.org/abs/math-ph/0511030)。若 $\mathscr W$ 表示双份 Fock 空间中的 Weyl 位移，物理位移的向量为
$$
 M(z)=A z\oplus B\bar z,\qquad
 A=(1-e^{-\beta K})^{-1/2},\qquad B=(e^{\beta K}-1)^{-1/2}.
$$
在物理场代数上，$D(\chi_n\xi_i)$ 的共轭作用也由 $\mathscr W(v_{in})$ 实现，其中
$$
 v_{in}=A^{-1}\chi_n\xi_i\oplus0 .
$$
因为 $A^2-B^2=I$，$M(\chi_n\xi_i)$ 与 $v_{in}$ 对任一 $M(z)$ 的辛积相同。两种位移给所有物理 Weyl 生成元乘相同相位，故在正规闭包上也相同。

现在 $v_{in}$ 范数收敛到 $v_i$，且
$$
 \|v_i\|^2=\tfrac12\int_0^\infty
 (1-e^{-\beta k})\rho_i(k)k^{-3}\,dk\le\beta F_i .
$$
所以 $\mathscr W(v_{in})$ 连同伴随均强收敛。极限及其逆的共轭仍将物理场代数映入自身，由此得到正规自同构 $\delta_i$。这些双份酉只用于证明，不要求它们属于物理场代数。因作用在热表示向量上的酉及其伴随强收敛，$\omega_n$ 在预对偶范数下收敛到
$$
 \boxed{\omega_{\rm int}(X)=\sum_i q_i\,\omega_B(\delta_i(X_{ii})).} \tag{B5}
$$
每个 $q_i$ 为正且每个对角态忠实。正矩阵算符若对角块全零便为零，故极限态忠实正规。这里没有对装置与场的整体受控酉 $V_n$ 取强极限。

再核对实际动力学。由 B26 的有限时位移公式，截断位移为 $(e^{-itK}-I)\chi_n\xi_i$，附相位积分含 $\rho_i(k)\sin(kt)/(2k^3)$。在有界 $t$ 区间，低频处分别用 $|e^{-itk}-1|\le |t|k$ 和 $|\sin(kt)|\le |t|k$ 控制。前者的热范数平方被积项还含 $\coth(\beta k/2)$，连同 $\rho_i(k)/k^3$ 后仍局部可积。高频由源的光滑性控制。位移在热范数及相位在实数上均局部一致收敛。乘自由传播后酉及其伴随逐向量局部一致收敛，故 $\alpha_t^{(n)}(Y)$ 对每个固定 $Y$ 也如此。

对任意固定 $X,Y$，由此和预对偶范数收敛，KMS 解析函数的上下边值均在实时间紧集上一致收敛。条带内的模统一受 $\|X\|\|Y\|$ 控制。乘 $e^{-z^2}$ 后，两边界在整条实轴上一致 Cauchy。三线定理把它传到闭条带，在紧集上除回，所得有界解析函数满足真实演化的 KMS 边界条件。式 B5 因而给出了全耦合平衡态，包含 $a(f_i)>0$ 的情形。

## B11　热平衡下还能无错取得哪些旧记录

**重返 B71、B73。** 令 $i\sim j$ 当且仅当 $a(f_i-f_j)=0$，等价类为 $C$。按前版 F12 在每一类中写 $f_i=g_C+K^2 v_i^{\rm loc}$。用其中的局域受控位移
$$
 W=\sum_i |i\rangle\langle i|\otimes D(K^{1/2}v_i^{\rm loc}/\sqrt2)
$$
作共轭。$W$ 与 B10 节中证明正规性的双份位移用途不同。由 B71，对起始球含全部源且接收范围以光速扩大的调查，未来代数之交在该共轭后为各类完整装置矩阵的直和。每个同类矩阵单位的时间因子为 $e^{it(\varepsilon_i-\varepsilon_j)}$。所以令 $\mathcal H_{C,e}$ 为同一类内裸频率等于 $e$ 的子空间，交中固定部分恰为
$$
 \boxed{\mathcal T^\alpha=
 W^*\left[\left(\bigoplus_{C,e}\mathcal B(\mathcal H_{C,e})\right)\otimes I\right]W.} \tag{B6}
$$
由 B8 节，式 B5 的一份分解可以在某个这样的未来区域无错读出，当且仅当它来自式 B6 中的一个投影分拆。这个分类允许调查者使用整个相应的观测代数。若实际仪器权限更窄，仍保留必要性。

同类但频率不同的两态可以保留相位演化。它们不能给出全热态中一份既无错可读、又会因共同等待而演化的条件分支。结论没有排除平衡中的多时相关，也没有排除消耗非平衡资源后启动一次新变化。这里未处理带任意非对角跃迁的场、零温极限、引力反作用或真实宇宙何时进入全平衡。

## B12　把读错的部分分离出来

**重返本篇 B5 和本版 C5–C6。** 下面把有限矩阵的两侧加权法推广到无须密度矩阵的全域 KMS 态。只借用 C5–C6 的标量优化和有限系统下界。按 B1 记 $\epsilon=1-p$，标签数为 $m$，$g>0$。若 $p=0$，下文上界由 $T\le1$ 直接成立。

将 $A_i$ 和 B3 的 $E_i'$ 分别放大为正交投影分拆 $P_i,Q_i'$，前者在 $\mathcal K=\mathcal N\bar\otimes M_{m+1}(\mathbb C)$ 中，后者在 $\mathcal K'$ 中。具体地，原 GNS 空间另乘左右两个 $\mathbb C^{m+1}$，各从第零个方向开始，$\mathcal K$ 只用左侧矩阵。对任一组效应 $B_i$，以 $\sqrt{B_i}$ 组成等距列 $V$。用酉矩阵
$$
 \begin{pmatrix}0&V^*\\ V&I-VV^*\end{pmatrix}
$$
共轭坐标投影，把第零项并入第一项，压回第零方向即为 $B_i$。两组分别使用两侧的矩阵，系数相互对易。令 $x$ 为原向量 $\Omega$ 附上两个第零方向，放大后空间记为 $\mathcal H$。定义
$$
 y=\sum_iP_iQ_i'x,\qquad
 \|x-y\|^2=1-\sum_i\langle x,P_iQ_i'x\rangle=\epsilon .
$$
因为各 $P_iQ_i'$ 是正交投影，且同时压缩给出 $A_iE_i'$，上式成立。另有 $Q_i'y=P_i y$。

置 $x_1=x,x_2=y$。将 $\overline{\mathcal K'x_j}$ 与 $\overline{\mathcal K x_j}$ 上的投影分别记为 $e_j\in\mathcal K$ 与 $f_j\in\mathcal K'$。左侧 $e_1$ 正是左矩阵的第零个方向投影，因为 $\Omega$ 对 $\mathcal N'$ 循环。原系统由 $e_1\mathcal K e_1$ 表示，原分支在这个角上为 $\langle x,XQ_i'x\rangle$。由 $Q_i'y=P_i y$ 得 $Q_i'$ 保持 $\overline{\mathcal K y}$，故与 $f_2$ 对易。同理 $P_i$ 与 $e_2$ 对易。

## B13　在两个支撑之间比较模演化

构造四个空间的直和，把向量排为二乘二矩阵，第 $ij$ 项属于 $e_i f_j\mathcal H$。左矩阵代数的第 $ij$ 个块取 $e_i\mathcal K e_j$，按矩阵乘法作用于行指标。对易代数里有作用于列指标的矩阵，其从第 $j$ 列到第 $i$ 列的系数取 $f_i\mathcal K'f_j$。令
$$
 \Psi=\begin{pmatrix}x&0\\0&y\end{pmatrix}.
$$
左代数对 $\Psi$ 循环，因为 $e_i\mathcal K e_j x_j$ 在 $e_i f_j\mathcal H$ 稠密。右矩阵的轨道也稠密，因为 $f_j\mathcal K'f_i x_i$ 在同一空间稠密。所以 $\Psi$ 对左代数分离。用其 Tomita 算符 $S=\widetilde J\widetilde\Delta^{1/2}$，整体归一化不改变该算符。

若左、右投影 $P,Q'$ 满足 $P\Psi=Q'\Psi$，在稠密核心 $Z\Psi$ 上由 $S Z\Psi=Z^*\Psi$ 得 $S Q'=P S$ 和 $S P=Q' S$。用闭性把等式延拓到定义域，再取伴随得 $\widetilde\Delta$ 与两投影都交换。取同号行、列投影，可知每个块都约化 $\widetilde\Delta$。取第二行的 $P_i$ 与第二列的 $Q_i'$，其余行或列取零，因 B12 的支撑关系及 $P_i y=Q_i'y$，这也是这样的投影对。

令 $D$ 为 $\widetilde\Delta$ 在第 $12$ 块的限制。由 B3 所引模理论，$\widetilde\Delta^{iv}$ 的共轭保持左代数及其第一行所对应的角。它在该角所诱导的自同构由第 $11$ 块确定，因为该块上表示忠实。第 $11$ 块恰是原系统的 GNS 表示，其 Tomita 算符是 $S$ 在该块的限制。确实，$S$ 将左代数核心向量的 $ij$ 块交换到 $ji$ 块，压到第 $11$ 块仍是核心。因而在第 $12$ 块，$D^{-it/(\beta\hbar)}$ 实现原系统的物理时间平移，同时保持每个 $Q_i'$。

取第 $12$ 块的向量
$$
 a=f_2x,\qquad b=e_1 y,\qquad r=\|(I-f_2)x\|^2 .
$$
将左矩阵中从第二行到第一行的单个系数取为 $e_1e_2$，作用于 $\Psi$ 得 $b$。将右矩阵中从第一列到第二列的单个系数取为 $f_2f_1$，得到 $a$。用 $S$ 以及 $S^*=\widetilde J\widetilde\Delta^{-1/2}$，得下列两个第 $21$ 块向量，
$$
 \widetilde J\sqrt D\,b=e_2 x,\qquad
 \widetilde J D^{-1/2} a=f_1 y .
$$
第二式只用 $S^*Z'\Psi=Z'^*\Psi$ 对右代数成立，此式可直接在左代数核心上用对易性核对。这也检查了所需的定义域。于是
$$
 \|\sqrt D\,b-D^{-1/2}a\|^2\le\epsilon,\qquad
 \|a-b\|^2+r\le\epsilon . \tag{B7}
$$
前者使用 $e_2x-f_1y=e_2 f_1(x-y)$，后者由 $f_2 y=y$ 得左边等于 $\|e_1(x-y)\|^2$。

## B14　任意全域热态的多标签常数

原各分支按 $f_2$ 分拆时没有交叉项，因为它与 $Q_i'$ 以及原系统对易。由 $(I-f_2)x$ 贡献的总质量为 $r$，其平移差半范数之和至多为 $r$。对 $a=f_2x$ 部分，B13 允许用 $D^{it/(\beta\hbar)}a$ 表示演化后的分支向量，仍以原来的 $Q_i'$ 分支。故向量泛函差估计与 Cauchy 不等式给出
$$
 T(t)\le\sqrt{1-r}\,\|(D^{ig}-I)a\|+r
 \le\sqrt{\|(D^{ig}-I)a\|^2+r}.
$$
符号可取正，因为所用范数不变。

取 $\delta\in(0,1)$，按 $\delta,1-\delta$ 加权式 B7 的两个左边。在 $D$ 的谱值 $d=e^{2z}>0$ 上对 $b$ 配方，余下 $a$ 的平方系数为
$$
 \frac\delta d+1-\delta-\frac1{\delta d+1-\delta}
 =\frac{\delta(1-\delta)(d-1)^2}{d(\delta d+1-\delta)}.
$$
这一步可先在紧谱带上进行，再对非负积分取极限。以 $4\sin^2(gz)$ 除以上式，$z=0$ 处取极限。对正 $z$ 得 $4G_\delta(z)^2$，对负 $z$ 不超过 $4G_\delta(-z)^2$，其中
$$
 G_\delta(z)=\frac{|\sin(gz)|}{1-e^{-2z}}
 \sqrt{\frac1{1-\delta}+\frac{e^{-2z}}\delta}\qquad(z>0).
$$
取 $z=\pi/(2g)$ 即知 $4\sup G_\delta^2\ge1/(1-\delta)$，因此式 B7 加权后的余项 $(1-\delta)r$ 也足够。得到
$$
 T(t)\le 2\sqrt\epsilon\ \inf_{0<\delta<1}\sup_{z>0}G_\delta(z).
$$
这正是本版 C5 的上界。用 C6 的标量优化，若 $g\ge1$，任意忠实正规整机 KMS 态均满足
$$
 \boxed{T(t)\le\frac{2\sin(g z_g)}{1-e^{-z_g}}\sqrt\epsilon,\qquad
 g\cot(g z_g)=\frac1{e^{z_g}-1},\quad 0<z_g<\frac{\pi}{2g}.}
$$
这个系数在允许所有系统和任意有限标签数时最优，因为本版 C4–C6 的有限系统族已经能逼近。这里没有把有限系统的全部矩阵变分公式推广到任意代数，也没有要求只取二值。二值的完整曲线仍由 B4 给出。
