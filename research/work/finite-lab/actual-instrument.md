# B　换成真的测量仪器，还能读出多少变化

## B1　同一个答案可以有许多种测后操作

**重返 EQ61–EQ64、EQ74–EQ79。** 以前固定平方根测量，或限制移动读头的相互作用。现在允许读完就擦掉、交换、按结果反馈。新的要求是把实际仪器写进可操作的代数。先算热输入，B10 再换成实际输入。所有对数默认自然底，时间以 $\beta\hbar$ 为单位。

沿用 EQ61。全域代数 $\mathcal A$ 有忠实正规热态 $\omega$、热向量 $\Omega$ 和时间演化 $\alpha_s$。只在 $\alpha_s(M)\subseteq M$ 对 $s\ge0$ 成立的未来区域上要求 $\sum_j\phi_j=\omega|_M$。有限个标签的测量由有限或可数个 $V_k\in M$ 实现，$i(k)$ 为报告的答案，强算符意义下
$$
 A_i=\sum_{k:i(k)=i}V_k^*V_k,\qquad \sum_i A_i=I .
$$
这涵盖有内部 Kraus 表示的仪器。未把所有场代数上的正规操作都假定为这种形式。记
$$
 q(s)=\sum_i\phi_i(\alpha_s(A_i)),\quad \epsilon=1-q(0),\quad
 T(s)=\tfrac12\sum_i\|\phi_i\circ\alpha_s-\phi_i\| .
$$
$T$ 量的是保有原标签时分支能变化多少。能否在里面另存一份原标签仍需核算。

令 $\mu_k$ 是 $V_k\Omega$ 在全域热时间酉群 $e^{isL_0}$ 下的谱测度。把 $(k,x)$ 看作联合概率，质量为 $d\mu_k(x)$。取任意实数 $b_k$，置 $Y=x+b_k$，$D_b(s)=\mathbb E(1-\cos(sY))$。则
$$
 \sqrt{1-q(s)}\le\sqrt\epsilon+\sqrt{2D_b(s)} .
$$
确实，错读率是所有 $i(k)\ne j$ 的 $\alpha_s(V_k)\xi_j$ 的平方范数之和，$\xi_j$ 分别表示 $\phi_j$。给每个向量乘 $e^{isb_k}$ 保持这个和。用三角不等式，再把差向量中原来答对的指标也加回来，差的平方和就成了
$$
 \sum_k\|(e^{isb_k}\alpha_s(V_k)-V_k)\Omega\|^2=2D_b(s).
$$
利用了各差都属于 $M$。可以逐个平移频率原点，原因就在每条路径的整体相位不影响判卷。

## B2　从错读概率控制读数的高频尾部

令 $\nu_A$ 为 $A_i\Omega$ 各谱按绝对频率折叠后的和，$L(s)=\int(1-\cos sx)d\nu_A(x)$。对各 $i,j$ 将 $\alpha_s(A_i)\xi_j$ 与 $\delta_{ij}\xi_j$ 比较。因 $\sum_i A_i^2\le I$，差的平方和至多 $2(1-q(s))$。同做一次 $s=0$，再用三角不等式得
$$
 \sqrt{L(s)}\le\sqrt\epsilon+\sqrt{1-q(s)}
 \le 2\sqrt\epsilon+\sqrt{2D_b(s)} .
$$
给定 $W\ge1$，把 $s=u/W$ 代入，在概率 $e^{-u}du$ 的正半轴上取二范数。余弦差的平均核恰是 $K_W(y)=y^2/(W^2+y^2)$，它在 $|y|>W$ 时至少为 $1/2$。因此
$$
 \sqrt{\nu_A((W,\infty))/2}\le 2\sqrt\epsilon+\sqrt{2\mathbb E K_W(Y)} .
$$
若 $\mathbb E e^{-Y}\le1$，令 $C=\mathbb E Y$，它非负且容许正无穷，负部可积。写 $\kappa=1+\sqrt2$，有
$$
 \boxed{\sqrt{\nu_A((W,\infty))/2}
 \le 2\sqrt\epsilon+\sqrt{2\kappa C/W}.}
$$
证明取 $g(y)=e^{-y}+y-1$。在正轴上积分 $1-e^{-t}\ge t/(1+t)$，在负轴用指数二次下界，得 $g(y)\ge y^2/[2(1+|y|)]$。再用 $2W(1+|y|)/(W^2+y^2)\le\kappa$，便有 $\mathbb E K_W(Y)\le\kappa\mathbb E g(Y)/W\le\kappa C/W$。若只知道实际路径的绝对频率一阶矩 $m$，取 $b_k=0$ 用 $K_W(x)\le |x|/(2W)$，根号内第二项可直接用 $m/W$。

## B3　每条路径的净增能为什么要校正

**重返 L18、EQ74。** 去掉自伴和保持单位算符的要求。设 $p_k=\omega(V_k^*V_k)$，$r_k=\omega(V_kV_k^*)$，删去零算符。由热态的 Tomita 关系 $\Delta_\omega=e^{-L_0}$ 及 $\|\Delta_\omega^{1/2}V_k\Omega\|=\|V_k^*\Omega\|$，
$$
 \int e^{-x}d\mu_k(x)=r_k .
$$
取 $b_k=\ln(r_k/p_k)$，每条路径都有 $\mathbb E(e^{-Y}\mid k)=1$。于是
$$
 C_K=\sum_k p_k\,\mathbb E(Y\mid k)\ge0
$$
可直接用在 B2。它在所有满足 $\mathbb E e^{-x-b'_k}\le1$ 的逐路径平移中使均值最小。因为 $\sum_k p_k e^{-(b'_k-b_k)}\le1$，Jensen 不等式给出 $\sum_k p_k(b'_k-b_k)\ge0$。这个最小值针对给定表示，改变路径基底需要重算。

若路径熵 $H(p)<\infty$，令 $W_F=\mathbb E x$。负部有界，因为每条路径的 $\int x_-d\mu_k\le p_k\ln(1+r_k/p_k)$，而 $r_k\le1$。若 $W_F$ 有限，则
$$
 0\le C_K=W_F+\sum_k p_k\ln(r_k/p_k)\le W_F+H(p).
$$
其中 $b_k$ 的正部由 $-\ln p_k$ 控制，由 $\mathbb E(Y\mid k)\ge0$ 知负部也可积。若 $W_F=+\infty$，只保留上界与前面的非负分项定义，避免无穷相减。若 $\sum_k V_kV_k^*\le I$，直接用 $b_k=0$ 即得 $C=W_F$。有限维下 $\gamma$ 为热密度矩阵，$W_F=\beta\operatorname{tr}H_F(\sum_k V_k\gamma V_k^*-\gamma)$。对无界场沿用频率转移，省去两个无限总能量的相减。

## B4　混态装置只需计入熵的变化

接一台起初独立的有限维装置，允许维数随精度变大。初态 $\sigma$ 的本征值为 $\lambda_a$，用任意酉 $U\in M\bar\otimes B(\mathcal H_D)$ 作用，读正交指针 $P_i$。令 $\rho'$ 为酉后尚未读指针的联合态，$\tau=\sum_i P_i\rho'_D P_i$。在每个指针块内对角化 $\tau$，所得概率记为 $t_b$，对应读数 $i(b)$。取
$$
 V_{ba}=\sqrt{\lambda_a}\langle b|U|a\rangle,\qquad
 Y=x+\ln\lambda_a-\ln t_b .
$$
只在有概率的路径上取对数。写 $U_{ba}=\langle b|U|a\rangle$，由 B3 和酉矩阵的行归一式
$$
 \mathbb E e^{-Y}
 =\sum_{b:t_b>0}t_b\sum_{a:\lambda_a>0}\omega(U_{ba}U_{ba}^*)\le1.
$$
这里零概率的矩阵元因热态忠实而为零。对 $Y$ 求平均就得到可代入 B2 的
$$
 C_D=W_F+S(\tau)-S(\sigma)\ge C_K.
$$
任意多的初始混合熵不会被当作全新的空白记忆。若装置维数为 $m$，则 $C_D\le W_F+\ln m$。装置无须与热场等温，测量也无须只做一次简单的耦合。把复位和条件反馈都收入同一个 $U$ 时，要把保留的答案和丢掉的环境一并计入。

## B5　这笔费用等于一次相对熵

**重返 EQ53、EQ59。** 这里改用操作后的全域联合态。以非负约定写 Araki 相对熵，有
$$
 C_D=D(\rho'\Vert\omega\otimes\tau).
$$
有限维时展开对数即可。场可以无限维。相对模算符的定义见 [Jakšić 与 Pillet 的第一节](https://pillet.univ-tln.fr/data/pdf/Entropy_production.pdf)，本文的 $D$ 是该文 $\mathrm{Ent}$ 的相反数。

令 $\xi$ 表示输入态，$\eta$ 表示比较态，$p_\xi$ 为输入态支撑。相对 Tomita 算符在循环子空间的核上把 $X\xi$ 送至 $p_\xi X^*\eta$，正交补上取零。将 $\xi$ 换成 $U\xi$，由 $p_{U\xi}=Up_\xi U^*$ 得到 $S_{\eta|U\xi}=U S_{\eta|\xi}$，故相对模算符 $\Delta=S^*S$ 不变。相对熵是 $-\ln\Delta$ 在 $U\xi$ 上的谱均值。

取 $\xi=\Omega\otimes\sqrt\sigma$，$\eta=\Omega\otimes\sqrt\tau$，装置用矩阵的 Hilbert–Schmidt 空间表示。对矩阵单位 $|b\rangle\langle a|$ 用上一定义，装置相对模算符为左乘 $\tau$、右乘支撑逆 $\sigma^{-1}$。联合算符在每个分量上是 $\Delta_\omega t_b/\lambda_a$。于是 $-\ln\Delta$ 在 $U\xi$ 上的谱恰好给出 B4 的 $Y$。零输入列无权重，零输出行也无权重。证明没有要求 $U$ 可微或场哈密顿量有界。

## B6　只看总能量时还需知道装置的初始资源

若指针与装置哈密顿量 $H_D$ 对易，去掉指针块间相干不改变装置平均能量。取同温热态 $\gamma_D$，展开装置相对熵，得
$$
 C_D=W_F+\beta\Delta E_D+D(\sigma\Vert\gamma_D)-D(\tau\Vert\gamma_D).
$$
因此只要场和装置的合计净增能与初始装置相对熵都有统一上界，就能使用 B2。若首尾相互作用能相同、整机封闭守恒且没有漏记开关或电池，前两项之和为零，全部预算来自初态。指针若会改变装置平均能量，式中 $\Delta E_D$ 须计至去相干之后。把净增能解释成外界做功还须另验能量收支。

## B7　一般仪器维持固定信号的最低费用

**重返 EQ65–EQ69、EQ76。** 固定 $s_0>0$、$0<d<1$，要求 $T(s_0)\ge d$、$\epsilon\le e$。对 $C=C_K$ 或 $C_D$ 分别在 B1 或 B4 的实现类上取下确界，均有
$$
 \boxed{\inf\ln(1+C)=\Theta_{s_0,d}(e^{-1/2})\quad(e\downarrow0).}
$$
取 $e\le d^2/2048$，$W=\max(1,1024\kappa C/d^2)$。B2 给 $\nu_A((W,\infty))\le16e+8\kappa C/W\le d^2/64$。EQ62 给 $L(s_0)\ge d^2/8$，代入 EQ64 的 G3 式得
$$
 \log_2 W\ge\frac{3d^2\tanh(1/2)}{160\sqrt{2e}}-1-\frac{s_0^2}5 .
$$
反向直接引用 EQ66–EQ69 的占据投影及固定份数乘积。用纯空白寄存器和受各投影控制的循环移位写下标签，就实现投影测量。此时 $C_K=W_F$，$C_D\le W_F+\ln m$，$m$ 为固定答案数。EQ76 已给出所需上界。上界的场随精度使用更短尺度，未在固定材料中实现。

## B8　读完还能复查，场的平均净增能也可以恰好为零

**重返 EQ68、EQ76。** 增加偶尔才动用的热自旋和大批纯空白。取 B7 上界的投影仪器，记其场增能为 $w>0$。在原场和未来区域中同时添入 $N$ 个独立热二能级，能隙按 $\beta$ 计为一，每个平均无量纲能量为 $a=1/(1+\exp(1))$。标签分解张量上它们的初始热态，读数仍只看原投影。误差与 $T(s)$ 均不变，后者由张量上归一态保持泛函范数得到。

另取独立开关，以概率 $r=w/(Na)$ 把这批自旋与纯空白整批交换，否则不动。让 $N$ 足够大使 $r\to0$。交换由随机开关控制的酉实现，开关也计入装置。场的总平均转移精确为 $w-rNa=0$。原投影读后立刻再读总得同一个答案。局域非选择场态的半范数扰动由 EQ68 和三角不等式至多为 $\sqrt{2\epsilon}+r$，也趋于零。这里没有要求全域扰动小。

若空白、开关和标签寄存器都用简并能级，合计平均净增能仍为零。装置却接收了至少 $rN h(a)=w h(a)/a$ 的熵，$h$ 为二元熵。保留开关可直接按条件熵计算这项。因而连即时复读、局域扰动小和平均净增能为零放在一起，也无法替代 B6 的初始资源条件。这个例子允许外控的酉和巨大的单次能量交换，未做到逐次能量守恒。

## B9　只报成功的那几次，费用可以摊薄多少

新增一个可查的条件。保留路径集合 $J$ 满足 $\sum_{k\in J}V_k^*V_k=rI$，$0<r\le1$。这保证对所有输入都以同一概率接受。用 $V_k/\sqrt r$ 定义条件仪器，B3 的 $r_k/p_k$ 不变，故
$$
 r C_{K,\mathrm{acc}}=\sum_{k\in J}p_k\,\mathbb E(Y\mid k)\le C_K\le C_D .
$$
最后一步只用于 B4 的实现，成功旗必须保留在指针块中。要求成功时满足 B7 的精度和信号，则每轮总费用至少为该下界所需费用的 $r$ 倍。反向可用一枚初始混合的独立开关，以概率 $r$ 执行 B7 的投影仪器，失败时保留空白。开关前后的熵相消，$W_F$ 和装置熵增都乘 $r$。即使 $r$ 随精度下降，$\inf\ln(1+C/r)$ 仍是 B7 的阶。只知道某一个输入上的成功概率不能推出上面的归一化，偏选某些状态会改变被比较的分支。

## B10　用实际输入和实际输出检验无界场

**重返 EQ60、EQ79。** 现在给出全域正规实际态 $\rho$，局部只需 $\zeta=\tfrac12\|(\rho-\omega)|_M\|$ 小，分解满足 $\sum_j\phi_j=\rho|_M$。仍取 B4 的独立装置，改在实际输入上计算读错 $\epsilon$、联合输出 $\rho'=U(\rho\otimes\sigma)U^*$ 及去相干装置态 $\tau$。置
$$
 C_{\rm in}=D(\rho\Vert\omega),\qquad
 C_{\rm out}=D(\rho'\Vert\omega\otimes\tau).
$$
则在全域热参考上计算的同一个读数谱满足
$$
 \boxed{\sqrt{\nu_A((W,\infty))/2}
 \le 2(\sqrt\epsilon+\sqrt{2\zeta})
 +\sqrt{2\kappa/W}\,(\sqrt{C_{\rm in}}+\sqrt{C_{\rm out}}).}
$$
因此即使全域输入相对熵没有趋零，只要两项预算有界，$\epsilon,\zeta\to0$，EQ60 与 EQ64 就给出每个有界正向等待区间内实际 $T$ 一致趋零。有限维有 $C_{\rm out}=C_{\rm in}+\beta\Delta E_F+S(\tau)-S(\sigma)$，能量和熵都按实际试验统计。仅凭局域态接近热态，不能自动断定这些全域预算有限。

证明先取忠实的装置比较态 $\tau$，只要求它与指针投影对易。设 $\xi$ 表示 $\rho$，$R_s=\Delta_{\omega|\rho}^{-is}$ 作用于 $\overline{\mathcal A\xi}$，在此实现 $R_s X R_s^*=\alpha_s(X)$。这个实现可由 [Dereziński 与 Pillet 的定理 6、8](https://pillet.univ-tln.fr/data/pdf/Tomita-Takesaki_theory.pdf) 验证。取 $p$ 为 $\rho$ 的支撑，在 $\operatorname{diag}(I,p)$ 切出的二阶矩阵角代数上用忠实对角态 $(\omega,\rho)/2$。其 Tomita 算符将矩阵条目 $(i,j)$ 送到 $(j,i)$，故模算符按四个条目分块。左上块为 $\Delta_\omega$，右上块由 B5 的定义正是 $\Delta_{\omega|\rho}$ 在循环子空间上的限制。左上角的元素同时左乘第一行两块，模共轭后仍为同一元素在两块上左乘。左上块的热时间实现便给出右上块的公式。

在初态 $\sigma$ 和比较态 $\tau$ 各自的本征基中置 $b_{ba}=\ln\lambda_a-\ln t_b$。用 B1 的错读差向量证明到合并各分支为止，此时得到
$$
 \sqrt{1-q_\rho(s)}
 \le\sqrt\epsilon+
 \left(\sum_{ba}\|(e^{isb_{ba}}\alpha_s(V_{ba})-V_{ba})\xi\|^2\right)^{1/2}.
$$
在每个差中插入 $e^{isb_{ba}}\alpha_s(V_{ba})R_s\xi$。第一段合并为 $\delta_{\rm in}(s)=\|(R_s-I)\xi\|$，用到了 $\sum V_{ba}^*V_{ba}=I$。第二段用 $R_s V_{ba}=\alpha_s(V_{ba})R_s$ 及 B5 的矩阵单位公式，合并为
$$
 \delta_{\rm out}(s)=
 \|(\Delta_{\omega\otimes\tau|\rho'}^{-is}-I)U(\xi\otimes\sqrt\sigma)\| .
$$
这里相对模算符用所写的输出向量表示。对两段分别将 $-\ln\Delta$ 在相应向量上的谱记为 $Y$。由相对 Tomita 定义，$\mathbb E e^{-Y}=\|p_{\rm state}\eta\|^2\le1$，$\eta$ 为比较向量。两段各自的 $\mathbb E Y$ 就是对应相对熵，故 B2 平均后 $\delta$ 的二范数各至多为 $\sqrt{2\kappa C/W}$。

最后按 EQ60 将实际局部分解搬到热分解。初读和等待后错读的平方根分别至多增加 $\sqrt{2\zeta}$，因为两次都是同一搬运后使用正效应。套用 B2 第一式并平均，得到所示结果。若去相干输出态不忠实，先用 $(1-h)\tau+hI/m$ 作为比较态，$h\downarrow0$。输出相对熵的变化为 $D(\tau\Vert(1-h)\tau+hI/m)$，由 B5 逐行的对数项得到，至多 $-\ln(1-h)$。

还有一种完全内置的用法。把仪器一并看成原系统的一部分，允许初始相关，要求 $U,P_i\in M$，$\alpha_s(P_i)=P_i$，读数为 $U^*P_i U$。此时取 $C_{\rm out}=D(U\rho U^*\Vert\omega)$。错读差只需估计 $\|(\alpha_s(U)-U)\xi\|$，因为所有错答投影之和至多为单位。插入 $\alpha_s(U)R_s\xi$ 就得同一结论。若指针本身在等待中运行，仍需单独核算它的演化。
