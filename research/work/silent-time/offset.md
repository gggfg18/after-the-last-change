# V　把一组实验错开半步，能排除多小的系统？

沿用 [M1–M4](duration.md) 的有限期限和符号，按 $T_0$ 选时间单位，下文 $T_0=1$，$R$ 是无量纲期限，$U_s=e^{-isH}$。假设 $q_0(P,1)=1$，$\mathcal D_R(1)\le\epsilon$。比较对象始终是同一策略删去所有等待。式 (M1)–(M3) 数总维数 $d$，式 (M4)–(M8) 用一个不走时的辅助比特数初态实际占据的不同能级数 $b$。本篇改变复测步长和起始年龄。式 (M9) 的模型给出对照上界，以下均为必要条件。

写 $Y=\sqrt\rho,\ X_a=U_aY,\ X=X_1$。内积与向量范数都取希尔伯特–施密特空间上的值，算符作用于这种向量时表示左乘。记 $B_h=P U_h P+(I-P)U_h(I-P),\ C_h=U_h-B_h$，省略下标表示 $h=1$。允许任意实间隔。V1 的第一条不需辅助比特，第二条及 V2–V3 需要 M3 的受控反射实验。

## V1　改变复测步长与能谱跨度

取 $0<h\le1$，$s=1-h$，$L=1+\lfloor(R-1)/h\rfloor$，$q=1-q_0(P,s)$。令
$$
 f(q,c)=\left(\sqrt q\,c-\sqrt{(1-q)(1-c^2)}\right)_+^2,\quad 0\le c\le1.
$$
则
$$
 d\ge L f(q,\sqrt{1-\epsilon}),\qquad
 b\ge L f(q,(1-2\epsilon)_+).
\tag{V1}
$$

**为什么是这个 $q$。** 令 $Z(t)=U_t^\dagger(2P-I)U_t$。由式 (A1)，$q_0(P,s)=\|(Z(s)-Z(0))Y\|^2/4$。完美翻转使 $Z(1)Y=-Z(0)Y$，由平行四边形恒等式，
$$
 \|C_h^\dagger X\|^2=q_s(P,h)=1-q_0(P,s).
$$
首个等号可由 $P$ 的两块直接展开，等价于从时刻 1 反看这次复测。

若 $q=0$ 无需证明。否则置 $Y'=C_h^\dagger X/\sqrt q,\ V=C_h Y'$，则 $\|Y'\|=1,\ \|V\|\le1,\ \langle X,V\rangle=\sqrt q$。对任一收缩 $D$，若 $\|DX\|\ge c$，就有 $\|DV\|^2\ge f(q,c)$。确实，把内积分成经 $D$ 和经 $(I-D^\dagger D)^{1/2}$ 的两项，得到
$$
 \sqrt q\le xy+\sqrt{(1-x^2)(1-y^2)},\qquad x=\|DX\|,\ y=\|DV\|.
$$
右边是两反余弦角之差的余弦，解出 $y$ 即得。

令 $D=B_h^j$，$0\le j<L$，由 M2 复测给 $c=\sqrt{1-\epsilon}$。用 (M1) 和 $Y'Y'^\dagger\le I$ 得 $\sum_j\|B_h^j V\|^2\le d$。另令 $\Pi$ 投影到所有实时间的 $X_a$ 张成的闭空间，它在纯点谱上秩为 $b$。若 $b$ 无穷则下界自动成立。令 $D=\Pi B_h^j$，按 (M4) 改用步长 $h$，得 $c=(1-2\epsilon)_+$。如 (M5)，$\sum_j |B_h^j V\rangle\langle B_h^j V|\le I$，投影求迹即得第二式。

若整个能谱跨度至多 $W$，且 $Ws\le\pi$，把谱弧两端点连线的中点对应的标量从 $U_s$ 中减去，剩余算子范数至多 $\sin(Ws/2)$。交换子只由两个非对角块组成，故 $q\ge\cos^2(Ws/2)$。式 (V1) 可直接代入这个下界。固定 $W$，第一条给出的 $R-1$ 前系数在 $\epsilon\downarrow0$ 时趋于 $\cos^2(Ws/2)/(1-s)$，对充分小的固定 $s>0$ 严格大于 1。这只是界本身的极限。固定 $W$ 与 $R>2$ 时，由 [A6](disappear.md) 的有限段积分，误差不能实际趋零。这里限制的是全部能量跨度，不能用初始平均能量替换。

## V2　半步错开后，远处内积的平方总和也很小

设 $0\le\epsilon<1/2$，$N=\lfloor R\rfloor$ 如 M1，另取 $n=\lfloor R-1/2\rfloor\ge1$，使第二列实验也不越过期限。对任意起始年龄 $a\ge1$ 和整数步数 $j\ge0$，若 $a+j\le R$，从年龄 $a$ 使用 (M4) 的辅助比特实验，有
$$
 \Re\langle X_{a+j},B^j X_a\rangle\ge 1-2\epsilon,\qquad
 \|B^j X_a-X_{a+j}\|\le2\sqrt\epsilon,\qquad
 \|(B^\dagger)^j X_{a+j}\|\ge 1-2\epsilon.
\tag{V2}
$$
后两条由收缩性和柯西不等式得到。反向的算符只用于证明。

记 $v_j=B^j X,\ u_j=U_{1/2}v_j$，$0\le j<n$。两组都是数学上构造的向量，不要求相干控制不同的起始时刻。由 (M5)，两组各自满足 $\sum_j|\langle v_j,z\rangle|^2\le\|z\|^2$ 及相同的 $u$ 版。令 $M_{jk}=\langle v_j,u_k\rangle$，$g(t)=\operatorname{tr}(\rho U_t)$。则
$$
 \sum_{j<k}|M_{jk}|^2+\sum_{j\ge k+2}|M_{jk}|^2\le32 n\epsilon,
 \qquad
 |M_{jk}-g(k+1/2-j)|\le4\sqrt\epsilon .
\tag{V3}
$$

逐项界直接用 (V2) 两次。求和时逐项放大会损失一个 $n$。固定列 $k$，将 $u_k$ 换为 $X_{3/2+k}$，整列的二范数误差至多 $2\sqrt\epsilon$。记 $z=X_{3/2+k}$。由 $X=CY$ 和 (M1)，
$$
 \sum_{j<k}|\langle v_j,z\rangle|^2
 \le\sum_{j<k}\|C^\dagger(B^\dagger)^jz\|^2
 =1-\|(B^\dagger)^k z\|^2\le4\epsilon .
$$
末步在 (V2) 取 $a=3/2$。加回误差，每列平方和至多 $16\epsilon$。对另一侧固定行 $j\ge2$，先将 $U_{-1/2}v_j$ 换为 $X_{3/2+j-1}$，同样从 $3/2$ 开始，改用 $j-1$ 步，控制所有 $k<j-1$。每行也至多 $16\epsilon$。这就证明了式 (V3)。

## V3　显式有限界与半步极限

对任意整数 $2\le l\le 2R-1$，令
$$
 c_l=\min\left(1,\frac{l+(l-1)(l-2)\sqrt\epsilon}{2(l-1)}\right).
$$
则
$$
 \boxed{\displaystyle
 b\ \ge\ \frac{2n(1-2\epsilon)^4}
 {1+32\epsilon+2(c_l+4\sqrt\epsilon)^2}.}
\tag{V4}
$$

由 (A6) 的证明，$|g(t)|\le\sqrt\epsilon$ 对 $1\le t\le R-1$ 成立，因该年龄仍可完成一步复测。取 $Y,U_{1/2}Y,\ldots,U_{(l-1)/2}Y$ 的格拉姆矩阵，按等比相位加权，使各相邻交叉项都为 $-|g(1/2)|$。非负性给 $0\le l-2(l-1)|g(1/2)|+(l-1)(l-2)\sqrt\epsilon$，故 $|g(1/2)|\le c_l$。

令 $F=\sum_j|v_j\rangle\langle v_j|$，$F'$ 为 $u$ 版。两者都是迹至多 $n$ 的正收缩。由式 (V3)，$\operatorname{tr}(FF')\le n[32\epsilon+2(c_l+4\sqrt\epsilon)^2]$。由 (V2)，$\operatorname{tr}[\Pi(F+F')]\ge2n(1-2\epsilon)^2$，因为 $U_{1/2}$ 保持自由轨道空间。将此式平方，上界取 $b\operatorname{tr}[(F+F')^2]$，得到 (V4)。

当 $R\to\infty$ 且 $\epsilon\to0$，选 $l\to\infty$ 且 $l\sqrt\epsilon\to0$，式 (V4) 给 $\liminf b/R\ge4/3$。两个极限无需规定相对速度。**固定非零误差**时应用有限式，不能直接套用极限常数。

**半步下更强的极限。** 把 $v_0,u_0,v_1,u_1,\ldots$ 交错排成列算子 $A$。记 $G=A^\dagger A,\ G_b=A^\dagger\Pi A$，$T$ 为对角 1、上邻对角 $g(1/2)$、下邻对角取共轭的三对角矩阵。则
$$
 \|G_b-T\|_{\rm F}\le16\sqrt{n\epsilon}.
$$
事实上两组各自的格拉姆矩阵是正收缩，按 (M2) 与单位阵之差的平方范数各至多 $n\epsilon$。交叉块按 (V3) 的远处及至多 $2n$ 个近邻，误差平方各块至多 $64n\epsilon$，故 $\|G-T\|_{\rm F}^2\le130n\epsilon$。又 $0\le G-G_b\le2I$，由 (V2) 其迹至多 $8n\epsilon$，故范数至多 $4\sqrt{n\epsilon}$。相加即可。

去掉相位再用正弦基，$T$ 的本征值为 $1+2|g(1/2)|\cos(j\pi/(2n+1))$，$1\le j\le2n$。取 $0<\eta<1/2$。若有绝对值小于 $\eta$ 的本征值，则 $|g(1/2)|>1/4$，这些角度落在后半区间，余弦取值宽至多 $4\eta$。角距 $\delta$ 对应的余弦差至少 $1-\cos\delta\ge2\delta^2/\pi^2$，故至多 $1+(2n+1)\sqrt{2\eta}$ 个。其余方向中，落在 $G_b$ 零空间的子空间维数至少为该组方向数减 $b$，每个单位正交方向至少贡献 $\eta^2$ 的误差平方。因此
$$
 b\ge 2n-1-(2n+1)\sqrt{2\eta}-256n\epsilon/\eta^2 .
\tag{V5}
$$
在同一联合极限下，先固定 $\eta$ 再令其趋零，得 $\liminf b/R\ge2$。式 (V4) 在某些有限误差下比式 (V5) 更有用。两式只用两组错开的时刻，不声称半步用尽了所有实时间的限制。

[数值核验](offset.py)直接计算复测、反向传播、两组内积、有限格拉姆矩阵及秩界。
