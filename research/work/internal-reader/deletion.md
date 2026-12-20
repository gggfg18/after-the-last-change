# F　删去任意一眼都不影响概率，能保证整段历史可相加吗？

**不能。** 有一个能量非负的闭量子系统，初态就是真空。任何时刻去看，指针正负各半。对任意有限的时刻列表，逐次投影给出的全部答案概率，恰好等于一盏以固定速率随机翻转的经典灯。任意删去哪几次读取，保留下来的联合分布都不变。然而仅用四次读取，就有两条互斥历史的振幅平方不能相加。

这回答 [D1–D4](history.md) 中第三种条件是否足够的问题。D4 要求任意一组互斥历史能相加。这里只要求在某几个时刻不区分答案时能相加，保留其他时刻的答案不变。要付出的物理代价也可以算清楚。真空的能量为零，但理想地读取一次这个指针后，平均能量无穷大。F5–F6 说明其中哪些代价可以脱离具体模型证明。

## F1　用非负能谱构造一个固定二值指针

取 $\hbar=1$，$\gamma>0$。单粒子空间取 $L^2([0,\infty),d\omega)$，单粒子能量为乘法算符 $\omega$。取费米福克空间，即把真空及各粒子数的反对称张量空间取直和。总能量 $H$ 在每个粒子数扇区乘以所有粒子能量之和，故自伴、非负，真空 $\Omega$ 为基态。

记产生算符为 $a^\dagger(u)$、消灭算符为 $a(u)$，$C(u)=a^\dagger(u)+a(u)$。这些算符有界。内积对第二个变量线性，记 $\{A,B\}=AB+BA$。由正则反对易关系及 $a(u)\Omega=0$，

$$
 C(u)^*=C(u),\qquad \{C(u),C(v)\}=2\operatorname{Re}\langle u,v\rangle I,\qquad
 \langle\Omega,C(u)C(v)\Omega\rangle=\langle u,v\rangle .
$$

相关算符与真空表示见 [Dereziński 的讲义](https://arxiv.org/abs/math-ph/0511030)。关于多时测量是否相容于经典概率的相关研究，见 [Lonigro 与 Chruściński](https://doi.org/10.3389/frqst.2022.1090022)。下面直接证明本例所需的性质。

取单位向量 $f$ 及其自由演化

$$
 f(\omega)=\sqrt{\frac{2\gamma}{\pi(\omega^2+\gamma^2)}},
 \qquad f_t(\omega)=e^{i\omega t}f(\omega).
$$

为使指针保持费米子奇偶性，另加一个与上述空间正交、能量为零的单粒子模式 $e$，仍取全真空。定义

$$
 Z_t=i C(e)C(f_t)=e^{itH}Z_0 e^{-itH},\qquad
 P_{a,t}=(I+a Z_t)/2,\quad a=\pm1 .
$$

$Z_t$ 是由同一个固定指针演化而来的自伴幺正元。两个 $Z$ 相乘时，两个 $C(e)$ 反对易移到一起，恰好消掉 $i^2$ 的负号，得到 $Z_sZ_t=C(f_s)C(f_t)$。奇数个 $Z$ 的真空均值为零，因为剩下单个辅助模式算符。取柯西密度的余弦变换即得

$$
 \{Z_s,Z_t\}=2c(t-s)I,\qquad
 c(h)=\int_0^\infty \cos(\omega h)|f(\omega)|^2\,d\omega
 =e^{-\gamma|h|}.
\tag{F1}
$$

最后一式也可将积分偶延拓，在 $h>0$ 对 $e^{i\omega h}/(\omega^2+\gamma^2)$ 于上半平面取留数，再用偶性。若不另加奇偶性约束，可直接用 $Z_t=C(f_t)$，让单粒子空间维持原样，全部投影概率和以下交叉项都相同。

## F2　允许随意删去时刻的精确概率

对任意 $s<t$，由 (F1) 左右夹上 $P_{a,s}$ 得

$$
 P_{a,s}Z_tP_{a,s}=a c(t-s)P_{a,s},\qquad
 P_{a,s}P_{b,t}P_{a,s}
 =\frac{1+ab c(t-s)}2 P_{a,s}.
\tag{F2}
$$

因此按 [D1](history.md) 的分支模平方规则，从最后一次投影向前逐次化简，任意 $m$ 次的联合概率是

$$
 \Pr(a_0,\ldots,a_{m-1})
 =\frac12\prod_{j=1}^{m-1}
 \frac{1+a_{j-1}a_j e^{-\gamma(t_j-t_{j-1})}}{2}.
\tag{F3}
$$

这是每个方向跳率为 $\gamma/2$ 的平稳对称二态连续时间马尔可夫链。对中间标签求和，两个相邻因子合并，因为 $c(s)c(t)=c(s+t)$ 对非负 $s,t$ 成立。两端同样可以删去。由此得到任意删时刻的相容性。两眼相隔 $t>0$ 时不同的概率为 $(1-e^{-\gamma t})/2>0$。单时分布仍不动。

## F3　第四眼第一次露出差别

取等间距 $h>0$，简写 $Z_j=Z_{jh}$、$P_{a,j}=P_{a,jh}$（右边表示物理时刻），令 $r=e^{-\gamma h}$、$W_j=Z_j-rZ_{j-1}$。由 (F1)，$W_j$ 与每个较早的 $Z_i$ 反对易。因此

$$
 P_{a,i}W_j=W_jP_{-a,i}\quad(i<j),\qquad
 P_{-a,j-1}P_{b,j}P_{a,j-1}=\tfrac b2 W_jP_{a,j-1}.
\tag{F4}
$$

取四个时刻 $0,h,2h,3h$。两条历史为 $(+,+,+,+)$ 与 $(-,+,-,+)$。记 $\langle\cdot\rangle$ 为真空均值。它们的交叉项是

$$
\begin{aligned}
J
&=\langle P_{-,0}P_{+,1}P_{-,2}P_{+,3}P_{+,2}P_{+,1}P_{+,0}\rangle\\
&=\tfrac12\langle P_{-,0}P_{+,1}W_3P_{+,2}P_{+,1}P_{+,0}\rangle\\
&=\tfrac14\langle P_{-,0} W_3 W_2 P_{+,1}P_{+,0}\rangle
=\tfrac1{16}\langle W_3 W_2 W_1 Z_0\rangle .
\end{aligned}
\tag{F5}
$$

最后一次先用 $W_3W_2$ 与 $P_{-,0}$ 交换，再用 (F4)，并去掉奇数项均值。令 $z=\gamma h$，

$$
 S_j=\frac2\pi\int_0^\infty\frac{\sin(jzx)}{1+x^2}\,dx,\quad
 B_j=S_j-rS_{j-1},\qquad
 A_j=(1+r^2)S_j-r(S_{j-1}+S_{j+1}) .
$$

当 $i>j$，$\langle W_iW_j\rangle=-i_{\rm c} A_{i-j}$，$\langle W_jZ_0\rangle=-i_{\rm c} B_j$ 对 $j>0$ 成立，$i_{\rm c}=\sqrt{-1}$。对四个 $C$ 的真空乘积，把最左端的消灭算符向右移动，依次配对得到三项，符号依次为正、负、正。此规则对四个 $Z$ 的实线性组合也成立。故

$$
 J=-\frac{A_1B_1-A_2B_2+A_1B_3}{16}.
\tag{F6}
$$

取 $z=20$。对 $u(x)=1/(1+x^2)$ 两次分部积分，用 $\int_0^\infty |u''(x)|dx=9/(4\sqrt3)<2$ 得

$$
 \left|S_j-\frac2{\pi jz}\right|\le\frac4{\pi(jz)^2},\qquad j\ge1 .
$$

由于 $|S_j|\le1$，$A_j,B_j$ 与 $S_j$ 之差均小于 $3e^{-20}$。因此 $A_1,B_1>0.028$，$|A_2|,|B_2|<0.017$，$B_3>0.010$。代入 (F6) 得 **$J<-4\times10^{-5}$**。只把这两条历史合并，概率偏差为 $2\operatorname{Re}J$，严格非零。这个合并无法用删去若干时刻来实现。

**为什么三眼还没有破绽？** 末次标签不同则两条历史正交。若只差一个标签，删除相容已经保证交叉项实部为零。剩下的情形是三次中前两项都不同，末次相同。即使两段不等长，令 $W_2=Z_{t_2}-c(t_2-t_1) Z_{t_1}$，它仍与前两项反对易。由 (F4) 的同样计算，这种交叉项是 $\langle W_2P_{a,t_0}\rangle$ 的实数倍。首项 $\langle W_2\rangle=0$，另一项 $\langle W_2 Z_{t_0}\rangle$ 为纯虚数，实部仍为零。因此本模型四眼确为最少。若另要求两条历史在首眼也给出同一答案，可在这四个时刻之前增加一眼，取一对 $(+,+,+,+,+),(+,-,+,-,+)$，同样推得交叉项 $-(A_1^2-A_2^2+A_1A_3)/32$，上面的估计也给 $A_3>0.010$，故实部非零。

## F4　只截断能谱，误差会有多大？

把 $f$ 截到 $0\le\omega\le\Lambda$ 再归一化，记舍弃的质量为

$$
 \delta_\Lambda=\frac2\pi\arctan(\gamma/\Lambda).
$$

用新向量定义同样的固定指针。余弦变换成为 $c_\Lambda$，原谱为保留和舍弃两部分的概率混合，所以 $|c_\Lambda(t)-c(t)|\le2\delta_\Lambda$ 对所有实数 $t$ 成立。式 (F2) 只用反对易关系，仍然精确成立，只需替换 $c$。故对于任意 $m$ 个指定的时刻，新旧联合分布的总变差满足

$$
 \boxed{\quad \operatorname{TV}_m\le
 \min\{1,(m-1)\delta_\Lambda\}.\quad}
\tag{F7}
$$

确实，第一眼都是均匀的。以后每一步改变一个条件转移核，增加的总变差不超过 $\delta_\Lambda$，后续的概率映射不增加总变差。若从 $m$ 眼中保留 $l$ 眼，截断模型中“读取再忽略”和“直接少读”的偏差至多 $(m+l-2)\delta_\Lambda$，以未截断模型作中介即可。

首次读取后不按结果筛选的态记作 $\sigma$。截断模型的平均能量为

$$
 \operatorname{tr}(H\sigma_\Lambda)
 =\frac{\gamma}{2\pi(1-\delta_\Lambda)}
 \ln(1+\Lambda^2/\gamma^2).
\tag{F8}
$$

因为它是真空和 $Z_0\Omega$ 态各半的混合，后者在非零能量部分服从截断后的半柯西律。每个固定有限列表的任一非零分支也有有限均能。经过 $m$ 次投影，分支只可能含至多 $m$ 个非零能量粒子，每个能量至多 $\Lambda$。截断仍允许连续谱，未给出有限维的永久复现装置。

**这个逼近不对任意多眼统一。** 固定 $\Lambda$，因 $1-c_\Lambda(t)\le\Lambda^2t^2/2$，在长度 $T$ 内分成 $n$ 段逐次读取，出现任何一次翻转的概率至多 $\Lambda^2T^2/(4n)$。当 $n\to\infty$ 它趋零，而原模型的两端仍有 $(1-e^{-\gamma T})/2$ 的不同概率。因此不能先固定有限的能量截止，再宣称任意细分都获得精确的经典轨迹。

## F5　任何基态重现同样两眼统计，首次读取后都需要这些能量

下面不再假设福克空间。任取 $H\ge0$ 和完全支撑在零能量空间的初态 $\rho$，令二值指针为自伴幺正元 $Z=2P-I$。记两眼结果乘积的均值为 $c(t)$，首次非选择的投影读后态为 $\sigma$。直接展开两条初次分支得到

$$
 c(t)=\tfrac12\operatorname{tr}\rho\{Z,U_t^\dagger ZU_t\}
 =\int_{[0,\infty)}\cos(\omega t)\,d\mu(\omega),\qquad
 \mu(d\omega)=\operatorname{tr}\!\left[(Z\rho Z)\mathsf E_H(d\omega)\right],
 \qquad \sigma=\tfrac12(\rho+Z\rho Z).
\tag{F9}
$$

$\mathsf E_H$ 是 $H$ 的谱投影测度。第二个等号使用 $U_t\rho=\rho$。若对所有 $t\ge0$ 都有 $c(t)=e^{-\gamma t}$，将 $\mu$ 对称延拓为实线概率测度，特征函数唯一性迫使 $\mu$ 恰是 F1 的半柯西律。因此

$$
 \operatorname{tr}\!\left[ H\,\mathbf 1_{[0,\Lambda]}(H)\sigma\right]
 =\frac{\gamma}{2\pi}\ln(1+\Lambda^2/\gamma^2).
\tag{F10}
$$

两个首眼结果各半时，各自归一化的条件态在严格正能量上的谱测度也都等于 $\mu/2$。因为展开 $(I\pm Z)\rho(I\pm Z)$，只剩 $Z\rho Z$ 在严格正能量上的迹非零。故即使只保留某一个答案，平均能量同样发散。式 (F10) 在原模型中只计算截止以下的贡献，式 (F8) 则改变了模型并重新归一化。

**有限精度的最优首项。** 固定 $T>0$ 与整数 $m\ge2$。要求在长度 $T$ 的区间内，所有不超过 $m$ 眼的列表，其联合分布与 (F3) 的总变差不超过 $\varepsilon$。在任何上述基态装置里，首次理想投影后平均能量的下确界满足

$$
 \boxed{\quad E_{\min}(\varepsilon)
 =\frac{\gamma}{\pi}\ln(1/\varepsilon)+O_{\gamma,T,m}(1),
 \qquad \varepsilon\downarrow0.\quad}
\tag{F11}
$$

只要求两眼也有同样首项。由 $\int_0^\infty(1-\cos u)u^{-2}du=\pi/2$ 和非负积分换序，(F9) 给出

$$
 \operatorname{tr}(H\sigma)=\frac1\pi\int_0^\infty\frac{1-c(t)}{t^2}dt .
$$

所用积分可先用 $u^{-2}=\int_0^\infty v e^{-vu}dv$ 再换序，得到 $\int_0^\infty(1+v^2)^{-1}dv$。总变差限制保证 $|c(t)-e^{-\gamma t}|\le2\varepsilon$。只保留积分区间 $[\varepsilon/\gamma,\min(T,1/\gamma)]$，代入 $1-e^{-\gamma t}\ge\gamma t-\gamma^2t^2/2$，下界的对数系数如上。反过来，在 F4 取 $\Lambda=2\gamma(m-1)/(\pi\varepsilon)$，由 (F7)、(F8) 达到上界。成本只计算第一次投影后的系统平均能量，并未把它解释成一个真实测量装置的全部工作成本。

## F6　不要求马尔可夫性时，仍有一条普遍的能量结论

考虑任意基态、任意固定二值指针。在某个长度为 $T>0$ 的开区间内，对每个三眼列表分别删去中眼和首眼，要求两种删法留下的两项联合分布都与直接看这两眼相容。末眼可自动删去。这样三对概率才能直接从同一份三眼表取得，参见 [E3–E4](refine.md)。令

$$
 q(t)=\Pr(\text{两眼不同})=(1-c(t))/2,\qquad
 \lambda=\sup_{0<t<T}q(t)/t .
$$

基态保证平稳，强连续性保证 $q$ 连续且 $q(0)=0$。三眼联合概率给出 $q(s+t)\le q(s)+q(t)$，因为首尾不同必有某对相邻结果不同。固定 $0<u<T$，取 $u=nt+v$，$0\le v<t$，得 $q(u)\le n q(t)+q(v)$。所以

$$
 \lim_{t\downarrow0} q(t)/t=\lambda
$$

允许为无穷。只要有一次真正的翻转可能，就有 $\lambda>0$。以 $H\wedge\Lambda$ 表示把能量超过 $\Lambda$ 的值仍按 $\Lambda$ 计入。在固定能量单位下，

$$
 \boxed{\quad\lim_{\Lambda\to\infty}
 \frac{\operatorname{tr}[(H\wedge\Lambda)\sigma]}{\ln\Lambda}
 =\frac{2\lambda}{\pi}.\quad}
\tag{F12}
$$

**证明。** 选择 $0<t_*<T$，令
$$
 J_\Lambda=\int_{1/\Lambda}^{t_*}\frac{1-c(t)}{t^2}dt.
$$

由上述极限，$J_\Lambda/\ln\Lambda\to2\lambda$。若 $\lambda<\infty$，将 $1-c(t)\le2\lambda t$ 在 $[0,1/\Lambda]$ 积分并用 (F9)，得

$$
 \int\left(1-\frac{\sin(\omega/\Lambda)}{\omega/\Lambda}\right)d\mu
 \le\lambda/\Lambda .
$$

零点取连续值。括号在非负轴至少为常数乘 $\min\{(\omega/\Lambda)^2,1\}$，由零点展开、正半轴严格正及无穷远极限可知。因此 $\mu((\Lambda,\infty))=O(\Lambda^{-1})$，且 $\int_{\omega\le\Lambda}\omega^2 d\mu=O(\Lambda)$。对 $\omega\le\Lambda$，把频率为 $\omega$ 的积分区间补成 $(0,\infty)$，每项漏掉的贡献至多 $\omega^2/(2\Lambda)+2/t_*$。对 $\omega>\Lambda$，原积分每项不超过 $2\Lambda$。由此

$$
 J_\Lambda=\frac\pi2\int_{\omega\le\Lambda}\omega\,d\mu+O(1).
$$

因 $\sigma$ 的正能谱权重是 $\mu$ 的一半，且封顶与直接截去超高能量只差 $O(1)$，即得 (F12)。若 $\lambda=\infty$，用 $J_\Lambda\le 2\int(\omega\wedge\Lambda)\,d\mu$ 即足以证明封顶后的比值趋于无穷。这个情形没有对硬截止作同样断言。

因此有有限首读后均能时，三眼的全部两项边缘都与直接看两眼相容，在基态上就足以排除翻转。F1 的反例正好落在没有这项能量限制的情形。它给出相容的概率表，无法给出有固定有限资源、能无误保存每一个细节的内部读者。[数值核验](deletion.py)用有限个时刻的真空关联矩阵构造相应有限生成元的表示，逐条比对分支概率与交叉项，并检验截断误差和能量系数。
