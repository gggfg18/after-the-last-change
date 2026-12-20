# D　把外部预排改写换成自己走的相位

## D1　一个齿轮能读多大范围

沿用 [Q1](scale.md)，能量以 $\hbar/T_0$ 计。令整数 $d\ge2$，频率为 $2\pi j/(d\delta)$，$j=0,\ldots,d-1$。初态为这 $d$ 项等幅同相叠加。自由演化后作一次固定的离散傅里叶读出，得到 $k=0,\ldots,d-1$。写 $u=t/\delta$，则
$$
 P(k\mid u)=\left|\frac1d\sum_{j=0}^{d-1}e^{2\pi i j(k-u)/d}\right|^2 .
\tag{D1}
$$
这类读出与[量子相位估计](https://eu-de.quantum.cloud.ibm.com/learning/en/courses/fundamentals-of-quantum-algorithms/phase-estimation-and-factoring/phase-estimation-procedure)的末次傅里叶测量相同。这里相位由自由演化积累，不在时钟外逐次调用受控演化。

记 $|k-u|_d$ 为圆上的最近距离。几何级数给出当距离正时，概率至多 $1/(4|k-u|_d^2)$。每个单位距离壳至多包含两个整数位置。因此 $z>1$ 时
$$
 \Pr\{|k-u|_d\ge z\}\le \frac1{2(z-1)} .
\tag{D2}
$$
用 $\sum_{j\ge0}(z+j)^{-2}\le1/(z-1)$ 即可。在 $t=0$ 时读出 0 的概率是 1。比较两向量又给
$$
 \Pr(k\ne0)\le(2\pi u)^2 .
\tag{D3}
$$
令 $b=1-1/a$。若 $W\le u\le d/2$ 且 $bW>1$，则除了至多 $[2(bW-1)]^{-1}$ 的概率，读出的 $k$ 非零，且 $k\delta$ 在允许区间。因为半径 $bu$ 的区间完全在 $0$ 和 $d$ 之间，不会绕回。

## D2　成功率允许固定损失时，可少用幂次

固定 $a>1$ 和 $0<p<1$。任取 $p<v<1$。存在一族封闭钟，起动后只自由演化，用同一固定读法覆盖各自的整个 $[1,R]$，全系统维数至多 $C(a,p,v)R^v$，**整个能谱的宽度有与 $R$ 无关的上界**。

选一个足够大的固定 $d$，令 $B=d^{1/v}>d$。用初始标签 $\theta$ 在 $0,1/K,\ldots,(K-1)/K$ 等概率取值。各标签是哈密顿量中彼此正交的直和块，读者能够读取标签，不携带输入日期。每块内并排放置 D1 的各齿轮，取
$$
 \delta_i=B^{i+\theta}/d,\qquad 0\le i\le\lfloor\log_B(Rd)\rfloor .
$$
总哈密顿量为各齿轮之和，初态为乘积，一次读出全部。取 $\delta_i$ 最大的非零答案 $k$，输出 $k\delta_i$，若全零随意填答。

给定 $t$，若某个 $i$ 满足 $W\le t/\delta_i\le d/2$，称该档合用。即 $i+\theta$ 落在 $[\log_B(2t),\log_B(dt/W)]$ 内。长度为 $\log_B(d/(2W))<1$，全部所需整数档均在选定范围内。合用标签的比例至少为此长度减去 $1/K$。一旦有合用档，所有更粗档误亮的概率由 (D3) 和几何级数控制。综合得成功率至少
$$
 \left(\log_B\frac d{2W}-\frac1K\right)_+
 \left(1-\frac1{2(bW-1)}-\frac{\pi^2d^2}{B^2-1}\right)_+ .
\tag{D4}
$$
先选 $K,W$ 足够大，再令 $d$ 充分大，可使之大于 $p$。维数不超过 $Kd^{1+\log_B(Rd)}=Kd^{1+v}R^v$，能量上端至多 $2\pi d/(1-1/B)$。若要初态为纯态，等幅叠加各个直和块，测量先分块即可。

令最小维数为 $D_{\min}(R,a,p)$。Q2 和本节合起来给
$$
 0<\sup_{k>1/p}\frac{I_k(p)}{\ln(1+a^2+\cdots+a^{2(k-1)})}
 \ \le\liminf_{R\to\infty}\frac{\ln D_{\min}}{\ln R}
 \ \le\limsup_{R\to\infty}\frac{\ln D_{\min}}{\ln R}\le p.
\tag{D5}
$$
也可同时取 Q3 给的较强下界。上下界没有声称在每个固定 $p$ 都相等。$d$ 和常数在 $v\downarrow p$ 时可能非常大。

## D3　成功率要趋于一，幂次一恰好够

Q3 给出 $\ln D/\ln R$ 的下极限至少为 1。反向最简单的例子在 D1 取 $\delta=1/W,\ d=\lceil2RW\rceil$，让 $W$ 比如按 $\ln R$ 增大即可。事实上还可以让**整个能谱有共同的固定上界**，前提是只要求在增长的晚期起点 $S_R$ 之后趋准。此时取 $\delta=1,\ d=\lceil2R\rceil$。在 $S_R\le t\le R$，失败率至多 $1/[2(bS_R-1)]$。若 $S_R\to\infty$ 且 $\ln S_R/\ln R\to0$，用 Q3 对 $[S_R,R]$ 重标时间，仍有幂次 1 的必要性。可让 $a$ 同时趋于 1，只需 $bS_R\to\infty$。

反过来，若起点固定于 1，倍率固定，准确率在整个 $[1,R]$ 一致趋于 1，连**平均能量**也不可能一致有界。取任何一段间隔 $h\in[c,c+1]$，其中 $c>a^2$。年龄 1 和 $1+h$ 的正确输出区间不交。若失败率至多 $\epsilon$，在两段纯化轨迹间插入正确效应及补效应，再分别用柯西不等式，
$$
 |\phi(h)|=\left|\int e^{-ih\omega}d\mu(\omega)\right|\le 2\sqrt\epsilon .
$$
对下半平面解析函数 $\phi$ 用 [U06 的泊松估计](../silent-time/disappear.md)，再用詹森不等式。令虚部深度 $y\downarrow0$ 并计及负轴的对称区段，有
$$
 \boxed{\quad E\ge\frac{2}{\pi}\left(\frac1c-\frac1{c+1}\right)\ln\frac1{2\sqrt\epsilon} .\quad}
\tag{D6}
$$
须 $R\ge c+2$。还可将两段扩大至 $[a^2-1,R-1]$ 及镜像，端点是否开闭不改变积分，故
$$
 E\ge\frac{1}{\pi}\left(\frac1{a^2-1}-\frac1{R-1}\right)\ln\frac1{4\epsilon}\quad(R>a^2).
\tag{D7}
$$
因为对每个 $h>a^2-1$，$1+h>a^2$。这里没有将“早期每一天也得很准”和“越到晚期越准”混为一个任务。

## D4　让能量也达到对数级

给定 $R>a^2$，在 D1 取 $W=3/b,\delta=1/W,d=\lceil2RW\rceil$，故单次正确率至少 $3/4$。独立重复 $n$ 份，取中位数即可指数减错，但若直接把维数相乘，代价太高。用等距频率把这些制备的总和按能级合并。第 $j$ 个总能级在联合初态中的投影仅需保留其中一个方向，演化始终不走出这些方向的张成空间。将中位数测量压缩到这个子空间，概率不变。总能级数至多 $1+n(d-1)$，总均能至多 $n\pi W$。由二项母函数或 Hoeffding 界，$n$ 为不小于 $8\ln(1/\epsilon)$ 的最小奇数已足够。因此对固定倍率，若 $R$ 始终大于某个固定的 $R_0>a^2$，$\epsilon\downarrow0$，
$$
 \boxed{\quad E_{\min}=\Theta_{a,R_0}(\ln(1/\epsilon)),\qquad
 d_{\rm 可行}=O_a(R\ln(1/\epsilon)).\quad}
\tag{D8}
$$
上界可以同一装置同时取得。能量单位是 $\hbar/T_0$。这里的线性维数是上界。由 Q3，当 $\ln\ln(1/\epsilon)=o(\ln R)$ 且 $\epsilon\to0$，最小维数的幂次确为 1。低频变密是实际消耗的资源之一。终端测量的控制成本另算。

[核验](scale.py)包括相位概率、错误尾和、中位数压缩、维数与能量。
