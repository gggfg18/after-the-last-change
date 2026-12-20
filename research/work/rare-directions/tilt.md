# Z　报告可信度低于一半，能不能把状态数降到很少？

## Z1　结论

沿用[刚才的计数与方向](median.md)，有 $d$ 个物理状态，连通分量内部逐通道平衡。令 $S_n$ 表示最先 $n$ 次计数的总分。每步分数可以放宽为绝对值不超过 1 的固定反对称量。任意普通起点、不限制完成时间，有

$$
\boxed{\Pr(S_n\ge k)\le\inf_{\theta\ge0}
    e^{-\theta(k-d+1)}(\cosh\theta)^n
 \le\exp\left[-\frac{(k-d+1)_+^2}{2n}\right].}
\tag{Z1}
$$

强制第一步计数或告诉读者首步是哪一条通道时，把 $k$ 换成 $k-1$，$n$ 换成 $n-1$，适用于 $n\ge2$。因此按 [M5](memory.md) 仅用本次通道及当前状态发信，可信度至少 $p>0$ 必须满足

$$
d\ge k-\sqrt{2(n-1)\ln(1/p)}.
\tag{Z2}
$$

仍取正负一分、$k/n\to\delta\in(0,1]$，允许每个 $n$ 重新设计。若 $\ln(1/p_n)=o(n)$ 且每次 $0<p_n<1$，三种任务所需的最少状态数除以 $n$ 都趋于 $\delta$。下界由式 (Z1)–(Z2) 给出，上界直接引用 [Y4](median.md)，令目标靠近 1 时按需要调整流量。$p\ge1/2$ 时优先用 Y1 的精确整数结论。

## Z2　一种不需要占据下界的权重

在一个会出现计数的连通分量内推导，令 $\pi$ 为平衡分布。对所有通道 $e:i\to j$，写 $f_e$ 为分值，隐藏通道取零。给定 $\theta\ge0$，先把所有计数通道的速率同时除以 $\cosh\theta$，保持隐藏通道原样。将调整后的速率记作 $k_e$。正反方向同时缩放，不改变 $\pi$ 和逐通道平衡。仅为证明再构造一条辅助链，其速率为 $k_e e^{-\theta f_e}$。有限且仍不可约，取其正平稳分布 $\tilde\pi$，记 $h_i=\sqrt{\tilde\pi_i/\pi_i}$。用原来逐通道平衡和新链的平稳方程得到

$$
\sum_{e:i\to j} k_e e^{\theta f_e} h_j^2
=h_i^2\sum_{e:i\to j} k_e e^{-\theta f_e}.
\tag{Z3}
$$

不要求辅助链也满足详细平衡。将 $h$ 从小到大排列，相邻之比不超过 $e^\theta$。否则取这个间隙以上的状态组成集合。对于每一条从高侧 $i$ 跨到低侧 $j$ 的通道，辅助链的流出与流入之比是 $(h_i/h_j)^2 e^{-2\theta f_e}>1$。跨界通道存在，故总流出大于总流入，违背平稳性。因而 $\max h/\min h\le e^{\theta(d-1)}$。

## Z3　从物理跳动走到计数跳动

对式 (Z3) 左边逐项使用 $2 h_i h_j\le h_i^2+h_j^2$ 并代入右边，得

$$
\sum_{e:i\to j} k_e e^{\theta f_e}h_j
\le h_i\sum_{e:i\to j}k_e\cosh(\theta f_e).
$$

回到原装置。用 $L$ 表示纯隐藏生成元，$D$ 表示原计数率对角矩阵，$C_\theta$ 表示原计数通道乘上 $e^{\theta f_e}$ 后的速率矩阵。隐藏跳跃分值为零，将对应项移到一起给出 $Lh$。其余跳跃满足 $\cosh(\theta f_e)\le\cosh\theta$，再代入 Z2 所用的缩放因子，得到 $Lh+C_\theta h/\cosh\theta\le Dh$，即

$$
C_\theta h\le\cosh\theta\,(D-L)h.
$$

这里的 $h$ 始终取预处理后再倾斜所得。由[隐藏过程 U2](hidden.md)，下一次计数带上指数权重后的落点转移矩阵为 $Q_\theta=(D-L)^{-1}C_\theta$，逆矩阵非负。故 $Q_\theta h\le h\cosh\theta$，迭代得到

$$
\mathbb E_i e^{\theta S_n}=(Q_\theta^n\mathbf1)_i
\le (\cosh\theta)^n h_i/\min h.
$$

结合 Z2 的权重比与指数型马尔可夫不等式即得式 (Z1)。第二步用 $\ln\cosh\theta\le\theta^2/2$ 再优化。这里的指数界从任意状态开始，不等于在平衡流量下直接使用 M5 的总体平均。
