# 多一个状态，何时能更准确地辨认时间？

**有限状态时钟的自由能预算猜想**　·　2026-12-14　·　开放问题，未经同行评审

[项目首页](README.md) · [原论文 v1.1](https://github.com/gggfg18/after-the-last-change/releases/tag/v1.1) · [English statement](#english-statement)

有人启动一只钟，等了 0.1 秒或 2 秒才交给你。两种情况各占一半。你只能看一眼钟的当前状态，猜这次等了多久。

从只有两个状态的钟开始。要让判断比最佳两态钟更准，可以在同一笔初始自由能预算下增加状态。**为了把严格胜出所需的预算降到尽可能低，只增加一个状态就够了吗？**

```math
\boxed{b_\infty=b_3}
```

猜想认为，三态钟和任意有限状态钟严格胜过最佳两态钟所需的预算下确界相同。这条等式仍待证明或反驳。

## 比较哪些钟

- **动力学**　钟是有限状态、连续时间的经典马尔可夫链。生成元 $L$ 不随时间变化，非对角元非负且有限，每行和为零。转移矩阵为 $P_t=e^{tL}$ 。存在处处为正的平衡分布 $\pi$ ，满足详细平衡 $\pi_iL_{ij}=\pi_jL_{ji}$ 。
- **读法**　等待时间 $s=0.1$ 秒或 $\ell=2$ 秒等可能。两种情况使用相同的初始分布 $\mu$ 和生成元。等待期间不干预，只在末端无误读取一次状态。没有起始读数、跳转次数、外部时钟或来自交付过程的线索。
- **资源**　给定温度 $T>0$ ，把对平衡态的额外初始自由能上限 $B$ 换算为无量纲预算 $b=B/(k_BT)$ 。用自然对数，零概率项计为零。允许的初始分布满足下式。

```math
D_{\mathrm{KL}}(\mu\Vert\pi)
=\sum_i\mu_i\ln\frac{\mu_i}{\pi_i}\le b .
```

每笔预算都允许重新选择 $\mu,\pi,L$ 。各装置之间没有统一的速率上限。制造、制备损耗和读出耗能不计入这笔初态预算。

## 猜想的精确定义

对每个末态，选择更可能产生它的那段等待时间。把各状态上的较大概率相加再除以二，得到最佳平均正确率。

```math
A(\mu,L)=\frac12+\frac14\sum_i
\left|(\mu P_s)_i-(\mu P_\ell)_i\right|.
```

记 $A_n(b)$ 为满足上述约束、状态数至多为 $n$ 的所有钟能取得的正确率的上确界。定义

```math
A_\infty(b)=\sup_{2\le n<\infty} A_n(b).
```

下标 $\infty$ 表示允许任意有限状态数。对 $n=3,4,\ldots$ 以及 $n=\infty$ ，定义

```math
b_n=\inf\{b\ge 0\mid A_n(b)>A_2(b)\},
\qquad \inf\varnothing=+\infty .
```

由于三态钟也在全体有限状态钟之中，必有 $b_\infty\le b_3$ 。**猜想中待证明的方向是 $b_3\le b_\infty$ 。**

换句话说，对每个 $\delta>0$ ，能否在某笔满足 $b_\infty<b<b_\infty+\delta$ 的预算下，用至多三个状态严格超过同预算的两态最优值？

## 怎样核对两态基准

把两态钟中某一态的初始概率记作 $p$ ，平衡概率记作 $q$ ，两方向跳转速率之和记作 $r$ 。该态在时刻 $t$ 的概率为 $q+(p-q)e^{-rt}$ 。固定 $p,q$ ，对概率差的绝对值关于 $r$ 求最大值。记最优速率为 $r_{\ast}$ ，相应的衰减因子之差为 $d$ 。

```math
r_{\ast}=\frac{\ln(\ell/s)}{\ell-s},
\qquad d=e^{-r_{\ast}s}-e^{-r_{\ast}\ell}.
```

令 $D_{\mathrm{bin}}(p\Vert q)$ 表示分布 $(p,1-p)$ 对 $(q,1-q)$ 的相对熵。取两个方向的速率为 $r_{\ast}q$ 与 $r_{\ast}(1-q)$ ，就得到可供比较的精确基准。

```math
A_2(b)=\frac12+\frac d2
\sup_{\substack{0\le p\le1,\ 0<q<1\\D_{\mathrm{bin}}(p\Vert q)\le b}}|p-q| .
```

### 一个可直接核对的例子

任何两态钟的正确率都不超过 $(1+d)/2\approx 90.57125\%$ 。下列三态钟说明严格胜出确实可能。状态按甲、乙、丙排序，速率单位为每秒。

```math
L=\begin{pmatrix}
-3&3&0\\
3&-10&7\\
0&1/4&-1/4
\end{pmatrix},
\qquad \pi=(1,1,28)/30,\quad \mu=(1,0,0).
```

这台钟满足详细平衡，初态预算为 $\ln 30$ 。读到丙就猜长，读到甲或乙就猜短。在时刻 $t$ 处于丙的概率可直接由转移矩阵求得。

```math
P_t(1,3)=\frac{28}{30}\left(1-\frac{45e^{-2t}-8e^{-11.25t}}{37}\right)
```

代入两个时刻，得到平均正确率 $[1+P_\ell(1,3)-P_s(1,3)]/2\approx92.15319\%$ 。因此 $b_\infty\le b_3\le\ln 30$ 。这个例子只说明三态能胜出，两个下确界是否相等仍然未知。

## 什么证据能解决它

**为什么用下确界？** 零预算时初态已经平衡，正确率为一半。如果某台钟在正预算 $b$ 下严格胜出，把初态换成 $(1-\eta)\mu+\eta\pi$ 。相对熵的凸性保证所需预算至多为 $(1-\eta)b$ ，高于随机猜测的优势恰好乘以 $1-\eta$ 。取足够小的正 $\eta$ ，它仍胜过原来的两态基准，而降低预算只会使两态基准降低或保持不变。因此严格胜出的预算集合没有最小元。

**怎样反驳？** 一种办法是找到 $0<b'<b''$ ，展示某台有限状态钟在 $b'$ 下严格超过 $A_2(b')$ ，并证明三态在所有 $0\le b<b''$ 的预算下都无法严格胜出。这就给出 $b_\infty\le b'<b''\le b_3$ 。

**哪些结果还不够？** 单个预算下四态优于三态，不能确定两个下确界的先后。猜想也没有断言三态在每笔更高预算下都最优。它只涉及上述末端读数实验，无法据此判断宇宙中的时间是否终止。

## English statement

**Conjecture.** A finite, time-homogeneous, reversible continuous-time Markov chain is read once at either 0.1 or 2 seconds, with equal prior probabilities. The initial law and generator are independent of the chosen time. The only resource constraint is $D_{\mathrm{KL}}(\mu\Vert\pi)\le b$ relative to a full-support equilibrium law. The rates, equilibrium law and initial law can be optimized for each budget.

Let $A_n(b)$ be the supremal success probability using at most $n$ states, and let $A_\infty(b)$ be the supremum over all finite state spaces. We conjecture that the infimum budget for strictly outperforming the optimal two-state clock is the same for three states and for arbitrarily many finite states. This leaves open which clock performs best at any particular higher budget.

---

本札记独立于 v1.1 正文。问题源自对时间与物理记录的讨论，数学建模、推导、撰写和数值核验有生成式 AI 参与。欢迎给出证明、反例或已有等价结果的出处。
