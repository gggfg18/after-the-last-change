# 最后一次变化之后，时间还在流逝吗？

**v1.2 内审稿 · 2026 年 12 月 13 日 · 未公开发行 · 未经同行评审**

[主文 PDF](paper.pdf) · [中文原稿](paper.zh-CN.md) · [离线交互版](index.html) · [English summary](English.md) · [复算说明](CHECKS.md) · [修订与未决问题](REVIEW.md)

如果宇宙最后一行日志写着“0 变成了 1”，只看这一行，我们无法知道时间是到此为止，还是在没有新记录的情况下又延续了一亿年。本系列研究的是，什么样的物理痕迹足以区分这两个答案。

[已公开的 v1.1 下载与记录](https://github.com/gggfg18/after-the-last-change/releases/tag/v1.1) · [v1.1 源文件](https://github.com/gggfg18/after-the-last-change/tree/v1.1)

## 阅读顺序

| 篇目 | 研究问题 | 文稿与交互 |
| --- | --- | --- |
| 01　最后一次变化之后 | 日志相同，在什么条件下两种时长无法区分？ | [PDF](paper.pdf) · [HTML](index.html) · [原稿](paper.zh-CN.md) |
| 02　绝对零度能只存在于一处吗 | 从局部推广到全体需要什么传热条件？ | [PDF](studies/zero/paper.pdf) · [HTML](studies/zero/index.html) · [原稿](studies/zero/paper.zh-CN.md) |
| 03　宇宙膨胀能把温度降到零吗 | 视界、光子稀释和实验室制冷有什么不同？ | [PDF](studies/expansion/paper.pdf) · [HTML](studies/expansion/index.html) · [原稿](studies/expansion/paper.zh-CN.md) |
| 04　最后一颗光子之后 | 在指定自由场模型中，能否单凭背景光分辨两个年代？ | [PDF](studies/photon/paper.pdf) · [HTML](studies/photon/index.html) · [原稿](studies/photon/paper.zh-CN.md) |
| 05　热寂以后 | 即使无法辨认时间方向，能否区分两段间隔？ | [PDF](studies/heat/paper.pdf) · [HTML](studies/heat/index.html) · [原稿](studies/heat/paper.zh-CN.md) |
| 06　记忆会褪色，它能不能充当一只钟 | 当记录器也在变化，抄下第一帧还是保留初态？ | [PDF](studies/memory/paper.pdf) · [HTML](studies/memory/index.html) · [原稿](studies/memory/paper.zh-CN.md) |

网页可单独离线打开。了解新结果可先看第 06 篇第 5 页的图，然后看第 6 至 7 页的实测数据。读公式时请留意每一篇限定的信号来源、准许的观察和记录预算。

## 本轮最重要的变化

一只存储器即使完全没有抄下被观察对象的初态，也可能因为自己从一个已知偏置逐渐接近平衡而提供时间信息。控制了观察次数、初始资源和两个独立开关的动力学之后，可以精确算出两种策略何时交换优劣。换一组间隔或读出误差，交点就会改变。

用格拉茨工业大学公开的五段振荡器频率波形做了另一项检查。第一段用于探索，后四段锁定同一判别规则，按波形等权平均得到 50.684% 的正确率。该结果来自既有记录的离线分析。简单平稳双态模型对二阶相关性的关系在五段数据上都出现偏差。还没有硬件执行写入与不写入的对照实验，波形也不能回答宇宙是否会热寂。[数据处理与署名](checks/records/DATA.md)

## 研究边界

归档中包括可复算的推导、外部公开数据的再分析和反例。等分布的证据无法选择一个时长，单一信号变弱也不足以宣布所有钟已经失效。本项目没有证明时间必然终止、局部零温会向整个宇宙传播，或观测能力会在某个共同日期永久消失。生成式 AI 参与了检索、写作、推导和复算。
