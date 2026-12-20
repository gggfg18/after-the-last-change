# 最后一次变化之后 · 第 52 版与单切片补篇

如果宇宙从此再也不能改变，还有什么能区分两个时刻？

本版在一套特设的经典引力与反应流体方程中研究这个问题。给足初始资料，方程会要求一个永久静止的未来。两处物质状态完全相同的时空点，仍能靠它们同整个时空的因果关系来区分。沿指定路径的间隔由几何给出。静止的物质没有因此记下一秒。**如果连这些几何和因果关系也拿掉，本文没有证明时间是否仍然存在。**

[第 52 版 PDF，25 页](outputs/Causal-Fluid-v52.pdf) · [单切片补篇 PDF，15 页](outputs/One-Slice.pdf) · [查询 3,618 条记录](INDEX.md) · [完整离线合集](https://github.com/gggfg18/after-the-last-change/releases/download/research-v52/After-the-Last-Change-Research-v52.zip)

## 一张快照够不够

[四种情况对照表](work/spatial-slice/guide.md)适合先读。这里的快照给出整张空间的内在几何和约定的物质资料。空间几何如何变化，另行说明。

| 想问什么 | 从哪里读 |
| --- | --- |
| 只给停止以前的一段历史，能选出未来的两个点吗？ | [FD43–50](work/causal-fluid/part5.md) 用覆盖全空间的严格时序、反应量和每粒子比容，配合指定的方程恢复几何。[第 52 版全文](work/causal-fluid/current.md)列出正则性和模型假设。 |
| 换成单张空间切片，哪些资料足够？ | [SS01–04](work/spatial-slice/one.md) 保留每处体积的瞬时变化率为零，物质只需满足文中的总量界。 |
| 连每处物质状态和流体速度都知道了，为什么仍有歧义？ | [SS05–10](work/spatial-slice/two.md) 在非均匀性充分小的情形构造了静止、密度增大和密度减小三种未来。三份引力初值不同。 |
| 再多知道一件事够吗？ | [SS11–12](work/spatial-slice/three.md) 在逐点物质资料与参考状态一致时，只需再知总体积沿单位法向的瞬时变化率为零。 |
| 若把逐点物质资料也换成总量呢？ | [SS13–16](work/spatial-slice/four.md) 给出总粒子数和总熵相同、总体积沿单位法向瞬时不变，却仍然发生反应的解。 |

## 哪一步还没有证明

余下的问题是，若用静态红移因子给总体积变化率加权，得到零，再加上指定的物质总量下界，是否就能迫使这个模型永久静止？

[第 875 轮](work/spatial-slice/limit.md)的有限试算不能覆盖全部情形。[第 876 轮的记录](https://github.com/gggfg18/after-the-last-change/blob/research-v52/research/work/spatial-slice/research-log.md?plain=1#L171)给出了局部为负的例子，仍不能确定整个空间的积分符号。研究依照[事先约定的规则](outputs/Last-Change-Stop-Rule.md)暂停。最后一个有编号的结果是 SS16。补篇 PDF 到第 875 轮为止，最后一轮保存在[完整日志](work/spatial-slice/research-log.md)末尾。

以上结果限于文中模型，不能据此断言现实宇宙会彻底静止、绝对零度使时间暂停或时间存在客观流逝。研究稿有 AI 协助，未经同行评审。研究版号与原预印本 v1.1 分别计数。

## 查阅与复核

- 下载完整合集并解压，打开 **outputs/One-Slice.html** 阅读补篇，或打开 **outputs/Causal-Fluid-v52.html** 阅读主文。**outputs/Proof-Register-Slice.html** 可检索全套记录。跨篇跳转依赖原目录结构。
- [主文验证记录](work/causal-fluid/research-log.md)列有重建环境与三份核算程序。[补篇试算](work/spatial-slice/variation.py)使用 NumPy 和 SciPy。[早期试算](work/spatial-slice/trial.py)只检验了替代目标。两者均不构成未决情形的证明。
- [第 51 版阅读导引](https://github.com/gggfg18/after-the-last-change/blob/research-v51/research/README.md) · [静止与重启](restart.md) · [第 51 版复审](outputs/Last-Change-Audit-v51.pdf) · [第 28 版复审](outputs/Last-Change-Audit-v28.pdf) · [首轮复审](outputs/Last-Change-Audit.html) · [公开副本说明](PUBLIC-COPY.md)
- [绝对零度](outputs/Absolute-Zero-Local-or-Global.md) · [宇宙膨胀与冷却](outputs/Expansion-Cooling-and-Light.md) · [热寂](outputs/Heat-Death-and-Time.md) · [早期修订稿](supplements/after-the-last-change-v1.2/paper.zh-CN.md)
