# 最后一次变化之后，时间还在流逝吗？

> **研究更新 · 第 52 版与单切片补篇**　[阅读导引](research/README.md) · [第 52 版 PDF](research/outputs/Causal-Fluid-v52.pdf) · [补篇 PDF](research/outputs/One-Slice.pdf) · [完整下载](https://github.com/gggfg18/after-the-last-change/releases/tag/research-v52)
>
> 一张宇宙快照能证明它从此静止吗？在文中的模型里，即使知道空间形状、每处的物质状态和流体速度，仍可能漏掉空间本身的变化率。[补篇](research/work/spatial-slice/guide.md)给出三种不同的未来，以及足以判定静止的附加条件。[第 875、876 轮](research/work/spatial-slice/research-log.md)留下一个未决情形。研究暂停于第 876 轮。


> **研究更新 · 第 51 版**　[研究导读](https://github.com/gggfg18/after-the-last-change/blob/research-v51/research/README.md) · [3,552 条记录索引](https://github.com/gggfg18/after-the-last-change/blob/research-v51/research/INDEX.md) · [复审报告](research/outputs/Last-Change-Audit-v51.pdf) · [完整下载](https://github.com/gggfg18/after-the-last-change/releases/tag/research-v51)
>
> 宇宙从此一直没有再动，能否说明它永远不可能再动？[第 51 版推导](research/work/causal-end/part5.md)和[复审补充推论](research/restart.md)比较了同一规律下的不同未来，以及同一实际历史背后的不同规律。结果限于所列模型，尚未解决时间存在是否必须以变化为条件。以下保留原预印本和先前公开的补篇。


**无变化区间的时长、记录与可辨识性**　·　研究预印本 v1.1　·　2026-12-13

[中文全文](paper.zh-CN.md)　·　[排版 PDF](paper.pdf)　·　[下载离线交互版](https://github.com/gggfg18/after-the-last-change/releases/download/v1.1/After-the-Last-Change.html)　·　[English research note](English.md)　·　[计算结果](results.json)

> **猜想与反例 · 2026-12-14**　[猜想原文](CONJECTURE.md)　·　[四态反例与复算](counterexample/README.md)　·　[下载研究稿](https://github.com/gggfg18/after-the-last-change/releases/tag/four-state-v1)
>
> 只看一次钟，判断过去了 0.1 秒还是 2 秒。要超越最佳两态钟，三个状态就足够把初始自由能预算降到下确界吗？新稿给出一个计算机辅助反例，得到 $b_\infty\le b_4<b_3$ 。证明未经同行评审。[原论文 v1.1 与下载](https://github.com/gggfg18/after-the-last-change/releases/tag/v1.1)
>
> **四态反例补篇**　[有理数参数与时间扰动证明](rational-clock/supplement.zh-CN.md)　·　[独立复核与程序](rational-clock/README.md)　·　[下载补篇原件](https://github.com/gggfg18/after-the-last-change/releases/tag/rational-clock-v1)

假设宇宙中的最后一次变化是一个寄存器从 0 跳到 1。此后再无光传播，没有任何一只钟在走，也没有谁能更新记忆。

甲说时间到此为止。乙说后来又过了一亿年。丙说时间永远没有终点。

**他们拿出了同一份记录。哪一条证据能让其中一个人胜出？**

![共同的最后一次写入，三种不同的时间延长](figures/terminal.svg)

图中的虚线代表候选模型赋予的未来。它的长度没有经过测量。

**只凭最后一次写入，我们无法分辨时间终结和时间继续。** 如果后来又亮起一盏灯，问题就变了。要从灯色推断停顿的长短，还得知道灯色与等待时长有怎样的联系。

## 先读哪一节

| 你最想质疑的地方 | 正文位置 |
| --- | --- |
| 如果所有原子都停了，为什么还不能断定时间停止？ | [§§1–2](paper.zh-CN.md#sec-1)、[§§9–11](paper.zh-CN.md#sec-9) |
| 世界一起停了一年，居民凭什么知道？ | [§3，两套日历的逐行比较](paper.zh-CN.md#sec-3) |
| 完全相同的状态怎么会自行重启？ | [§4，解的唯一性与随机退出](paper.zh-CN.md#sec-4) |
| 世界恢复后，第一盏灯能告诉我们什么？ | [§§5–7，反例与最优判断](paper.zh-CN.md#sec-5) |
| 哪些假设能在局部实验里检验？ | [§8，校准与外推](paper.zh-CN.md#sec-8)、[§12，研究局限](paper.zh-CN.md#sec-12) |
| 如果恢复时只留下一点痕迹，最多能猜多准？ | [附录 A、B，精确界与构造](paper.zh-CN.md#app-a) |

## 一个可以动手检查的反例

设等待超过中位数算长，否则算短，两类各半。下面三套规律的等待时长分布完全相同。只看没有时间戳的灯色，任何指定的十次红蓝序列在每套规律下出现的概率都是 1/1024，假设各轮相互独立。

| 恢复规律 | 短等待后亮红灯 | 长等待后亮红灯 | 红灯总概率 | 固定见红判长、见蓝判短 | 已知规律下的最优正确率 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 反向 | 75% | 25% | 50% | 25% | 75% |
| 无关联 | 50% | 50% | 50% | 50% | 50% |
| 正向 | 25% | 75% | 50% | 75% | 75% |

[下载交互论文](https://github.com/gggfg18/after-the-last-change/releases/download/v1.1/After-the-Last-Change.html)，用浏览器打开后点顶部的“互动演算”。如果已下载整个仓库，可以直接打开 [index.html](index.html)。先把滑块从正向拖到反向，再切换到阶跃规律。试着只用红灯总概率判断哪套规律正在起作用。页面可离线运行，图表显示公式的理论值。

**一个必要的限制**　如果“状态”包括所有能影响未来预测的事实，那么依赖已等待时长的规律就引入了状态差别。反例用来识别这项额外假设。它没有证明现实宇宙能暂停，更没有给出“时间存在的概率”。

## 复算

在此目录中使用 Python 3.9 或更高版本。只需标准库，无需联网或下载数据。

```sh
python reproduce.py --check
python -m unittest -v
python reproduce.py
```

前两条命令分别核对随附结果和运行 11 项测试，最后一条把结果写到标准输出。三条命令都不会改写 [results.json](results.json)。

| 核验 | 可复查的输出 |
| --- | --- |
| 60 年与 59 年日历 | 59 行可见记录相同。三地计数为 40、45、48 |
| 不限关联的上界，式（3） | 枚举 33,618 张联合表，覆盖 3,016 组边缘条件，全部一致 |
| 近似无记忆条件，式（6） | 检查 2,976 张构造表。另用小网格直接穷举并比较 |
| 概率与校准 | 检查红蓝灯两类概率、时间轴积分、总变差和二项分布尾概率 |

[reproduce.py](reproduce.py) 实现公式和枚举。[test_reproduce.py](test_reproduce.py) 包含独立检查。分母为 12 的枚举覆盖 1 至 4 列、列和为正的两行表。附录的构造检查使用分母为 9 的边缘概率，误差上限取 0、1/20、1/4 和 1。程序的复算范围是数值结果。连续空间上的证明见正文。

## 版本与引用

v1.1 明确了式（4）中等待时长的取值范围、等概率分组的条件及校准检验的前提。三项命题的结论与数值结果保持不变。

引用时可用《最后一次变化之后，时间还在流逝吗？——无变化区间的时长、记录与可辨识性》，研究预印本 v1.1，2026 年 12 月 13 日。[固定版本与下载](https://github.com/gggfg18/after-the-last-change/releases/tag/v1.1)

## 研究状态

本项目是一篇物理学基础与时间哲学方向的理论预印本，未经同行评审。全文列有 22 项参考文献。没有新采集的宇宙观测或实验数据。研究问题由提问者提出，文献检索、论证、写作、代码和校验有生成式 AI 参与。

欢迎提出反例。最有价值的反驳应当说明允许哪些观测、哪两种模型给出不同预测，以及差异来自哪条物理假设。
