# 四态反例补篇 · 有理数参数与时间扰动

[阅读补篇](supplement.zh-CN.md)　·　[下载 PDF](https://github.com/gggfg18/after-the-last-change/releases/download/rational-clock-v1/Rational-Clock-Certificate.pdf)　·　[离线 HTML](https://github.com/gggfg18/after-the-last-change/releases/download/rational-clock-v1/Rational-Clock-Certificate.html)　·　[完整复算包](https://github.com/gggfg18/after-the-last-change/releases/download/rational-clock-v1/Rational-Clock-Certificate-Checks.zip)

[原猜想](../CONJECTURE.md)问，至少需要多少初始自由能，才能用更多状态严格超过最佳两态钟？[第一份四态反例](../counterexample/proof.zh-CN.md)给出了三态钟的统一上界和一个能更早胜出的四态实例。这份补篇给出另一只四态钟，其初态、平衡分布和跳转速率都可以写成整数比。

短等待时间固定为 0.1 秒，长等待时间在 1.999999 至 2.000001 秒之间变化。四态钟的参数和读数规则都保持不变。在预算 0.280744686708 下，四态实例的正确率在整个区间内都超过相应的两态上界。三态钟在预算不超过 0.280776 时仍无法严格胜出。

## 怎样复核

在本目录或解压后的复算包中运行 `python run_all.py`，使用 Python 3.10 或更新版本的标准库。可与[完整记录](results.txt)逐行对照。

| 检查内容 | 文件 |
| --- | --- |
| 三态上界的常数及整个时间区间的速率界 | [three.py](three.py) |
| 补篇的有理数实例、向下取整和时间扰动 | [rational.py](rational.py) |
| 第一份四态实例的谱分解复算 | [certify_spectrum.py](certify_spectrum.py) · [复核说明](spectral-audit.zh-CN.md) · [区间输出](enclosures.txt) |

两只钟的具体参数和预算不同。三态证明对所有允许装置的覆盖仍需逐步审查[原证明第 2 至 7 节](../counterexample/proof.zh-CN.md)和[补篇第 5 节](supplement.zh-CN.md)。以上结果没有确定四态是否达到全体有限状态钟的最低门槛。

## 原件和版本

[本次公开存档](https://github.com/gggfg18/after-the-last-change/releases/tag/rational-clock-v1)保留原始 PDF、HTML 和复算包，原件中“本地研究稿”指成稿时的状态。可用 [SHA-256 清单](SHA256SUMS)核对下载文件。在线稿只调整了发布说明、导航、节号和公式排版。

[原论文 v1.1](https://github.com/gggfg18/after-the-last-change/releases/tag/v1.1)　·　[猜想原文](https://github.com/gggfg18/after-the-last-change/blob/4d66f93374e8f0cd70fc5ec84a89ae44a3dc2d50/CONJECTURE.md)　·　[第一份四态反例原件](https://github.com/gggfg18/after-the-last-change/releases/tag/four-state-v1)

这份研究稿有生成式 AI 参与，未经外部同行评审或完整形式化验证。
