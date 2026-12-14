# 三态够用吗？一个四态反例

**计算机辅助反例 · 2026-12-14 · 未经同行评审**

[在线阅读全文](proof.zh-CN.md)　·　[PDF 原件](https://github.com/gggfg18/after-the-last-change/releases/download/four-state-v1/Four-State-Counterexample.pdf)　·　[离线 HTML](https://github.com/gggfg18/after-the-last-change/releases/download/four-state-v1/Four-State-Counterexample.html)　·　[原稿与复算包](https://github.com/gggfg18/after-the-last-change/releases/download/four-state-v1/Four-State-Counterexample-Checks.zip)

[原猜想](https://github.com/gggfg18/after-the-last-change/blob/4d66f93374e8f0cd70fc5ec84a89ae44a3dc2d50/CONJECTURE.md)问的是资源门槛。若只能读一次钟，在等可能的 0.1 秒与 2 秒之间作判断，为了严格超过同预算的最佳两态钟，增加一个状态是否已经足够？

本文在原模型中得到

```math
b_\infty\le b_4<0.280745<0.280776<b_3.
```

这里的下标限制状态数，预算以热能为单位。四态实例的正确率仅比同预算两态最优值高约 $1.08\times 10^{-12}$ 。证明的另一半要排除所有三态设计，覆盖从零到更高预算的整个区间。四态能否达到所有有限状态钟的最低门槛仍待研究。

## 复核顺序

1. 阅读[原始定义](../CONJECTURE.md)和[证明第 2 至 7 节](proof.zh-CN.md)，核对三态上界对所有平衡分布、跳转速率、初态和判别规则是否成立。
2. 阅读第 8、9 节，用 Python 3.10 或更高版本在本目录或复算包解压目录运行以下命令。仅需标准库，可离线运行。

```sh
python run_all.py
```

| 文件 | 检查范围 |
| --- | --- |
| [constants.py](constants.py) | 三态推导所用的有限常数不等式 |
| [verify4.py](verify4.py) | 用向外舍入的整数区间和级数余项验证四态的成本与正确率 |
| [independent.py](independent.py) | 独立地用泊松均匀化复算四态概率 |
| [results.txt](results.txt) | 保存的运行结果，用于对照 |

上述程序只验证有限计算。一般性论证需要逐步检查，尚未由证明助手完整形式化。

## 原始记录

[公开存档](https://github.com/gggfg18/after-the-last-change/releases/tag/four-state-v1)保留了交付时的三个文件，文件中的“本地”描述指当时的保存状态。[SHA-256 清单](SHA256SUMS)可核对原件。在线正文只调整发布状态、节号、公式排版与导航。原猜想和 [v1.1 论文](https://github.com/gggfg18/after-the-last-change/releases/tag/v1.1) 均按原貌保留。

问题来自对物理记录与时间的讨论，生成式 AI 参与了建模、推导、文稿撰写与程序核验。
