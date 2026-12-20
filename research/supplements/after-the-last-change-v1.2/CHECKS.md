# 如何复核

在解压后的目录执行下列命令。运行使用 Python 3.10 或更新版本及标准库，随附复算不联网。

    python -B run_checks.py

根目录的 reproduce.py、test_reproduce.py 和 results.json 沿用公开 v1.1。新检查从以下位置运行，可以逐项核查。

| 文件 | 对应内容 |
| --- | --- |
| [check_basics.py](checks/records/check_basics.py) | 主文 §9 的半周期分辨、千次测量的置信上限，时变辐射系数不等式，平衡开关与信息下界 |
| [verify.py](checks/sky/verify.py) | 第 04 篇的光子退出、量子场数值积分与星系团测温。见[单独说明](checks/sky/README.md) |
| [check_bound.py](checks/records/check_bound.py) | 第 06 篇的固定记忆、可逆写入、6,000 个多输出通道及读出误差算例 |
| [check_relax.py](checks/records/check_relax.py) | 第 06 篇的 5,000 个双开关随机算例、策略交点、3,000 组同边缘分布验证 |
| [timing_data.py](checks/records/timing_data.py) | 公开波形 A0 的两种取样、首帧误差敏感性和模型诊断 |
| [replicas.py](checks/records/replicas/replicas.py) | 四段相邻波形的固定规则、八块复核、双态模型诊断 |
| [compare.py](checks/records/compare.py) | 仅用 A0 拟合两种自相关曲线，对其余四段逐段计算预测误差。属于事后探索 |

[频率数据的署名、参数和可选联网复核](checks/records/DATA.md)单独列出。程序中的随机数种子固定，输出最后几位可能因平台而异。浮点核验和有限网格枚举仅用于检查推导的实现。所有数据和图表都来自注明的公开测量、公式或明确标出的算例。

离线 HTML 使用浏览器的 MathML 支持显示部分公式。若阅读器排版不佳，可打开同一目录下的 PDF。
