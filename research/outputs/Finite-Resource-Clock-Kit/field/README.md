# 一次电压读数能区分 0.1 秒和 2 秒吗？

在已公开的 25 F 超级电容恒流放电记录中，用 6 只器件校准阈值，再让另外 12 只器件各提供一个末态电压，**12 个判断全部正确**。若所有器件共用同一伏特阈值，则判对 11 个。这个差异说明在这批样本中，额定电压会影响跨器件的阈值选择。

这是一项公开实验数据的回顾性分析。原始测量来自其他研究团队。这里没有新做硬件实验，也没有检验三态马尔可夫模型、初始自由能预算或真实跳数。恒流负载、连续电压和本项目讨论的有限状态时钟属于不同的实验设定。

## 来源和许可

Andreas J. Hanschek、Simon Dusini、Gerald Tatschl、Andrada Horn、Petar Grbovic，2026，[Supercapacitor Discharge Measurements 25F and 50F DUT-Sets，Zenodo v1.0](https://doi.org/10.5281/zenodo.19221698)。配套论文为 [A Standard-Aligned Framework for Voltage-Dependent Supercapacitor Characterization](https://doi.org/10.1109/OJIA.2026.3675690)。使用论文接收后发布的 [GitHub 1.0 版](https://github.com/Hnandreas/Supercapacitor-Discharge-Measurements-25-F-50-F-DUT-Sets-/releases/tag/1.0)，固定到[原始提交](https://github.com/Hnandreas/Supercapacitor-Discharge-Measurements-25-F-50-F-DUT-Sets-/tree/1d887569d1c356e27769436edd79175bef1da7b5/25F)。

原数据及本目录的测量值摘录按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。改动包括选取 25 F 最高电流组、提取表头及两个时刻的原测量值、整理列名和新增哈希。分类、器件分组和结论由此次复算给出，未经原作者背书。

## 如何隔离校准和验证

1. 选取六个品牌各三只器件的 18 条放电记录，每只器件只用文件名含 C_A4 的一条轨迹。根据[原实验说明](https://zenodo.org/records/19221698)，五个品牌额定 3.0 V、放电电流 3.0 A，Würth Elektronik 为 2.7 V、2.7 A。仪器采用 PicoLog 记录电压。
2. 以作者裁切后的记录表头 peak_time 为零点，它与每份文件的首个时间戳相符。分别匹配 0.1、2 秒后的原始行，容许 $10^{-8}$ 秒数字表示误差，不插值。此零点不保证与负载开关的物理触发瞬间完全一致。
3. 每品牌的 DUT1 只用于校准。用末态电压除以设备额定电压，得 $x=V/U_R$。把六条短档比值的平均值和六条长档比值的平均值取中点，得到唯一阈值 $50367797/54000000\approx0.932736981$。低于阈值判长，其余判短。额定电压来自器件规格，分类器看不到本次起始读数、时间戳、品牌、导数或其他采样点。
4. 留出每品牌 DUT2、DUT3。在计算验证成绩前，固定下表中的交替分配方式。每只留出器件的主分析只调用一个读数。时长标签用于离线选取待测行和核对结果，未传入分类器。

| 品牌 | 短档器件 | 电压 V | 长档器件 | 电压 V |
| --- | --- | ---: | --- | ---: |
| Eaton | DUT2 | 2.916615 | DUT3 | 2.698789 |
| Kyocera | DUT3 | 2.915303 | DUT2 | 2.703342 |
| Maxwell | DUT2 | 2.906584 | DUT3 | 2.690224 |
| Sech | DUT3 | 2.911214 | DUT2 | 2.691690 |
| Vishay | DUT2 | 2.894238 | DUT3 | 2.669082 |
| Würth Elektronik | DUT3 | 2.603958 | DUT2 | 2.404458 |

短档、长档分别判对 6/6。以相同校准规则直接使用伏特值，阈值为 2.751847083 V，Würth Elektronik 的短档被误判为长档。另将 12 条留出轨迹各自的两个时刻都送入固定规则，归一化和原伏特值分别判对 24/24、22/24。两时刻共享一次放电，不能将其计成 24 次独立试验。

**来源中的标注冲突。** Würth Elektronik 三份文件名含 C_A4，但表头为 typ=ESR、klass=3。表头电流与原作者说明的最高电流一致，原标记均保留。另作敏感性检查，去掉这三份文件，只保留 typ=C、klass=4 的五个品牌，重新用五条 DUT1 校准，阈值为 0.933828933，十只留出器件判对 10/10。

样本来自同一测量项目，每品牌三只器件来自同一批次。此处按器件隔离，无独立实验室或新批次复测。12/12 是回放计数，不能据此推断未知器件的真实成功率为 100%，也不宜用这个小样本断言归一化普遍更优。

## 复算

在本目录用 Python 3.10 或更新版运行，标准库即可。第一行离线运行，第二行重新读取并验证上游文件。

~~~sh
python -X utf8 -B replay.py
python -X utf8 -B replay.py --fetch
~~~

- [readings.csv](readings.csv) 包括器件、原始分类、额定电压、放电电流、峰值时刻、两个实测时间戳和电压、记录总行数以及每份原 CSV 的 SHA-256。所有时间均为秒，电压为伏特。
- [sources.json](sources.json) 保存固定提交、完整路径、文件字节数与 Git 对象哈希。联网模式只读 18 个小型 CSV，共 4,773,509 字节。先验证长度和 Git 对象哈希，再比对摘录的所有列。原始整包无需下载。
- [replay.py](replay.py) 在判断和比较时使用精确有理数，浮点数仅用于展示。
