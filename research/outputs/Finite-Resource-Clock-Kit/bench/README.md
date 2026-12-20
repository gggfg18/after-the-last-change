# 主机等待时间与独立跳转仿真

留存运行 series01。先用单调时钟采 64 对实际等待时间，之后才抽标签并离线生成随机路径。各批的 64 条路径共用同一对可选时长，标签和路径分别使用独立随机流。每条只在所选时间读取末态一次。判别器看不到等待时长。数据类型为 emulated。

| 记录项 | 值 |
| --- | --- |
| 计划 SHA-256 | 80a7f520c9df83c253b619f5d29443cfdd72a5a8a6551c24e6073087aae3b070 |
| 采集设计 SHA-256 | fd2c82bd8582f3562869aeb48503068da082e7e263f79b4e7411550d3559e86f |
| 短档 | 0.100000000 至 0.100005200 秒，1,989 / 2,083 |
| 长档 | 2.000000000 至 2.000234100 秒，1,924 / 2,013 |
| 合计 | 3,913 / 4,096，95.5322265625% |

两项确认性阈值为 3775 和 3764 个正确答案，比较最有利的两态钟及 91%。见 [评估报告](series01/report.json)。条件给定独立时间表时，试次的随机流相互独立；各试次成功率不必相同。用同一上界作二项尾控制。事后计算的 [功效](series01/power.json) 同时包含名义方案、纯时间窗和指定保守情景。[多状态检验](series01/dimension.json) 与 [分类练习](../learning/README.md) 是事后演示。

在本目录重放

~~~console
python -B capture.py replay --run series01
~~~

另起新试验需先创建一个全新空目录 trial，再执行

~~~console
python -B ../experiment/preregister.py --out trial/plan.json --n 4096 --source emulated --short-window 0.09 0.11 --long-window 1.99 2.01
python -B capture.py freeze --run trial
python -B capture.py record --run trial
python -B capture.py replay --run trial
python -B ../experiment/evaluate.py --plan trial/plan.json --csv trial/trials.csv --out trial/report.json --plan-sha256 HASH
~~~

HASH 要替换成第一条命令得到并事先保存的摘要。采集约 128 秒。任意一次时刻出界都使确认性分析无效，即使没有抽到这次读数也如此。不得删掉异常值后继续宣称原计划有效。跨 Python 版本重放时应核对伪随机数实现，留存环境见 series01/environment.json。这里使用本地事先固定的文件，不是外部登记。
