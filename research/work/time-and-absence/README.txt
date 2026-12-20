如果宇宙真的停了，它还能离过去越来越远吗？
最后一次变化之后 · 研究续篇

完整自含的细节见 outputs/Time-and-Absence.pdf。网页 outputs/Time-and-Absence.html 可离线打开。
第 6 页可调初始偏差，第 9 页可移动观测锥，第 16 页可调交换脉冲的时刻。
附录 outputs/Stopping-Family.pdf 及同名 HTML 讨论固定装置的维数需求。第 2 页可调整希望精确表示的停止时刻数量。附录使用固定产品初态、固定环境和有符号有界读数的假设，最后一页单独研究预先关联的情况。部分工作语境与尚未证实的连接列在 work/time-and-absence/frontier.md。
附录程序 work/stopping-family/verify.py 分别检查有限矩阵秩、乘子积分、酉嵌入和初始关联。它只验证有限算例中的代数，不能验证关于无限精度的渐近定理。

本地研究稿。未向任何平台发布。前稿保留，正文给出了独立阅读需要的原方程。

复算

建议使用独立的 Python 3.12 环境。解压后在顶层目录运行
python -m pip install sympy==1.14.0 mpmath==1.3.0 numpy
python work/time-and-absence/verify.py
python work/time-and-absence/readout.py
python work/stopping-family/verify.py

verify.py 逐项检查导数、守恒、熵式、海森矩阵、声锥特征行列式、任意反应速率的重构、静态不稳定性以及反德西特反例中的等距和因果方向。还用 250 位工作精度抽查 L 为整数 6 至 20 的样本。总计 46 项代数同一性，包括矩阵的逐个分量。并不等于 46 个独立定理。
readout.py 将两种曲线用 32768 个频率点离散化，直接相乘得到二能级约化密度矩阵，核对交换与不交换的区别。有限网格的结果会周期性重现。无限未来的证明用的是连续谱。
本次运行的输出保留在 algebra.txt 和 readout.txt 中。

排版

网页与 PDF 已生成。若要重建，另安装 Playwright、Chromium、Pillow，并在 PATH 提供 Poppler 的 pdfinfo 与 pdftoppm。
python -m pip install playwright pillow
python -m playwright install chromium
python work/time-and-absence/build.py
python work/stopping-family/build.py
建议有宋体、微软雅黑或 Noto 中文字体。环境差异可能引起换行变化。重建会重写本副本中的网页和 PDF，同时检查页边距、外链数、四种宽度与三个交互控件，并生成检查缩略图。

论证边界

正文区分了精确的模型内解、相邻初值的稳定性、统计读数、实际可用实验、关系性变化与时间的存在。正文引用原理的地方有可点击文献。自构造模型和推论未经同行评议，未主张学术优先权。程序不验证经验真实性、引力与量子的统一、所有可能物质的性质或哲学立场。
