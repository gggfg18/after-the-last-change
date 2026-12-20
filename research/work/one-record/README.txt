没有外部时钟，宇宙能写下一条记录吗？
《最后一次变化之后》本地研究续稿

从 outputs/What-Remains.pdf 读起，这是原稿的第 21–24 页和第 27–28 页，保留原页码。
outputs/Only-One-Universe.pdf 为单次读数补论，配有同名离线交互网页。
outputs/One-Record.pdf 为完整的 28 页文件。内文含可点击的文献链接。
outputs/One-Record.html 可独立离线阅读。第 4、6、12、19、23 页有交互图。

work/one-record/methods.md 补充算法、量子场筛模构造、样本数的最优判决和模型边界。
work/one-record/checks.json 为本次复算结果。layout.txt 为排版检查。
sha256.txt 记录除自身以外所有文件的 SHA-256。

复算只需要 Python、NumPy 和 SciPy。已在 Python 3.12 下运行。
在解压根目录执行 python work/one-record/verify.py
单次读数补论另执行 python work/one-record/single.py 。建议使用 NumPy 2.0 以上。
默认只在终端显示结果，复算不会重新渲染正文。

重新渲染需要 Playwright Python、Chromium、Pillow、命令行上的 pdfinfo 与 pdftoppm，以及中文字体。此次使用 Windows 的浏览器与中文字体环境。其他机器若换行差异太大，自动排版检查会提示。
执行 python work/one-record/build.py 可重建主文 PDF 和 HTML。
执行 python work/one-record/single_build.py 可重建单次读数补论及其数据。
执行 python work/one-record/pack.py 可重新复算、渲染和生成压缩包。
重新生成会更新解压目录内的对应同名文件。请保留原始压缩包以便对照。

没有把绝对零度、热寂、时空终结当成等价概念。所有精确结论都需要对应页面的假设。文件是研究草稿，尚未经过同行评议。
