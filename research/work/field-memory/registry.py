"""Offline searchable proof register. Local links are checked before archiving."""
import os,base64,re,json,html
from pathlib import Path
from markdown_it import MarkdownIt
from playwright.sync_api import sync_playwright
p=Path(__file__).resolve().parent
os.chdir(p)
old=p.parent/'infinite-change'
v2=p.parent/'rare-directions'
v3=p.parent/'lasting-record'
v4=p.parent/'clock-drift'
v5=p.parent/'silent-time'
v6=p.parent/'internal-reader'
v7=p.parent/'update-budget'
v8=p.parent/'late-universe'
v8plus=p.parent/'time-equivalence'
v9=p.parent/'time-from-events'
v10=p.parent/'internal-comparison'
v11=p.parent/'horizon-clock'
v41=p.parent/'local-response'
v41a=p.parent/'autonomous-echo'
v40=p.parent/'internal-witness'
v39=p.parent/'hidden-links'
v38=p.parent/'quiet-order'
v37=p.parent/'history-memory'
v36=p.parent/'finite-events'
v35=p.parent/'event-quotient'
v34=p.parent/'past-law'
v33=p.parent/'selection-law'
v32=p.parent/'through-zero'
v31=p.parent/'rank-time'
v30=p.parent/'trigger-within'
v29=p.parent/'inner-parameter'
v28=p.parent/'micro-past'
v27=p.parent/'last-current'
v26=p.parent/'hidden-time'
v25=p.parent/'no-awakening'
v24=p.parent/'finite-lab'
v23=p.parent/'equilibrium-clock'
v22=p.parent/'inner-observer'
v21=p.parent/'last-distinction'
v20=p.parent/'closed-future'
v19=p.parent/'fading-evidence'
v18=p.parent/'physical-room'
v17=p.parent/'finite-vault'
v16=p.parent/'inside-order'
v15=p.parent/'noisy-gap'
v14=p.parent/'window-time'
v13=p.parent/'future-information'
v12=p.parent/'finite-history'
out=p.parents[1]/'outputs';out.mkdir(exist_ok=True)
catalog=[('FM','场的记忆','current',72),('AF','自治回声补注','current',9),('LR','局部场与时间','current',54),('IW','内部见证','current',67),('HL','空间与时差','current',67),('QO','静止与因果','current',67),('HM','历史与记录','current',76),('FE','有限分辨','current',73),('EV','事件与压缩','current',86),('AP','不同过去','current',85),('SL','恢复条件','current',81),('CZ','停住以后','current',68),('DG','时间方向','current',73),('AC','静止与后继','current',98),('RT','只剩先后','current',77),('QM','量子与静止','current',76),('JE','最后的电流','current',63),('HT','看不见的变化','current',72),('NR','静止与重启','current',69),('LC','静止的未来','current',68),('EQ','平衡与变化','current',79),('B','内置观察者','current',73),('A','最后一条记录','current',99),('O','一次启动以后','current',68),('I','越微弱的证据','current',57),('H','还能存下多少时间','current',49),('G','有限装置能记多久','current',48),('F','内部的记录','current',73),('E','最后一只钟','current',87),('D','等待与探测窗口','current',92),('Q','未来与日期','current',59),('J','有限记忆与无限历史','current',53),('M','膨胀中的钟','current',39),('P','记录者与时间','current',59),('Z','从变化找时间','current',60),('Y','时长的等价','current',14),('X','宇宙还分得清多久吗','current',80),('W','谁来触发下一次','current',66),('V','谁能认出最后一次','current',58),('U','变化能消失吗','current',44),('T','等待与读数','current',44),('S','记录与时间','current',30),('N','方向与活动','current',44),('C','零度与宇宙','previous-cosmos',10),('K','有限时钟','previous-clock',18),('R','记录与终止','previous-record',37),('L','回归与几何','previous-late',55)]
md=MarkdownIt('commonmark',{'html':False}).enable('table')
def read(f):return Path(f).read_text('utf8')
def math(m):
    s=m[0];display=s.startswith('$$')
    e='div' if display else 'span'
    return '<'+e+' class="math">'+html.escape(s.strip('$').strip())+'</'+e+'>'
def render(s):
    ms=[]
    def sub(m):
        ms.append(math(m))
        return 'FORMULA'+str(len(ms)-1)+'Z'
    v=md.render(re.sub(r'\$\$[\s\S]*?\$\$|\$[^$\n]+\$',sub,s))
    v=re.sub(r'FORMULA(\d+)Z',lambda m:ms[int(m[1])],v)
    return re.sub(r'<p>(<div class="math">.*?</div>)\s*</p>',r'\1',v,flags=re.S)
kp=old/'package/dist'
def inline(m):
    raw=(kp/m[1]).read_bytes()
    return 'src:url(data:font/woff2;base64,'+base64.b64encode(raw).decode()+') format("woff2")'
css=re.sub(r'src:url\(([^)]+\.woff2)\)[^}]+',inline,read(kp/'katex.min.css'))
doc="""<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>时间与变化 · 已证命题清单</title><style>"""+css+"""
*{box-sizing:border-box}body{margin:0;color:#142c3b;background:#f4f6f4;font:16px/1.84 'Microsoft YaHei',sans-serif}
header{background:#102f41;color:white;padding:38px max(calc(50% - 490px),5%)}h1,h2{font-family:'Noto Serif SC',SimSun,serif;line-height:1.4}
h1{font-size:clamp(27px,5vw,39px);margin:10px 0}header p{margin:6px 0 12px;max-width:810px}small{color:#badeda;letter-spacing:2px}
header a{color:#ffe5ae;white-space:nowrap;display:inline-block}a{color:#076256;text-underline-offset:4px}header a{margin-right:15px}header h1{text-wrap:balance}
nav{background:#fff;border-bottom:1px solid #c4d4d6;position:sticky;top:0;z-index:3;padding:12px 5%}
.row,main{max-width:980px;margin:0 auto}.row{display:flex;align-items:center;gap:9px;flex-wrap:wrap}
input,button{font:inherit;color:#163d4a;background:#fff;border:1px solid #a5bfc0;border-radius:7px;padding:4px 11px}
input{flex:1;min-width:125px}button{cursor:pointer;font-size:14px}button[aria-pressed=true]{background:#075f57;color:white}
main{padding:12px 0 70px;width:92%}article,details{padding:20px 26px;margin:14px 0;background:white;border:1px solid #d2dfdd;border-radius:8px;overflow-wrap:anywhere;scroll-margin:228px}
summary{cursor:pointer;color:#07554f;font-weight:600}details table{display:block;overflow-x:auto;max-width:100%}h2{font-size:22px;margin:0 0 11px}h2 a{text-decoration:none;margin-right:12px;font:600 16px/1.8 Consolas;color:#a3381d}
p{margin:6px 0}article:target,details:target{border:2px solid #cf6634}.katex{font-size:1.05em}.katex-display{margin:.35em auto}.math{max-width:100%;overflow-x:auto;vertical-align:middle}span.math{display:inline-block}
pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f2f6f6;padding:15px;font:15px/1.65 Consolas,monospace}
details h1{font-size:25px}details h2{margin-top:20px}td,th{padding:6px;border-top:1px solid #bed1d0}table{font-size:14px}
footer{margin:25px auto;color:#425e66}#status{font-weight:600;color:#155660}
@media(max-width:620px){article,details{padding:18px 14px}nav{padding:9px 4%;position:static}article,details{scroll-margin:8px}input{flex-basis:75%}.row{gap:5px}button{font-size:13px;padding:3px 8px}h2{font-size:19px}header{padding-block:25px}header p{font-size:14px}}
</style></head><body><header><small>最后一次变化之后　 /　研究索引　·　42</small>
<h1>时间与变化 · 2896 条研究记录</h1>
<p>收录已给出条件证明、构造或反例的结论。K01、K02 明确记录了旧猜想被推翻。每条都有引用编号，需连同条件使用。清单没有把物理假设当成观测事实。</p>
<a href="Field-Memory-v42.html">本版导读 ↗</a><a href="#FM03">场</a><a href="#FM11">引力</a><a href="#FM19">查询</a><a href="#FM32">常移</a><a href="#FM41">探头</a><a href="#FM49">局部年龄</a><a href="#FM61">统一尺度</a><a href="#FM68">核心结论</a><a href="#AF07">上版补注</a><a href="#LC32">勘误</a><a href="Local-Response-v41.html">上版导读 ↗</a>
</header><nav><div class="row"><input aria-label="搜索命题" placeholder="输入编号或关键词" id="query">
<button data-cat="*" aria-pressed="true">全部</button>"""
for c,label,f,n in catalog:doc+=f'<button data-cat="{c}" aria-pressed="false">{label}</button>'
doc+='</div></nav><main><p id="status" aria-live="polite"></p><details id="changes"><summary>重返旧问题时，这轮增加了什么？</summary><p>第四十二版 FM01–72，增加空间传播、半经典配平、局部读区和日期尺度定理。补注 AF01–09 保留。</p><p>第四十一版 LR01–54。撤去全局正能量，分析哪类局部响应构成正标尺，哪类资料恢复几何，哪些条件仍依赖标定和控制。</p><p>第四十版 IW01–67。检查全面关联冻结的动力学条件，撤去外部交付的关联表，计算一份场态的读出与扰动，构造无外部开关的条件写入。见 IW07、IW16、IW25、IW33、IW38、IW50、IW64–65。</p><p>第三十九版 HL01–67。撤掉因果表，检验空间图样和跨事件零表分别能恢复什么。取回因果序时另给尖锐误差界。见 HL07、HL15、HL30、HL44、HL49、HL59 和 HL65–67。</p><p>第三十八版 QO01–67。用静态圆柱的因果关系重建层号，检验首片标记数、过去切口、覆盖空间和扰动物质。见 QO07、QO21、QO27、QO32、QO53 和 QO65。清单含定义、证明、反例与未决问题。</p><h3>第三十七版</h3><p>第三十七版 HM01–76。检验反复写入、过去的证据、强制相同的未来信号、累计更新和日期日程。入口 HM35、HM43、HM49、HM51、HM61、HM63、HM75。包括定义、证明、反例和未决问题。</p><h3>第三十六版</h3><p>第三十六版 FE01–73。对旧五场解求末值与实际可达的误差界。另在闭合物质中加入比较记录器、持续接收场和带反作用的慢转动。局部预算的充要条件见 FE56–59，完整过去与完整规律的区别见 FE61–65。记录含定义、条件证明、文献说明和开放问题。</p><h3>第三十五版</h3><p>第三十五版 EV01–86。双向传播、同一事件的物质检验与压缩的边界。重点见 EV13、EV23、EV39、EV48、EV70、EV72、EV85。清单包括证明、反例、定义和限制，不是独立定理总数。未经独立同行评审。</p><h3>第三十四版</h3><p>第三十四版 AP01–85。不同过去、三轴不等、局部拼接与唯一接合。重点见 AP03、AP32、AP62、AP63、AP80–85。清单含条件定理、反例、定义和解释界限，研究稿未做独立同行评审。</p><h3>第三十三版</h3><p>第三十三版 SL01–81。新增局部规律、连续性检验、恢复条件分类与唯一性构造。先读 SL03、SL05、SL14、SL25、SL40、SL64、SL81。条件性研究，未作同行评审。旧勘误详见 LC32、SL08。</p><h3>第三十二版</h3><p>第三十二版 CZ01–68。撤去正规逼近，保留同一物质方程及过去。先读 CZ03、CZ05、CZ41、CZ58、CZ65、CZ68。最大性要求和事件认同规则须另列。清单含定义、反例、证明与解释边界，未经独立同行评审。</p><h3>第三十一版</h3><p>第三十一版 DG01–73。先读 DG02–06、DG38、DG42、DG46、DG63、DG73。允许四标架退化的理论比普通广义相对论有更多候选，不能把两类解的结论随意移用。目录含定义、引用、反例、证明与边界，未作学术首创认定。研究稿未经独立同行评审。</p><h3>第三十版</h3><p>第三十版 AC01–98。建议先读 AC44–47、AC77–93。AC94–98 复核第 28 版并增补扰动证明。连续停止只有边界，未必有最后一个变化时刻。早期定理与本版引用的已知结果不重复计作新发现。清单含定义、定理、反例及适用范围。研究稿未经独立同行评审。</p><h3>第二十九版</h3><p>第二十九版 RT01–77。撤掉经典时空，检验有限等待、量子化尺度、内部标量、两份读数、正则极限和裸顺序。主线从 RT04、RT10 读到 RT67–77。不同模型之间只作条件比较，不将模型差异当作同一套定律分叉。研究稿未经独立同行评审。</p><h3>第二十八版</h3><p>第二十八版 QM01–QM76。主线见 QM39、QM43、QM51、QM65、QM68、QM73、QM76。A–D 与 F 检验各自闭合系统中的微观或局部状态，E、G、H 回到同一几何下的半经典引力。所有结果须连同所在模型阅读，尚未经过独立同行评审。</p><h3>第二十七版</h3><p>第二十七版 JE01–JE63。先读 JE22、JE31、JE35、JE47、JE52、JE59、JE62。不同介质的构造分别标明了所用的物质律，只有 G 篇等明确的同律比较检验同一过去的分叉。记录包括假设、推导、例子和问题边界，尚未经过独立同行评审。</p><h3>第二十六版</h3><p>第二十六版 HT01–HT72。先读 HT06、HT24、HT30、HT39、HT43、HT56、HT64、HT68、HT72。不同介质各自有固定的物质律。章节字母只在本版有效。均为本地条件推导，尚未经过独立同行评审。</p><h3>第二十五版</h3><p>第二十五版主线 NR01–NR54，几何附录 NR55–NR69。新增任意空间扰动形状的同初值比较、非均匀历史、局部重启、反向速率临界与固有年龄。先看 NR35、NR36、NR41、NR46、NR49、NR53、NR54。均为本地条件推导，未经过独立同行评审。</p><h3>第二十四版</h3><p>第二十四版主线 LC01–LC36，另存技术附录 LC37–LC68。先读 LC10、LC12、LC23、LC25、LC27、LC31。F40、E02、I51 的限定见 LC32。本版各篇中的本地章节号应按篇名辨认，对外引用请使用 LC 编号。各本地章节仅给出条件推导和核验，未经过独立同行评审。</p><h3>第二十三版</h3><p>第二十三版新增 EQ01–EQ79。先看 EQ02、EQ12、EQ42、EQ43、EQ58、EQ63、EQ77–EQ79。每篇的标题字母独立编号，例如本版 B2 对应 EQ12，旧索引 B02 仍指第二十二版。记录包含定义、界、条件证明和待审推导。</p><h3>第二十二版</h3><p>第二十二版新增 B01–B73。建议先读 B66、B68–B73，再看 B23–B36 的具体宇宙模型。B01–B22、B49–B59 说明如何把观察者放进装置。B37–B48 解上一版的有限窗口问题。编号涵盖定义、条件证明、反例与待审推导。</p><h3>第二十一版</h3><p>第二十一版新增 A01–A99。建议先读 A80–A91 的复查定理。A92–A99 研究只能在有限表中选时的情况。再读 A54–A79，了解最后一条记录的能量和空间代价。A01–A26 研究两份记录和多次核验。A27–A53 为两组前沿推导，需独立复核。编号包含定义、证明、反例和待审结果。</p><h3>第二十版</h3><p>第二十版新增 O01–O68。O01–O08 研究两份自主记录。O09–O20 研究光滑流。O21–O33 检验局部写入。O34–O47 区分连续读取和自由演化。O48–O59 给出截止日期的能量代价。O60–O68 是矩阵渐近的独立待审推导。编号包括定义、条件证明、反例及待审结果，不代表同样多的独立定理。</p><h3>第十九版</h3><p>第十九版新增 I01–I57。I01–I10 问能谱允许多弱的线索同时存在。I11–I24 算单个量子位。I25–I36 为逐格热写入计价。I37–I46 限制低频脉冲和宇宙红移。I47–I57 移除步号控制，比较封闭更新和不可逆封存。条目含模型、引理、条件证明和反例。</p><h3>第十八版</h3><p>第十八版新增 H01–H49。H01–H09 计算固定能谱上的一次解码。H10–H16 限制视界内的制备。H17–H24 给读者有限的时空窗口。H25–H32 算光腔。H33–H44 从空白开始，在初态均能受限时反复核对一个完成标记，并计算读出具体日期后的能量。H45–H49 固定一台秩一空白装置，检验永久保证的谱条件。各项包括假设、引理、条件定理、应用及反例。</p><h3>第十七版</h3><p>第十七版新增 G01–G48。G01–G12 从空白开始，用有限空间保存结束步号，区分无人照看和反复检查。G13–G22 把能检查多少次算进维数要求。G23–G33 计算一小段连续日期里的误差与记录之外的变化。G34–G42 研究没有最短间隔的查阅。G43–G48 增加独立封存原件，计算逐次核对的代价。条目包括模型、引理、构造、反例与条件定理。</p><h3>第十六版</h3><p>第十六版新增 F01–F73。F37–F47 问只听到一串标签能否在结尾认出结尾。F48–F53、F59–F73 区分一眼、两次和任意多次重读，也区分经典消息和量子叠加。F01–F12、F54–F58 求单向写入与读出扰动的精确约束。F13–F25 检验静态历史与筛选，F26–F36 把开关改成固定近邻作用。编号包含定义、引理、反例和条件性结论，附录中的字母与数字是分节号。</p><h3>第十五版</h3><p>第十五版新增 E01–E87。E73–E82 证明正能量条件下，何种实验能排除等待长度到某一天才永久合并。E42、E43 给出两台单次通道完全相同的钟。E01–E33 研究单钟、噪声与热浴，E34–E54 研究精确遗忘和恢复，E55–E61 把钟放回膨胀场，E62–E72 限制归来后的时间。E83–E87 对比固定格点和最短反应时间。这里的编号是研究记录，包含定义、分步引理和反例。附录中的字母和数字为分节号。</p><h3>第十四版</h3><p>第十四版新增 D01–D92。从 Q57 返回时，允许同时使用等待两边的整段场记录。D60–D64 回答不同长度的等待还能否区分。D01–D54 研究测量本身所需的场能量，D65–D73 计入反馈和期限，D74–D84 合并等待与费用，D85–D92 允许早期保留量子记忆。字母加一位或多位数字的分节号以附录为准，清单编号都用两位数字。</p><h3>第十三版</h3><p>第十三版新增 Q01–Q59，分 A–J 十篇。从 J49–J53 返回实际模型，新增共形标量的整段世界线、静态制备、实际能谱、时变热浴、物质源及量子探头的能量账。E 篇限定等待，G 篇限定探测开销，H 篇引入反馈和纠缠，I 篇研究膨胀率反复起伏时的分界，J 篇把起始日与等待间隔放回同一背景比较。各组内符号独立。这里没有宣称现实宇宙已满足全部条件。</p><h3>第十二版</h3><p>第十二版新增 J01–J53，分 A–I 九篇。先给读者日期，再撤回日期和名单，最后要求机器自行工作。X18 增加在线存储约束，V34 加入任意长历史，M38 增加真实能谱构造，M32 撤去给定平稳参考，M28 从有限记录的信息界推出平稳比较律。编号包括条件、方法、已有结果的应用及反例。尚未经过同行评议。</p><h3>第十一版</h3><p>第十一版接续 A2 所引的 V54、K17、W32 和 P05。把背景的温度、可访问的低能模式、记录触发时刻以及设备的位置分开检验。M01–M39 对应 A–H 八篇。M25 是有外部热环境的模型反例，M36–M39 的反射腔忽略引力反作用。没有从有限能量断言一切变化都会停止。</p><h3>第十版</h3><p>第十版接续 W07、N36、Z01 和 Z57，增加剩余熵产的逆命题、读者容量和一次读取的极限。P12 纠正了固定读头等于固定初态的错误推断。编号包括引用后的推论、构造和反例，未作原创性认定。</p><h3>第九版</h3><p>第九版收录 Z01–Z60。由 R33–R35、L27、T01、L30 和 R37 分别撤去实数时标、维数信息、速度、因果方向及指针校准，新增对精确证明与有限询问的区分。Y03 的无理比结论与 T35 有交叠，Y09 和 Y10 的整数代价及黄金比阶分别见 T36、T37，保留原编号供追溯，不重复计作独立突破。</p><h3>第八版补论</h3><p>第八版补论 Y01–Y14 在 L27 基础上加入所有后续检验，给出三类闭等价关系、最优有限误差界与周期校准代价。</p><h3>第八版</h3><p>第八版新增 X01–X80。X01–X29 从场读数、热链和经典引力分别问有无最后一次。X30–X50 将判别扩大到一生能收到的整片区域。X51–X64 丢掉时间戳，X65–X80 撤去几何对称性，再分三种仪器预算追问短等待是否仍可辨。各篇条件独立。先读 M2、D4、K6、P2 可把握主线。</p><h3>第七版的增量</h3><p>第七版新增 W01–W66。对 V55 去掉外界安排的写入时刻，追问一台自己运行的钟需要多少动作、状态和熵产。对 N14 加入工作记忆与热单元的尺寸限制。换成封闭量子系统，研究仅在末端读一次的条件。对 C06 加入背景光自身的引力和接收器资源限制。各组假设和计价分别见原证明。</p><h3>第六版的增量</h3><p>第六版新增 V01–V58。对 L27 和 U02，把读者放回系统。先判断最后一次能否被认出，再区分相容的概率、可存档的历史与真正读得出的内容，最后放开末次必定存在的假定，给出日期密度的能量代价。最后仅凭可读状态的改写次数推导估计年龄的必要条件。每组的能量账、读取规则与篇内编号各自独立。详见图解第 1、8、17、18 页。</p><h3>第五版的增量</h3><p>第五版新增 U01–U44。由 L27 追问何时物理上能丧失一切可辨等待。T35–T44 的区分能力改由具体的可读算符、复测与能谱推导，再将无限未来截到有限期限，估算精度和维数代价。把主动操作换成被动读取或单纯事件计数，问同一份初态中哪些信息只能靠记忆获得。第 1 至 8 页是主证明，U02、U06、U16 分别给出精确、渐近与有限资源结论。</p><h3>第四版的增量</h3><p>第四版新增 T01–T44。由 S22–S30 的精确定时改为只靠不同物理量的比值，得到时长积分、有限精度反例与恢复条件。再分别限制读数次数、仪器漂移和采样偏差。将 S12 的时间反演条件改成允许速度标签，再定量考察普通非平衡记录的代价。对 R33–R34 增加近似误差、无限状态与两种不同的极限次序，给出 W1–W10，包括稳定加法和只读一次的精确命中率。各篇同名的符号与篇内编号只在该篇有效。</p><h3>第三版的增量</h3><p>第三版新增 S01–S30。把 N44 的首次报告分成平均计数和最短时限两项，加入事件间隔和谱分析得 S01–S05。从 N38 的发送改成有接收器的联合系统，增加保存、读出和年龄估计，得 S06–S12。对 L27 的内部等价问题，限定按先后接收，再加入参考信号，得到 S13–S21。S22–S24 对 S14 加入场方程和可控制的回光实验。S25–S30 在同一系统加入一种物理场，得到最少读数和误差限。</p><h3>第二版的增量</h3><p>第二版新增 N21–N44。N20 中熵产线性下界需要共同的占据下界。撤去这一条件，用固定截止时间的倒放估计、稀有通道的四态反例和按计数截止的活动界，得到 N21–N32。对固定速率另用谱测度给出 N33–N35。把关注点从录像转向机器自己，分定时读数、选择日期和按事件发信三种条件得 N36–N38。允许报告有误，进一步计算可信报告的最大比例和所需物理状态数，见 N39–N42。N43–N44 再要求收到的第一份报告也可信。</p><h3>第一版的增量</h3><p>R01、L07 已经给出独立闪光的反例与条件概率判据。本轮 N01–N05 从能量、鞍点和热史出发，确定哪些无向边会无限次走过，并算出三态例子的严格概率区间。</p><p>K05 对一次末态判别给出限制。N06–N07 改为整部录像或精确计数。L51 的耦合常数改变量没有计入热成本，N08–N14 分开核算净功、最坏电池容量与排熵。C06 的被动收光改为有时限的主动通信，见 N15–N17。</p><p>N10 先规定时刻，N18–N19 撤去排程，检查一条轨迹上真实发生的各次相位变化。N20 又撤去详细平衡，用熵产和计数边的占据概率控制方向误差。全部结论保留模型条件。修改物理假设时请先查原证明。</p></details><details id="models"><summary>查阅前先看模型定义和引用边界</summary>'
for c,label,f,n in catalog:
    if c=='K':doc+=render(read(old/(f+'.md')).split('## 一')[0].split('**共同模型。**')[-1])
doc+='<p>K 组未特别说明时使用上面的假设。其他分组符号互相独立。点击每条标题左侧的编号可复制页内位置。本轮证明在本页下方，其他原文链接使用工作区的相对路径。移动文件时请保留压缩包内的目录层次。</p></details>'
sources=set();refs=0;records=[]
appendices={"moving-proof":"第四十二版　A　几何静止时，消息能留下来吗","balance-sphere":"第四十二版　B　把发送和写入的能量都算进引力","passing-signal":"第四十二版　C　消息先到哪里，什么时候写进第三个场","late-mark":"第四十二版　D　一份场态，任意晚的一次查询","separate-sites":"第四十二版　E　两个地方能各自留下证据吗","choice-of-zero":"第四十二版　F　给场换一个零点会怎样","probe-copy-energy":"第四十二版　G　消息已经写好，另抄一份要多少能量","almost-zero":"第四十二版　H　极小的恢复力能不能忽略","age-threshold":"第四十二版　I　越晚越难分清一秒，能算时间停止吗","time-window":"第四十二版　J　多看多久，局限会解除","scale-law":"第四十二版　K　缩小范围或逼近全局，怎样影响精度","no-final-moment":"第四十二版　L　如果把一切形成区别的可能也拿走","autonomous-echo":"第四十一版补注　四个内部指针","near-change":"第四十一版　A　为什么每一小段都还有区别","measure-order":"第四十一版　B　只给先后和响应，能得到多长","field-metric":"第四十一版　C　用两种位置的场恢复固有时","single-spread":"第四十一版　D　只许原位重复同一形状","event-chart":"第四十一版　E　连钟面、切片和坐标都拿走","variable-gain":"第四十一版　F　标尺会变，能否分清永恒与终结","smooth-echo":"第四十一版　G　一份未知场，两种等待","binary-law":"第四十一版　H　只保留是或否，还能知道多少","lasting-limit":"第四十一版　I　问题推进到哪一步",'after-silence':'第四十版　A　静止以后，宇宙还能给自己作证吗','unchanged-law':'第四十版　B　微观定律能否允许一次彻底冻结','energy-after':'第四十版　C　封闭的正能量系统能走到这一步吗','local-silence':'第四十版　D　小区域里能无扰动地取出证据吗','one-universe':'第四十版　E　一份宇宙里的相位能读多准','unread-orbit':'第四十版　F　能保住两个答案，能保住所有答案吗','equal-weights':'第四十版　G　同一张关联表能否决定有没有入口','copy-within':'第四十版　H　整体静止时，两份记录能否自己写成','weak-register':'第四十版　I　容许一点扰动，究竟能读出多少','last-evidence-law':'第四十版　J　物理上还能不能有下一刻','spatial-time':'第三十九版　A　静止的宇宙能靠关联定时吗','spatial-only':'第三十九版　B　只有空间关系时，时间还剩多少','pair-compass':'第三十九版　C　给回因果关系，两处之间的差别够不够','correlation-scale':'第三十九版　D　看不准的关系表还能用来定时吗','frozen-colors':'第三十九版　E　静止以前，物质怎样留下空间图样','harmonic-map':'第三十九版　F　有限阶局部证据能遗漏什么','quiet-quantum':'第三十九版　G　每个小区域完全相同，整体还能有差别','tube-threshold':'第三十九版　H　要看多大、多久才能发现关联','zero-diamonds':'第三十九版　I　不给时钟和因果顺序，能算出日期吗','order-from-pairs':'第三十九版　J　能恢复日期，还缺什么才能叫作流逝','quiet-geometry':'第三十八版　A　静止以后，凭什么说还有下一刻','light-layers':'第三十八版　B　谁能到达谁，能数出多少个以后','cone-symmetry':'第三十八版　C　同一层里，哪些区别还在','three-anchors':'第三十八版　D　多少过去足以选定时标','past-caps':'第三十八版　E　静止以前的两次事件够不够','real-disturbance':'第三十八版　F　每轮都有干扰，记录能否保住','fading-coupling':'第三十八版　G　让同一套方程容纳微弱的恢复力','signal-persists':'第三十八版　H　记录消失后，信号还会继续吗','frozen-readings':'第三十八版　I　所有局部读数都平静以后','remaining-time':'第三十八版　J　当最后一种关系也被拿走','past-meaning':'第三十七版　A　宇宙忘了过去，时间还剩什么','reversible-trace':'第三十七版　B　当前读数覆盖了，过去还能找回来吗','lift-action':'第三十七版　C　把记录的运动写进同一份物质作用量','lift-stability':'第三十七版　D　接收物质稍有偏差，整套运动还能持续吗','actual-comparison':'第三十七版　E　把上次的值留到下一次，真的能比较吗','shift-history':'第三十七版　F　从此信号完全一样，怎样认出不同的昨天','count-evidence':'第三十七版　G　眼前的记忆能自己证明来历吗','physical-cost':'第三十七版　H　把次数也写进物质，要多付什么代价','dates-without-clock':'第三十七版　I　数得清每一圈，能否知道宇宙多大了','time-without-archive':'第三十七版　J　把“发生过”与“能证明发生过”分开','what-remains':'第三十六版　A　读数不再变，后来还会发生什么','marker-asymptotic':'第三十六版　B　四个标记会不会一起消失','marker-tuning':'第三十六版　C　能不能让标记的末值恰好为零','local-resolution':'第三十六版　D　从一个地点出发，还能分清多远、多久','two-readings':'第三十六版　E　谁来比较两次读数，又把结果放在哪里','finite-travel':'第三十六版　F　哪些物质终会失去固定幅度的变化','turning-field':'第三十六版　G　变化任意慢，仍能一再转到另一边','weighted-budget':'第三十六版　H　给物质资源加上哪条限制才够','limit-test':'第三十六版　I　同样的过去，后来还能给出相反答案吗','coupled-receiver':'第三十六版　J　把接收器一直连着，转动还能继续吗','event-content':'第三十五版　A　静止的这一段，能算成一个事件吗','causal-fold':'第三十五版　B　压掉静止带，哪些路还走得通','material-fold':'第三十五版　C　把物质送过停带，另一边能读出什么','presymplectic-fold':'第三十五版　D　把预辛配对为零的变化认作同一件事，会丢掉什么','shared-order':'第三十五版　E　两份历史能否放到同一张连续时间表上','form-observation':'第三十五版　F　哪些量一定看不出停带，哪些量却能','torsion-message':'第三十五版　G　内部绕了一圈，能不能在正常时空里留下记录','memory-action':'第三十五版　H　旧场完全静止时，新增物质靠什么传出区别','outgoing-data':'第三十五版　I　给定不规则的停带，能传出哪些空间记录','curvature-branch':'第三十五版　J　能否让停带里的区别直接改变后来的时空','regular-response':'第三十五版　K　何时能保证压缩不改变物理预测','finite-markers':'第三十五版　L　把四个空间标记的引力也算进去','overview':'第三十四版　A　换一段过去，宇宙还会再动吗','family':'第三十四版　B　改变反弹半径、物质通量和接近停点的方式','development':'第三十四版　C　不借球面对称性，如何认出停带另一边的解','anisotropy':'第三十四版　D　三条轴伸展得不一样时，能否把时间真正接下去','momentum':'第三十四版　E　不指定反弹时的物质数值，怎样要求再次活动','mirror-point':'第三十四版　F　单点上的反转检验，究竟多要求了什么','reflection':'第三十四版　G　要求宇宙自身有反演对称，能否选定唯一未来','phase-locality':'第三十四版　H　如果允许在许多阶段停下，局部规则还能保证永远继续吗','uniform':'第三十四版　I　给定同一段过去，什么时候只有一个未来','smooth-selection':'第三十四版　J　撤去反演要求后，能否自然地选出唯一的立即恢复历史','outcomes':'第三十三版　A　什么规律能让宇宙必然再次变化','local-closure':'第三十三版　B　再加一条连续的场方程，能选定哪种未来','prefix':'第三十三版　C　即便放弃连续性，局部规则还缺什么','hausdorff':'第三十三版　D　为什么每份最大历史都可能给出相同的连续读数','saturation':'第三十三版　E　只在降秩处检查一个物质量，能否迫使活动恢复','allowed':'第三十三版　F　哪些物质取值能让一次停止维持到永远','unique':'第三十三版　G　从一种结局到唯一一份历史','compression':'第三十三版　H　无穷次不规则停顿究竟能否平滑接过去','terminal':'第三十三版　I　什么时候每一份最大历史都能累计无限长','lift':'第三十三版　J　用光滑的辅助方程选出一条历史','fork':'第三十二版　A　如果再也不会有变化，谁来判定这个“再也”','split':'第三十二版　B　停住后还有哪些场能变化','restart-local':'第三十二版　C　任意一段过去之后，短时重启就足够','curvature':'第三十二版　D　不靠正规逼近，怎样把曲率穿过停带','defect':'第三十二版　E　会不会从静止处凭空长出一片不同的宇宙','mother':'第三十二版　F　相同的完整过去还能接出多少未来','hidden-mode':'第三十二版　G　两次变化之间能留下什么证据','permanent':'第三十二版　H　永远没有类时方向，也可以是一份最大历史吗','exit-ray':'第三十二版　I　怎样检查所有可能的出口','identity':'第三十一版　A　没有变化以后，还凭什么说有两个时刻','torsion':'第三十一版　B　没有类时方向，场还能不能变','maximal':'第三十一版　C　把无限远压到有限坐标，能给宇宙接上一块新区域吗','matter':'第三十一版　D　没有固有时的那一段，物质能留下痕迹吗','scalar-world':'第三十一版　E　把引力、物质和停点放进同一组方程','endpoints':'第三十一版　F　怎样分辨停点、截断和真正不可延拓','orbit':'第三十一版　G　同一条历史，能靠平滑换坐标逼近多少种结局','limits':'第三十一版　H　不再要求各地同时停下','one-place':'第三十一版　I　只剩一个地方永远停住，会怎样','ring':'第三十版　A　把两次测量和两份记忆装进同一条量子圆环','line':'第三十版　B　让同一次入射自己触发两次测量','alarm':'第三十版　C　没有时间戳，只留下有没有翻转的一位记录','frozen-lab':'第三十版　D　跨过一段真正的静止，能留下多长的记录','scatter-test':'第三十版　E　一台没有日期表的装置能检验全部等待吗','smooth-test':'第三十版　F　把点耦合摊开，告警判据还成立吗','loop':'第三十版　G　一个固定的回路，能否自己试遍无穷多种等待','restart':'第三十版　H　静止了任意久，能不能自己重新开始','no-clock':'第三十版　I　连时间参数都拿掉，方程还能说什么','lapse':'第二十九版　A　拿走外部钟以后，停了多久','half-sphere':'第二十九版　B　把空间大小也量子化以后，还剩怎样的间隔','two-dials':'第二十九版　C　两根不再同时归零的指针，能给宇宙定年吗','positive-volume':'第二十九版　D　标量钟的读数有上限，量子几何会停住吗','transport-edge':'第二十九版　E　一个真正会停下的经典分支，能原样量子化吗','one-energy':'第二十九版　F　让所有关系读数一起失去差别，需要改动什么','missing-segment':'第二十九版　G　越来越小的停点，能否在极限中直接删掉','bare-order':'第二十九版　H　假如最后只剩下先后','joint-time':'第二十八版　A　各部分都不再变，过去的差别去了哪里','lattice-stop':'第二十八版　B　无限多个量子格点，能让一个位置彻底停下来吗','oscillator-wave':'第二十八版　C　一个量子部件能否真的从此停下','outgoing':'第二十八版　D　每个房间都安静了，整个宇宙还在变吗','trace-gravity':'第二十八版　E　有一整套量子场时，宇宙能否曾经膨胀又彻底静止','global-phase':'第二十八版　F　每次少看一个粒子，能否错过宇宙的全部变化','hybrid-rest':'第二十八版　G　把会停止的物质放回来，量子场会阻止它吗','two-events':'第二十八版　H　每一天的完整量子态都相同，两天之间还剩什么','joule':'第二十七版　A　物质能把最后一点电磁能全部吸收吗','damping':'第二十七版　B　吸收得再慢，最后一次变化会发生吗','absorption':'第二十七版　C　把最后的场能交给同一个宇宙里的物质','inertia':'第二十七版　D　整个宇宙的电场和磁场同时归零，下一刻会怎样','phase-selection':'第二十七版　E　同样多的能量，为什么有的能耗尽，有的永远耗不尽','stored':'第二十七版　F　当电荷也留下来，电场能不能和宇宙一起停住','late-split':'第二十七版　G　连全部过去都相同，还能有两种结局吗','when-over':'第二十七版　H　什么时候才真正失去了继续变化的可能','heat-proof':'第二十六版　A　有热流和黏性，静止还会自行打破吗','transport':'第二十六版　B　流体能够导热和产生黏性应力，还能彻底停下吗','kinetics':'第二十六版　C　所有动量矩和熵流都静止，粒子分布还能一直改变吗','collisions':'第二十六版　D　有真实碰撞的气体，能在静态宇宙里继续改变吗','spectrum-start':'第二十六版　E　连粒子分布的整个过去都一样，未来还会分叉吗','photons':'第二十六版　F　没有任何统计平均时，静止的宇宙里还能有什么在动','internal-response':'第二十六版　G　如果把接收变化的物质也放进同一个宇宙','static-world':'第二十六版　H　静止宇宙能否留住一点光','no-flow':'第二十五版　A　同一份静止资料会不会自己生出流动','einstein-wave':'第二十五版　B　引力和物质能否一起从静止中重新启动','lumpy-sphere':'第二十五版　C　密度随位置变化的静态宇宙','changing-sphere':'第二十五版　E　一个曾经膨胀、停下后仍有密度梯度的宇宙','local-start':'第二十五版　F　同一份完整过去以后，能否只有一片先变化','last-reaction':'第二十五版　G　一个宇宙有机会走到精确的静止点吗','after-rest':'第二十五版　H　最后一次变化以后，几何里究竟还剩下什么','cone-cover':'第二十五版　D　平直的宇宙，能在连续时空中接下去吗','whole-past':'第二十四版　P　把膨胀结束以前的整段历史固定下来','no-restart':'第二十四版　Q　没有反应唯一性，能否证明它永远静止','two-futures':'第二十四版　S　同一份过去能否接出两个不同的最大未来','meaning':'第二十四版　T　如果连变化的可能性也没有了','static-edge':'第二十四版　V　局部平坦与全局终点','positive-generator':'第二十四版附录　A　总能量有下界时，未来区域还能只进不退吗','actual-instrument':'第二十四版附录　B　换成真的测量仪器，还能读出多少变化','delayed-read':'第二十四版附录　C　实际准备能量能否约束一个很早的读数','modular-depth':'第二十四版附录　D　读数离调查区域的边缘有多远','readout-energy':'第二十三版　I　读头的能量与有限体积','grid-past':'第二十三版　A　平衡中的历史','thermal-branch':'第二十三版　B　热态中可读的分支','label-speed':'第二十三版　C　容许读错的速度界','start-cost':'第二十三版　D　起点标签的精确代价','kept-label':'第二十三版　E　把起点保存在整机内','late-entropy':'第二十三版　F　晚期剩余的资源','boundary-clock':'第二十三版　G　未来区域的高频限制','fold':'第二十三版　H　任意有限关联表','one-start':'第二十二版　A　一次启动和完整记录','energy-reader':'第二十二版　B　先问能量从哪里来','cosmic-lab':'第二十二版　C　德西特实验室','window-price':'第二十二版　D　有限窗口的精确系数','moving-reader':'第二十二版　E　真的等一会儿再查','future-cone':'第二十二版　F　整条未来还剩什么','paired-energy':'第二十一版　A　两份答案的价格','joint-window':'第二十一版　B　多次核验与期限','exact-edge':'第二十一版　C　精确开放的锐界','critical-front':'第二十一版　D　临界查阅速度','charged-record':'第二十一版　E　一个写好标志的能量','recheck-cost':'第二十一版　F　整机方向与期限','repeat-test':'第二十一版　G　变化的可能性','two-ledgers':'第二十版　A　两份记录','smooth-flow':'第二十版　B　从连续初态取数','record-front':'第二十版　C　真空上的写入','branch-stream':'第二十版　D　重复测量的贡献','no-advance':'第二十版　E　禁止提前写入','hilbert-edge':'第二十版　F　谱边缘的两项渐近','faint-memory':'第十九版　A　微弱优势与能谱','weak-quantum':'第十九版　B　一位记忆的不同用法','thermal-writing':'第十九版　C　在热背景中逐位写入','redshift-pulses':'第十九版　D　红移、噪声和接收期限','fixed-writer':'第十九版　E　没有步号提示的写入','energy-code':'第十八版　A　能量有限时一次能读出多少','thermal-horizon':'第十八版　B　无墙的德西特静态区','local-codes':'第十八版　C　给读者有限的时间和空间','cavity':'第十八版　D　光腔的能量与日期','energy-history':'第十八版　E　反复核查与初态能量','archive-law':'第十七版　A　有限装置保存最后一声','queries':'第十七版　B　查阅次数与空间','quiet':'第十七版　C　静止的记录和仍在变化的部分','dense':'第十七版　D　撤掉查阅的最短间隔','witness':'第十七版　E　原始答案可以独立核对时','arrow':'第十六版　A　记录沿一个方向能改变多少','history-input':'第十六版　B　静态剧本和独立输入','local':'第十六版　C　没有日程表的最近邻装置','events':'第十六版　D　如何认出最后一声','cost':'第十六版　E　测量扰动和写入速度','reread':'第十六版　F　同一本档案可以一直读吗','monitor':'第十六版　G　把未知量子态交给内部读者','one-clock':'第十五版　A　一只钟能读出多少','clock-array':'第十五版　B　多只钟与共同噪声','microscopic':'第十五版　C　把热浴放回模型','exact-end':'第十五版　D　等待会被彻底抹去吗','copies':'第十五版　E　独立副本和反馈','surviving':'第十五版　F　始终保留的相位','gap-clock':'第十五版　G　钟与膨胀中的场','echo-time':'第十五版　H　归来以后的时间成本','no-delay':'第十五版　I　两段等待能在未来永久合并吗','sampling':'第十五版　J　格点与最短间隔','prefix-cost':'第十四版　A　前缀场能与触碰窗口','shifted-gates':'第十四版　B　固定窗口的重叠','slow-pulses':'第十四版　C　逐渐放宽的探头','cubic-limit':'第十四版　D　不折减费用的三次方判据','end-price':'第十四版　E　按结束时刻核算净场能','phase-gates':'第十四版　F　三段窗与二次相位','count-pulses':'第十四版　G　临界观测与反馈','thermal-map':'第十四版　H　连续同时驱动','vanishing':'第十四版　I　预算趋零的极限','gap-kernel':'第十四版　J　空白前后的场关联','blank-time':'第十四版　K　两段很长的等待','net-rate':'第十四版　L　按窗末计价的有限期限','priced-gaps':'第十四版　M　带着原有记录回来','pair-scale':'第十四版　N　固定预算下的等待判据','quantum-past':'第十四版　O　量子记忆与两段等待','table-past':'第十四版　P　量子记忆与任意大候选表','worldline':'第十三版　A　一条世界线上的所有场读数','patch-cost':'第十三版　B　静态区域中的制备成本','phase-spectrum':'第十三版　C　封闭能谱与有限日期表','bath-ledger':'第十三版　D　热浴、控制器与外部日程','duration-law':'第十三版　E　未来时窗的长度与信息增长','cosmic-source':'第十三版　F　从引力与物质方程找条件','probe-energy':'第十三版　G　量子探头注入的累计能量','adaptive':'第十三版　H　反馈、复用和纠缠的代价','oscillation':'第十三版　I　从膨胀率的起伏考察信息上限','resolution':'第十三版　J　晚期日期与等待间隔','record-law':'第十二版　I　一生中会猜中多少次','date-info':'第十二版　A　知道日期要多少信息','rolling':'第十二版　B　边发生边记录','branches':'第十二版　C　分支历史与末端记录','wall-time':'第十二版　D　静态球腔的能谱与读数','shortlist':'第十二版　E　先取记录再给候选日期','permutation':'第十二版　F　有限位置与可逆机器','archive':'第十二版　G　从现在读回整段过去','autonomous-age':'第十二版　H　同一台机器自己生成记录','confinement':'第十一版　A　低能状态与持续降温','quantum':'第十一版　B　量子平衡与红移','cooling':'第十一版　C　冷却背景里的双向阶梯','radiation':'第十一版　D　接收光子的精度','modes':'第十一版　E　越来越多的可用模式','reports':'第十一版　F　不定期报告和静态区域','forward':'第十一版　G　只做正向平移的资源界','wall':'第十一版　H　视界内的静态腔','future':'第十版　G　日期信息与剩余熵产','visits':'第十版　D　有限记忆与访问次数','speed':'第十版　E　容量与等待时间','fastest':'第十版　F　最快判断需要的状态','equilibrium-reader':'第十版　A　平衡中的读者与首次报告','disturbance':'第十版　B　测量的干扰及相对校准','quantum-reader':'第十版　C　量子记忆与自主停机','snapshot':'第十版　H　速率变化与末态读取','scales':'第十版　I　极长间隔的采样条件','finite-rate':'第十版　E7　有限机器的误差','single-history':'J　只给一条历史，不给标准钟','jacobi':'A　从运动轨迹读出时长','order':'B　从无向信号表分出先后','relative':'C　定态中的条件读数','composition':'D　用串接造一把尺','cascade':'E　一段用完还有下一段吗','sampling':'F　没有秒数的转移表','stability':'G　辨认过程需要多少精度','last':'H　还有什么可以叫时间','certificate-time':'I　有限实验能否认出永久沉默',"classification":"Y1–Y5　何时从此再无差别","precision":"Y6–Y10　有误差的等待","periods":"Y11–Y14　校准到有限精度","coupling":"Q　有限作用强度和会走的记忆","locality":"M　每个正常时空点的两次实验","read-energy":"N　两台仪器的能量上界","reset-probe":"O　去掉保持单位算符的条件","peak":"P　途中峰值和操作次数","windows":"A　等待与两次读数","probe":"B　热响应与无穷翻转","vacuum":"C　潮汐与真空几何","late":"D　余生可见区域的判别界","jets":"E　高斯初态的首个不同阶","copies":"F　任意集体测量的代价","tails":"G　相同场矩下仍可判别","energy":"H　只限制能量矩","untimed":"I　从纸带恢复等待和膨胀","weakcurve":"J　极弱膨胀的检测门槛","random-gaps":"K　随机间隔的分布","paperstrip":"L　单条历史的错误比例","branch":"P　容量不足时的最优成功概率","sharpturn":"Z　持续报准且代价低的概率","mirror":"H　九组检验与 65 位下界","exact":"X　任意倍率的长期最小熵产","finitegraph":"Y　有限机器的最小容量","improved":"V　改进有限窗口的达标机器","trigger":"A　拿走外部排程，靠自身跳动知道过了多久","pathlaw":"B　把一整条历史算一次。更强的状态容量下界","tree":"F　同一题目的达标构造。把触发器也计入","retime":"R　从更早和更晚两个日期反推，读准年龄至少要付多少熵产？","asymtree":"G　整机能量不变，仍要付出多少状态容量？","erasures":"E　一个工作比特和不断送来的热单元，能清空多少份新记录？","scale":"Q　纸面上只需五种答案，封闭量子钟能只用五个能级吗？","gears":"D　把外部预排改写换成自己走的相位","thin":"S　能量谱很薄，还能知道自己有多老吗？","jointread":"M　同一只钟能不能读遍未来？一组有限检验的充要条件","horizon":"C　向天空借一只钟，接收器要长到多大？","rewrites":"W　最后改写与年龄估计","verdict":"B　机器自己宣布最后一次","lastreport":"J　误报是否能严格归零","selection":"J 续　按确切日期挑选","calendar":"K　只有大致的日期","dates":"O　没有末次的可能和日期的能量代价","history":"D　任意细分与历史可加","refine":"E　有限细分和三眼反例","deletion":"F　相容的概率与四眼干涉","price":"H　同样的概率和不同的能量","switchboard":"G　恰好翻转一次","readring":"I　读出切换的格子","phasecost":"A　归还相位参照","hold":"C　写入后只读一次","disappear":"A　永久消失与衰减速度","optimal":"J　所需初始能量","duration":"M　有限期限","offset":"V　半步错开的检验","capacity":"Y　期限与精度的乘积","packet":"F　一次波包制备","depth":"D　复测和干预次数","bounds":"H　有误差的两种间隔","pulse":"P　两个误差指数","paths":"Q　相干比较和闭圈","exchange":"E　多份与相关噪声","returns":"B　被动读取的间隔","resource":"G　有限能量与相对年龄",'waiting':'W　所有等待都一样吗','three-fields':'T　三路记录的时间积分','finite-future':'F　有限与无限的共同前史','stable':'V　有界背景与精度','five':'E　五组三路数据','four-blind':'Q　四份记录的两种解释','paired':'P　两路与共同漂移','self-reference':'A　时钟本身的校准','finite-clock':'D　三次、五次、七次','jitter':'J　不准时的触发','age':'B　读方向与记年龄','noise':'I　多少幅度误差会抹去区别','two-samples':'H　两次读数的最坏正确率','field-test':'G　三次读数与有限精度','cosmos':'F　两种宇宙与回光','latch':'B　接收器与年龄','meaning':'C　只看先后顺序','reference':'E　另一只钟','arrival':'A　最少平均计数','faster':'D　缩短时限','joint':'AA　第一盏真正等得到的灯','median':'Y　允许出错后要多少状态','size':'X　全对时的最少状态','tilt':'Z　较低可信度的状态下界','memory-rate':'W　允许部分反向步的报告','memory':'M　它自己还记得吗','hundred':'K　前一百步的分数核算','auto':'P　自治平衡下的两项最优常数','hidden':'U　有隐藏跳动的自治系统','sharp':'V　联合代价和精确常数','budget':'H　任意程序的活动预算','ladder':'L　最优指数与预定时间表','no-drift':'固定截止时刻的方向约束','three':'三态下界','four':'四态反例与单条边','minimal':'J　每次换相都计数','phases':'G　三相均匀占据的反例','switch':'F　双点操作与工作量','floor':'I　从速率比恢复占据下界','dissipation':'E　有限熵产与单向控制','event':'D　事件触发与单条历史','basins':'A1–A8　单调冷却','certificate':'A9　三态概率证书','reset':'B　有限电池','jumps':'固定热浴与有限记忆','entropy':'排熵与复位','photons':'消息与截止时刻'}
def update(m):
    global refs
    ref=m[1]
    if ref.startswith('../../outputs/Proof-Register-v8.html#'):
        return 'href="#'+ref.split('#',1)[1]+'"'
    if ref.startswith(('https:','http:','#')):return m[0]
    f,_,anchor=ref.partition('#')
    target=(base/f).resolve()
    assert target.is_file() and target.is_relative_to(p.parent),ref
    if anchor:assert re.search(r'''id=["']'''+re.escape(anchor)+r'''["']''',read(target)),ref
    refs+=1;sources.add(str(target.relative_to(p.parents[1]).as_posix()))
    if target==v41a/'current.md':return 'href="#proof-autonomous-echo"'
    if target.stem in appendices and target.parent in (p,old,v2,v3,v4,v5,v6,v7,v8,v8plus,v9,v10,v11,v12,v13,v14,v15,v16,v17,v18,v19,v20,v21,v22,v23,v24,v25,v26,v27,v28,v29,v30,v31,v32,v33,v34,v35,v36,v37,v38,v39,v40,v41) and target.suffix=='.md':
        return 'href="#proof-'+target.stem+'"'
    rel=os.path.relpath(target,out).replace(os.sep,'/')
    return 'href="'+rel+('#'+anchor if anchor else '')+'"'
for c,label,f,n in catalog:
    if c=='AF':
        for z in json.loads(read(out/'Proof-Register-v41a.json'))[:9]:
            assert z['id'].startswith('AF')
            records.append(z)
            base=v41a
            doc+=f"""<article id="{z['id']}"><h2><a href="#{z['id']}">{z['id']}</a>{z['title']}</h2>"""+re.sub('href="(.*?)"',update,render(z['entry']))+'</article>'
        continue
    s=read((p if c=='FM' else v41 if c=='LR' else v40 if c=='IW' else v39 if c=='HL' else v38 if c=='QO' else v37 if c=='HM' else v36 if c=='FE' else v35 if c=='EV' else v34 if c=='AP' else v33 if c=='SL' else v32 if c=='CZ' else v31 if c=='DG' else v30 if c=='AC' else v29 if c=='RT' else v28 if c=='QM' else v27 if c=='JE' else v26 if c=='HT' else v25 if c=='NR' else v24 if c=='LC' else v23 if c=='EQ' else v22 if c=='B' else v21 if c=='A' else v20 if c=='O' else v19 if c=='I' else v18 if c=='H' else v17 if c=='G' else v16 if c=='F' else v15 if c=='E' else v14 if c=='D' else v13 if c=='Q' else v12 if c=='J' else v11 if c=='M' else v10 if c=='P' else v9 if c=='Z' else v8plus if c=='Y' else v8 if c=='X' else v7 if c=='W' else v6 if c=='V' else v5 if c=='U' else v4 if c=='T' else v3 if c=='S' else old)/(f+'.md'))
    if c in ['FM','LR','IW','HL','QO','HM','FE','EV','AP','SL','CZ','DG','AC','RT','QM','JE','HT','NR','LC','EQ']:
        assert all(line.count(chr(36))%2==0 for line in s.splitlines())
    if c=='N':s+='\n\n'+read(v2/'current.md')
    entries=list(re.finditer(r'^(?:- )?\*\*('+c+r'\d\d)　(.*?)\*\*',s,re.M))
    assert len(entries)==n,(f,len(entries))
    for j,m in enumerate(entries):
        id_,title=m.groups()
        assert id_==c+str(j+1).zfill(2)
        t=s[m.end():entries[j+1].start() if j+1<n else len(s)]
        t=re.split(r'\n(?:##|---|\*\*重返|\*\*本组|\*\*增量|\*\*再次)',t)[0]
        fresh=c=='N' and j>=20
        base=p if c=='FM' else v41 if c=='LR' else v40 if c=='IW' else v39 if c=='HL' else v38 if c=='QO' else v37 if c=='HM' else v36 if c=='FE' else v35 if c=='EV' else v34 if c=='AP' else v33 if c=='SL' else v32 if c=='CZ' else v31 if c=='DG' else v30 if c=='AC' else v29 if c=='RT' else v28 if c=='QM' else v27 if c=='JE' else v26 if c=='HT' else v25 if c=='NR' else v24 if c=='LC' else v23 if c=='EQ' else v22 if c=='B' else v21 if c=='A' else v20 if c=='O' else v19 if c=='I' else v18 if c=='H' else v17 if c=='G' else v16 if c=='F' else v15 if c=='E' else v14 if c=='D' else v13 if c=='Q' else v12 if c=='J' else v11 if c=='M' else v10 if c=='P' else v9 if c=='Z' else v8plus if c=='Y' else v8 if c=='X' else v7 if c=='W' else v6 if c=='V' else v5 if c=='U' else v4 if c=='T' else v3 if c=='S' else (v2 if fresh else old)
        records.append({'id':id_,'group':('本轮结果' if c=='N' and not fresh else label),'title':title.rstrip('。'),'entry':t.strip(),'source':'work/'+base.name+'/'+f+'.md'})
        t=render(t.strip())
        if id_ in ('F40','E02','I51'):
            hint={'F40':'需先有几乎必然非空且有限的报告序列。','I51':'随题号衰减，某道旧题的优势可永久保持。','E02':'非零指生成元，恒等半群本身也非零。'}[id_]
            t+='<p><strong>第二十四版勘误　</strong>'+hint+'<a href="#LC32">查看 LC32</a></p>'
        doc+=f'<article id="{id_}"><h2><a href="#{id_}">{id_}</a>{title.rstrip("。")}</h2>'+re.sub('href="(.*?)"',update,t)+'</article>'
prev=json.loads(read(out/'Proof-Register-v41a.json'))
assert len(prev)==2824 and [r for r in records if r['id'] in {oldrec['id'] for oldrec in prev}]==prev
print('Preserved all previous 2824 records without change.')
doc+='<h2>分组证明与反例</h2>'
oldchapters=dict(re.findall(r'<details id="proof-(.*?)"><summary>(.*?)</summary>',read(out/'Proof-Register-v41a.html')))
assert len(appendices)==len(oldchapters)+12,(len(appendices),len(oldchapters))
assert all(appendices[k]==v for k,v in oldchapters.items())
for f,title in appendices.items():
    base=v41a if f=="autonomous-echo" else next(z for z in (p,v41,v40,v39,v38,v37,v36,v35,v34,v33,v32,v31,v30,v29,v28,v27,v26,v25,v24,v23,v22,v21,v20,v19,v18,v17,v16,v15,v14,v13,v12,v11,v10,v9,v8plus,v8,v7,v6,v5,v4,v3,v2,old) if (z/(f+'.md')).exists())
    chapter=read(base/('current.md' if f=='autonomous-echo' else f+'.md'))
    if f=='exit-ray' and base==v32:
        single='\n$\n'
        assert chapter.count(single)==2
        chapter=chapter.replace(single,'\n'+chr(36)*2+'\n')
    if base==p:
        assert all(l.count(chr(36))%2==0 for l in chapter.splitlines()),f
    body=re.sub('href="(.*?)"',update,render(chapter))
    if base==p or f=='exit-ray':
        assert '\n$\n' not in body and '\n'+chr(36)*2+'\n' not in body,f
    doc+=f'<details id="proof-{f}"><summary>{title}</summary>{body}</details>'
doc+='<footer>公式使用 KaTeX 渲染。<a href="Field-Memory-v42.html">返回图解</a></footer></main><script>'+read(kp/'katex.min.js')+'</script>'
doc+='<details><summary>KaTeX · MIT License</summary><pre>'+html.escape(read(old/'package/LICENSE'))+'</pre></details>'
doc+="""<script>
const all=[...document.querySelectorAll('article')],query=document.querySelector('#query'),btn=[...document.querySelectorAll('button')];let cat='*'
function search(){
 let n=0,q=query.value.toLowerCase().trim().split(/\\s+/);
 for(let e of all){e.hidden=!(cat=='*'||e.id.slice(0,-2)==cat)||!q.every(w=>e.textContent.toLowerCase().includes(w));n+=+!e.hidden}
 btn.forEach(e=>e.setAttribute('aria-pressed',e.dataset.cat==cat));
 document.getElementById('status').textContent=n?'匹配 '+n+' / '+all.length+' 条':'没有匹配项。试试“能量”“末态”或“复位”。'
}
query.oninput=search;btn.forEach(e=>e.onclick=()=>{cat=e.dataset.cat;query.value='';search();document.querySelector('main').scrollIntoView()})
function jump(){
 let e=document.getElementById(location.hash.slice(1));if(!e)return;
 if(e.tagName=='DETAILS'){typeset(e);e.open=true}else if(e.hidden){query.value='';cat='*';search()}
 e.scrollIntoView({block:'start'})
}
function typeset(root){if(root.dataset.rendered)return; root.dataset.rendered='1';root.querySelectorAll('.math').forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName=='DIV',throwOnError:false,strict:false}))}
const rawText=new WeakMap();
function restore(d){if(!d.dataset.rendered)return;d.querySelectorAll('.math').forEach(m=>m.textContent=rawText.get(m));delete d.dataset.rendered}
document.querySelectorAll('details .math').forEach(m=>rawText.set(m,m.textContent));
all.forEach(typeset);document.querySelectorAll('details').forEach(d=>d.addEventListener('toggle',()=>{if(d.open)typeset(d);else restore(d)}));
search();window.addEventListener('hashchange',jump);document.fonts.ready.then(jump);document.addEventListener('click',e=>{if(e.target.hash==location.hash&&location.hash)jump()});
</script></body></html>"""
(out/'Proof-Register-v42.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),'utf8')
page=out/'Proof-Register-v42.html';page.write_text(doc,'utf8')
Path("references.json").write_text(json.dumps(sorted(sources),ensure_ascii=False,indent=2),'utf8')
print('References verified:',refs,'files:',len(sources))
with sync_playwright() as pw:
    b=pw.chromium.launch()
    tab=b.new_page(viewport={'width':390,'height':820});errors=[]
    tab.set_default_timeout(22000)
    tab.on('pageerror',lambda x:errors.append(str(x)))
    tab.goto(page.as_uri());tab.screenshot(path='registry-mobile.png');tab.evaluate('document.fonts.ready')
    assert tab.locator('article:visible').count()==2896
    for c,label,f,n in catalog:
        assert tab.evaluate("""c=>{let btn=document.querySelector('button[data-cat="'+c+'"]');btn.click();return Array.from(document.querySelectorAll('article')).filter(a=>!a.hidden).length}""",c)==n
    tab.evaluate("""document.querySelector('button[data-cat="*"]').click()""")
    print('All categories passed.',flush=True)
    for item,section in [["FM01","moving-proof"],["FM07","balance-sphere"],["FM13","passing-signal"],["FM19","late-mark"],["FM25","separate-sites"],["FM31","choice-of-zero"],["FM37","probe-copy-energy"],["FM43","almost-zero"],["FM49","age-threshold"],["FM55","time-window"],["FM61","scale-law"],["FM67","no-final-moment"],["AF01","autonomous-echo"],["LR01","near-change"],["LR07","measure-order"],["LR13","field-metric"],["LR19","single-spread"],["LR25","event-chart"],["LR31","variable-gain"],["LR37","smooth-echo"],["LR43","binary-law"],["LR49","lasting-limit"],('IW01','after-silence'),('IW06','unchanged-law'),('IW13','energy-after'),('IW21','local-silence'),('IW28','one-universe'),('IW35','unread-orbit'),('IW42','equal-weights'),('IW49','copy-within'),('IW56','weak-register'),('IW63','last-evidence-law'),('HL01','spatial-time'),('HL06','spatial-only'),('HL12','pair-compass'),('HL19','correlation-scale'),('HL25','frozen-colors'),('HL33','harmonic-map'),('HL39','quiet-quantum'),('HL47','tube-threshold'),('HL54','zero-diamonds'),('HL62','order-from-pairs'),('QO01','quiet-geometry'),('QO06','light-layers'),('QO12','cone-symmetry'),('QO19','three-anchors'),('QO27','past-caps'),('QO35','real-disturbance'),('QO42','fading-coupling'),('QO49','signal-persists'),('QO57','frozen-readings'),('QO63','remaining-time'),('HM01','past-meaning'),('HM07','reversible-trace'),('HM15','lift-action'),('HM24','lift-stability'),('HM32','actual-comparison'),('HM39','shift-history'),('HM47','count-evidence'),('HM54','physical-cost'),('HM63','dates-without-clock'),('HM71','time-without-archive'),('FE01','what-remains'),('FE08','marker-asymptotic'),('FE15','marker-tuning'),('FE23','local-resolution'),('FE32','two-readings'),('FE40','finite-travel'),('FE46','turning-field'),('FE54','weighted-budget'),('FE61','limit-test'),('FE68','coupled-receiver'),('EV01','event-content'),('EV08','causal-fold'),('EV17','material-fold'),('EV25','presymplectic-fold'),('EV33','shared-order'),('EV38','form-observation'),('EV44','torsion-message'),('EV52','memory-action'),('EV60','outgoing-data'),('EV66','curvature-branch'),('EV74','regular-response'),('EV80','finite-markers'),('AP01','overview'),('AP09','family'),('AP18','development'),('AP26','anisotropy'),('AP34','momentum'),('AP43','mirror-point'),('AP48','reflection'),('AP57','phase-locality'),('AP63','uniform'),('AP69','smooth-selection'),('SL01','outcomes'),('SL09','local-closure'),('SL18','prefix'),('SL26','hausdorff'),('SL32','saturation'),('SL41','allowed'),('SL47','unique'),('SL56','compression'),('SL64','terminal'),('SL73','lift'),('CZ01','fork'),('CZ09','split'),('CZ17','restart-local'),('CZ25','curvature'),('CZ31','defect'),('CZ37','mother'),('CZ44','hidden-mode'),('CZ52','permanent'),('CZ60','exit-ray'),('DG01','identity'),('DG07','torsion'),('DG16','maximal'),('DG24','matter'),('DG33','scalar-world'),('DG40','endpoints'),('DG50','orbit'),('DG57','limits'),('DG65','one-place'),('AC01','ring'),('AC14','line'),('AC26','alarm'),('AC40','frozen-lab'),('AC48','scatter-test'),('AC59','smooth-test'),('AC68','loop'),('AC77','restart'),('AC88','no-clock'),('RT01','lapse'),('RT11','half-sphere'),('RT19','two-dials'),('RT28','positive-volume'),('RT40','transport-edge'),('RT48','one-energy'),('RT55','missing-segment'),('RT65','bare-order'),('QM01','joint-time'),('QM09','lattice-stop'),('QM18','oscillator-wave'),('QM26','outgoing'),('QM37','trace-gravity'),('QM52','global-phase'),('QM61','hybrid-rest'),('QM69','two-events'),('JE01','joule'),('JE08','damping'),('JE16','absorption'),('JE24','inertia'),('JE32','phase-selection'),('JE40','stored'),('JE48','late-split'),('JE56','when-over'),('HT01','heat-proof'),('HT09','transport'),('HT19','kinetics'),('HT31','collisions'),('HT41','spectrum-start'),('HT49','photons'),('HT57','internal-response'),('HT66','static-world'),('NR01','no-flow'),('NR12','einstein-wave'),('NR21','lumpy-sphere'),('NR29','changing-sphere'),('NR37','local-start'),('NR44','last-reaction'),('NR50','after-rest'),('NR55','cone-cover'),('LC01','whole-past'),('LC07','no-restart'),('LC18','two-futures'),('LC26','meaning'),('LC33','static-edge'),('LC37','positive-generator'),('LC46','actual-instrument'),('LC56','delayed-read'),('LC60','modular-depth'),('EQ74','readout-energy'),('EQ01','grid-past'),('EQ11','thermal-branch'),('EQ25','label-speed'),('EQ35','start-cost'),('EQ43','kept-label'),('EQ53','late-entropy'),('EQ61','boundary-clock'),('EQ71','fold'),('B01','one-start'),('B12','energy-reader'),('B23','cosmic-lab'),('B37','window-price'),('B49','moving-reader'),('B60','future-cone'),('A01','paired-energy'),('A13','joint-window'),('A27','exact-edge'),('A40','critical-front'),('A54','charged-record'),('A67','recheck-cost'),('A80','repeat-test'),('O01','two-ledgers'),('O09','smooth-flow'),('O21','record-front'),('O34','branch-stream'),('O48','no-advance'),('O60','hilbert-edge'),('I01','faint-memory'),('I11','weak-quantum'),('I25','thermal-writing'),('I37','redshift-pulses'),('I47','fixed-writer'),('H01','energy-code'),('H10','thermal-horizon'),('H17','local-codes'),('H25','cavity'),('H33','energy-history'),('G01','archive-law'),('G13','queries'),('G23','quiet'),('G34','dense'),('G43','witness'),('F01','arrow'),('F13','history-input'),('F26','local'),('F37','events'),('F54','cost'),('F59','reread'),('F65','monitor'),('E01','one-clock'),('E07','clock-array'),('E19','microscopic'),('E34','exact-end'),('E44','copies'),('E50','surviving'),('E55','gap-clock'),('E62','echo-time'),('E73','no-delay'),('E83','sampling'),('D01','prefix-cost'),('D21','cubic-limit'),('D28','end-price'),('D48','thermal-map'),('D60','blank-time'),('Q01','worldline'),('Q30','duration-law'),('Q38','cosmic-source'),('Q46','probe-energy'),('Q52','adaptive'),('Q56','oscillation'),('Q57','resolution'),('J01','date-info'),('J28','shortlist'),('J41','archive'),('J47','autonomous-age'),('J51','record-law')]:
        tab.evaluate("v=>{let e=document.querySelector('#query'); e.value=v;e.dispatchEvent(new Event('input'));}",item)
        tab.locator('#'+item+' a[href="#proof-'+section+'"]').evaluate('a=>a.click()')
        tab.locator('#proof-'+section+'[open]').wait_for(state='attached',timeout=5000)
        tab.locator('#proof-'+section).evaluate('e=>{e.open=false;restore(e)}')
    tab.locator('#query').fill('M25')
    tab.locator('#M25 a[href="#proof-modes"]').click()
    tab.locator('#proof-modes[open]').wait_for(timeout=5000)
    tab.locator('#query').fill('P05')
    tab.locator('#P05 a[href="#proof-future"]').click()
    tab.locator('#proof-future[open]').wait_for(timeout=5000)
    tab.locator('#query').fill('Z01')
    tab.locator('#Z01 a[href="#proof-last"]').click()
    tab.locator('#proof-last[open]').wait_for(timeout=3000)
    tab.locator('#query').fill('Y11')
    tab.locator('#Y11 a[href="#proof-periods"]').click()
    tab.locator('#proof-periods[open]').wait_for(timeout=3000)
    tab.locator('#query').fill('X66')
    tab.locator('#X66 a[href="#proof-locality"]').click()
    tab.locator('#proof-locality[open]').wait_for(timeout=3000)
    tab.locator('#query').fill('N03');assert tab.locator('#N03').is_visible()
    tab.locator('#N03 a[href="#proof-certificate"]').click()
    assert not errors,errors
    tab.locator('#proof-certificate[open]').wait_for(timeout=3000)
    print('All chapter links passed.',flush=True)
    tab.close()
    tab=b.new_page(viewport={'width':390,'height':820})
    tab.on('pageerror',lambda x:errors.append(str(x)))
    tab.goto(page.as_uri())
    tab.evaluate('document.fonts.ready')
    counts=tab.evaluate("""()=>{let c={};document.querySelectorAll('details').forEach((e,i)=>{
      typeset(e);const problems=e.querySelectorAll('.katex-error');if(problems.length)throw Error(e.id+':'+Array.from(problems).map(x=>x.textContent).slice(0,4).join(' / '));
      c[e.id.slice(6)]=e.querySelectorAll('.katex').length;
      if(i<8)e.open=true;else restore(e)
    });return c}""")
    print("Rendered chapters",len(counts),"math",sum(counts.values()),flush=True)
    assert tab.locator('.katex-error').count()==0,tab.locator('.katex-error').all_text_contents()[:8]
    for part in ['past-meaning','reversible-trace','lift-action','lift-stability','actual-comparison','shift-history','count-evidence','physical-cost','dates-without-clock','time-without-archive','what-remains','marker-asymptotic','marker-tuning','local-resolution','two-readings','finite-travel','turning-field','weighted-budget','limit-test','coupled-receiver','event-content','causal-fold','material-fold','presymplectic-fold','shared-order','form-observation','torsion-message','memory-action','outgoing-data','curvature-branch','regular-response','finite-markers','overview','family','development','anisotropy','momentum','mirror-point','reflection','phase-locality','uniform','smooth-selection','outcomes','local-closure','prefix','hausdorff','saturation','allowed','unique','compression','terminal','lift','fork','split','restart-local','curvature','defect','mother','hidden-mode','permanent','exit-ray','identity','torsion','maximal','matter','scalar-world','endpoints','orbit','limits','one-place','ring','line','alarm','frozen-lab','scatter-test','smooth-test','loop','restart','no-clock','lapse','half-sphere','two-dials','positive-volume','transport-edge','one-energy','missing-segment','bare-order','joint-time','lattice-stop','oscillator-wave','outgoing','trace-gravity','global-phase','hybrid-rest','two-events','joule','damping','absorption','inertia','phase-selection','stored','late-split','when-over','heat-proof','transport','kinetics','collisions','spectrum-start','photons','internal-response','static-world','no-flow','einstein-wave','lumpy-sphere','changing-sphere','local-start','last-reaction','after-rest','cone-cover','static-edge','whole-past','no-restart','two-futures','meaning','positive-generator','actual-instrument','delayed-read','modular-depth','readout-energy','grid-past','thermal-branch','label-speed','start-cost','kept-label','late-entropy','boundary-clock','fold','one-start','energy-reader','cosmic-lab','window-price','moving-reader','future-cone','paired-energy','joint-window','exact-edge','critical-front','charged-record','recheck-cost','repeat-test','two-ledgers','smooth-flow','record-front','branch-stream','no-advance','hilbert-edge','faint-memory','weak-quantum','thermal-writing','redshift-pulses','fixed-writer','energy-code','thermal-horizon','local-codes','cavity','energy-history','archive-law','queries','quiet','dense','witness','arrow','history-input','local','events','cost','reread','monitor','one-clock','clock-array','microscopic','exact-end','copies','surviving','gap-clock','echo-time','no-delay','sampling','prefix-cost','shifted-gates','slow-pulses','cubic-limit','end-price','phase-gates','count-pulses','thermal-map','vanishing','gap-kernel','blank-time','net-rate','priced-gaps','pair-scale','quantum-past','table-past','worldline','patch-cost','phase-spectrum','bath-ledger','duration-law','cosmic-source','probe-energy','adaptive','oscillation','resolution','record-law','date-info','rolling','branches','wall-time','shortlist','permutation','archive','autonomous-age','confinement','quantum','cooling','radiation','modes','reports','forward','wall','future','scales','finite-rate','quantum-reader','equilibrium-reader','speed','visits','disturbance','fastest','snapshot','single-history','jacobi','order','relative','composition','cascade','sampling','stability','last','classification','periods','precision','coupling','locality','read-energy','reset-probe','peak','windows','probe','vacuum','late','jets','copies','tails','energy','untimed','weakcurve','random-gaps','paperstrip','branch','sharpturn','mirror','finitegraph','exact','improved','trigger','pathlaw','tree','retime','asymtree','erasures','scale','gears','thin','jointread','horizon','rewrites','verdict','dates','calendar','selection','lastreport','phasecost','hold','deletion','refine','history','price','switchboard','readring']:
        assert counts[part]>10,part
    assert counts['disappear']>50
    assert counts['capacity']>30
    assert counts['optimal']>30
    assert counts['three-fields']>30
    assert counts['waiting']>60
    assert counts['age']>30
    assert counts['finite-clock']>30
    assert counts['noise']>50
    assert counts['two-samples']>25
    assert counts['field-test']>30
    assert counts['reference']>20
    assert tab.locator('#S23 a[href="#proof-cosmos"]').count()==1
    assert counts['memory']>20
    assert counts['sharp']>15
    assert counts['joint']>20
    assert counts['median']>20
    assert tab.locator('#N38 a[href="#proof-memory"]').count()==1
    assert tab.locator('article').count()==len(records)
    for w in [360,390,820,1280]:
        tab.set_viewport_size({'width':w,'height':800})
        assert tab.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,tab.evaluate('Array.from(document.querySelectorAll("details,table,p,pre")).filter(e=>e.getBoundingClientRect().right>window.innerWidth).map(e=>e.textContent.slice(0,50)).slice(0,5)')
    assert not errors,errors
    assert tab.evaluate("Array.from(document.querySelectorAll('a')).filter(a=>a.getAttribute('href').startsWith('#')).every(a=>!!document.getElementById(a.hash.substring(1)))")
    tab.locator('#query').fill('N38')
    assert tab.locator('#N38').is_visible()
    tab.evaluate("location.hash='N36'");tab.wait_for_timeout(200)
    assert tab.locator('#N36').is_visible()
    b.close()
print('2896 entries, search, routes and display checks passed.')
