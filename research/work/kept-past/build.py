from pathlib import Path
import re,html,base64,json,subprocess as sp,sys,hashlib
from playwright.sync_api import sync_playwright
from markdown_it import MarkdownIt
from zipfile import ZipFile,ZIP_DEFLATED
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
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
kp=p.parent/'infinite-change/package/dist'
def inline(m):
    raw=(kp/m[1]).read_bytes()
    return 'src:url(data:font/woff2;base64,'+base64.b64encode(raw).decode()+') format("woff2")'
css=re.sub(r'src:url\(([^)]+\.woff2)\)[^}]+',inline,read(kp/'katex.min.css'))


name='Kept-Past-v47-Proofs'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (KP[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['KP%02d'%i for i in range(1,71)]
old=json.loads(read(out/'Proof-Register-v46.json'))
assert len(old)==3160
descriptions=["若同一静态柱也允许永恒存在，任何完整终态资料都不能单独证明写入。","把前史真实性、未来保护与报时能力分开，标出反向唯一性的作用。","固定无边界三球宇宙、粒子、热力学、成分身份与整条历史的比较范围。","阈值由各自的物质成分触发，两个存位在同一固有时下串接。","无限有界过去强制定时门打开前两位都为空白。","两级卷积在输入耗尽时给同号同值的非零记录。","一次积分确定全部停止日期与光滑接合，最后仍在变的瞬间不存在。","改速率因子为对数的 p 次幂后有限到达恰当 p 大于一。","存位的双井能量和信号余量按显式速率下降。","固定压力律给出正温和热力学收支，零压力修正也允许写入。","按成分函数预先构造闭合引力反应规律及一条精确膨胀历史。","耦合历史满足主能量条件与熵不减，有活动组时严格产熵。","热力学支撑与沿流线单调性排除从精确终态自发非均匀重启。","两侧类时完备，静态未来仍含任意晚的类时后继。","固定完整终态的全部齐次有界前史由写入子集和各自停止日期分类。","同一终态可有 2 的 m 次方种真实写入子集，几何也可完全相同。","独立早期体积给真实写入数的锐整数下界，已知观测间隔还可加强。","该模型总熵增给写入组数，若真实信号相同则严格多数可纠正预填。","任意短的精确几何窗确定窗左端之后全部停止日期及重数，不给组身份。","几何信号在停止面以全阶平坦方式消失，给出分辨率的对数尺度。","总反应量与能量壁垒分别保护存位的符号。","任意近的全时完备几何可永久偏离静态解，已停存位仍不改。","真实写入时长由历史界面给出，单靠静态读数的年龄误差无界。","区分不可逆有效模型的永久保存与内部可执行的再次读出。","保护经典标号已足以限制无差别分解，对易代数给精确容量。","旧位守恒不妨碍写入新相关，容许逆操作时这种相关不自动受保护。","正能量自主实现共同早段与指定恒定末通道的 Choi 支撑充要条件。","任一晚期 Choi 核方向沿整条演化为零并由共同早段传到各支。","半线正频波包与可控去卷积精确产生平滑期望。","另一波包给出同一纯辅助在起点精确放行恒等通道。","共同支撑使去卷积后的整族位置通道保持完全正。","一次固定等距嵌入把两只波包和通道作用做成同一非负生成元。","精确实现早晚平台，固定初态任务只需相同的输出与输入支撑。","可从完全乘积准备写出任意小于一的永久偏置，辅助仍在变。","规定受保护旧信号、独立公平空白、到期联合独立及一次性查阅。","全部到期表的最低平均能量与累计对数偏置及其平方根的加权积分同阶。","正能量给出初始到各日期有限测量分布的相对熵积分上界。","泊松界的边界极限只需有限均能，可处理初始零质量。","读头与初态对易时，总变差的正半轴加权积分至多为 π 倍均能。","收缩到当日已到期的前缀，正向相对熵精确等于累计对数偏置的一半。","公平表到偏置乘积表的总变差与截到一的平方根项同阶。","日期按倍增区间分组，将全表构造化为同时写一块。","有限严格正的初末分布可以分拆成有余量的不交质量转移。","各对成本加权后受总变差与双向相对熵控制。","有限频带的主波给出指数小的过渡区外误差。","主波保留余量且极小权重的修正波负责精确平台。","对两个半轴的尾差一起去卷积，只需对数阶均能。","按初始质量分槽，定向到共同辅助初态，避免预装相关。","以源、去向和拨出项分槽后的总体初态确为产品空白。","参考向量上均能可和给出可数并联的非负自伴总生成元。","固定准确度下线性日期不可行，平方日期可行，提高精度可改变分界。","任意有限到期表仍有出错可能，趋近无错不赋予静态世界新操作。","有限位置的两级记录由有界正能量近邻链渐近写好。","从零时刻起恒在的空白能移改变端点谱。","单读空白率在阈值两侧分别按时间负三次幂衰减或留有正极限，临界为负一次幂。","超过阈值后唯一上方束缚态给出精确残余空白率。","比较任意次受限查阅后记录与同程序作用于理想成品的差。","两个截断向量控制边界源调制积分，不按查阅次数累加。","固定两级自由链的联合最坏查阅误差有匹配的读窗阶。","全链任意小的静态随机能移可使装置在任意晚期接近初始空白。","同一一维双场方程允许两组逐点应力相同的不同入射脉冲。","小耦合将非线性源严格限制在初始两波的交叠菱形。","碰撞后局部静态常值能记录信号，整条空间仍有波向外传播。","势平底内开球永久新常值可用解析非特征面扫描。","全锥的梯度能下界排除二维及以上的有限能量紧支入射方案。","二维仅靠能量还不足，渐近静止与单点静止也不受同一结论约束。","已知曾真实写入，任何有限静态窗口仍不给静止年龄上界。","平移不变的正规抽样不能给有限静止起点正概率。","逐项区分真实保存、可信前史、局部常态和无限几何时间。","标明有效不可逆律的微观来源与客观流逝尚未由方程证成。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='记录与前史',title=h,entry=s+' ['+k+'](current.md)',source='work/kept-past/current.md'))
(out/'Proof-Register-v47.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.8px;line-height:1.88}section:is(:nth-child(2),:nth-child(4),:nth-child(6),:nth-child(9),:nth-child(11),:nth-child(13),:nth-child(20),:nth-child(28),:nth-child(31)){font-size:17.2px;line-height:1.82}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(KP\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>停下的世界里，记录能替过去作证吗 · 第四十七版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v47.html'
reg=read(out/'Proof-Register-v46.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-kept-past">第 47 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　46</small>','研究索引　·　47</small>').replace('3160 条研究记录','3230 条研究记录').replace('<a href="#MW01">','<a href="#KP15">前史</a><a href="#KP27">通道</a><a href="#KP36">总能量</a><a href="#KP65">场</a><a href="#MW01">',1)
reg=reg.replace('<button data-cat="MW"', '<button data-cat="KP" aria-pressed="false">记录与前史</button><button data-cat="MW"',1).replace('<article id="MW01">',pieces+'<article id="MW01">',1)
reg=reg.replace('<details id="proof-origin-weights">','<details id="proof-kept-past"><summary>第四十七版　停下的世界里，记录能替过去作证吗</summary>'+''.join(chapters)+'</details><details id="proof-origin-weights">',1)
reg=reg.replace('Origin-Weights-v46.html">本版导读','Kept-Past-v47.html">本版导读').replace('After-Possibility-v45.html">上版导读','Origin-Weights-v46.html">上版导读')
reg=reg.replace('<p>第四十六版 MW01–62。','<p>第四十七版 KP01–70。封闭写入、前史真实性、量子保存条件与维数障碍。</p><p>第四十六版 MW01–62。',1)
assert reg.count('<article id=')==3230
assert len(descriptions)==len(references)==70
idx.write_text(reg,'utf8')
with sync_playwright() as pw:
    b=pw.chromium.launch()
    t=b.new_page()
    t.goto(page.as_uri())
    t.evaluate("document.fonts.ready")
    assert t.locator('.katex-error').count()==0
    for width in (355,400,820):
        t.set_viewport_size({'width':width,'height':700})
        assert t.evaluate('document.body.scrollWidth<=innerWidth')
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==35 and max(heights)<982
    assert t.locator('h2[id^=KP]').count()==70
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 47 版　　 ·　　 KP01–70　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==35
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="KP"]').click()
    assert t.locator('article:visible').count()==70
    t.locator('#KP40 a[href="#proof-kept-past"]').click()
    t.locator('#proof-kept-past[open]').wait_for()
    assert t.locator('#proof-kept-past .katex').count()>180
    assert t.locator('article[id^=KP] a[href^="Kept-Past-v47-Proofs"]').count()==70
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
