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


name='Closed-Grain-v50'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (CF[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['CF%02d'%i for i in range(1,75)]
old=json.loads(read(out/'Proof-Register-v49.json'))
assert len(old)==3398
assert all('$' not in render(sec) for sec in mdtext.split('\n# '))
assert mdtext.count('$$')==122
descriptions=["完整轨迹、单日量子实现与含引力的反应模型分别限制终止历史。","进行全态比较须给齐预测需要的资料与不同日期间的物理识别。","共同的线性量子仪器按相同间隔规则产生记录与归一条件态。","全史须在任一确定日保持同一预测律，紧性仅要求一列远古分布。","保留整串记录的通道收缩迹距离，有限前缀停时仍保迹。","相同记录首次失配给全部采样日期一致有效的轨道配对界。","未来平移上确界的期望关于初态等度连续，独立于等待日期。","未来最大值与晚期上极限之差在远古紧集上的条件期望一致趋零。","全史加过去紧性使有限有理采样几乎必然任意晚重现，排除曾变后收敛。","永久丢失一段经历的历史几乎必然沿过去尾逃离一切迹距离紧集。","有限秩能量截止与一列远古平均能量界足以排除曾动后收敛。","有限开局或无限简并能允许一次终止，纯损失仪器给全史反例。","末次记录在固定时间格的概率给出过去输入与有限维投影的和式。","若末次概率为 p，秩 d 的块仅能在至多 4d/p 个候选日留下不超过 p/4 的尾重。","固定相位的未转化概率指数上界排除正能量自治总系统的精确单查实现。","联合阈值使单点概率具有硬截止，严格零误差是要件。","相位随机化后，一点同日联合分布的可实现性等价于相位有密度且对数加权可积。","协变日期测量配合独立的相变样本即可模拟单次查询。","远古未反应支恢复相位，负向平均得到渐近协变的日期测量。","循环子空间上的弱极限无缺失，给出相位条件和最低平均频率。","首查一位相位证据会给第二次的联合概率留下有限截止。","任意固定首查更新仍不能让正能量闭合演化再现全部等待的两次读数。","成功后在正测度等待集不反转，迫使全态非选择扰动至少等于成功率增量。","两成升至八成时，永久不反转要付出至少 0.6 的迹距离扰动。","五维条件交换使严格不反转的扰动界取等。","低扰动与有限读前能量给复时间的逆转响应下界。","泊松积分给任意正权窗口内的复查失败概率加权平均下界。","跨输入的共同正能量平移是上述检验的额外物理条件。","两种自由共形场的同能扇区支持相同静态半经典引力源。","局部交叉场相关可以区分相同应力源的两种相干叠加。","一次态投影与无穷次反号能逐支保能且给出同一平均通道。","共同宇称噪声在平均无超光速信号时仍可破坏分区乘法。","对部分重合柯西面要求可分解、因果传播与重合处逐项恒等。","弯面切分与乘性域恒等式推出远隔量的乘积传播。","真空不变和远区循环性使真空表示中的局部向量无范数损失。","再用近区分离性和整体生成条件，通道成为正规保单位星同态。","保留真空秩一投影使同态可逆，全输入能量守恒可给此条件。","酉通道的随机细分不能改变归一分支，自治时排除首次停住。","静态三球自由场给出可检查的局域条件，真空只作参考输入。","强曲面组合与真空假设能排除共同随机投影，几何反馈仍待另验。","空间应力迹非负时，辐射与原有静态尘埃几何不能共存。","初始压力开始正向增长且其后非负，使指定静态数据向坍缩演化。","静止母粒子经光子触发释放反向光对，连续碰撞律给转化份额方程。","光子共动频谱由发射时尺度和转化增量确定。","辐射与静止成分的源项抵消，服从共同引力约束。","反应参数与半径倒数把全问题化成标量二阶方程，可逆地恢复能量。","最终静态根唯一，正的割线斜率控制两个半径间的轨道。","正逆核的压缩映射给唯一全轴带内解。","临界解严格膨胀且持续转化，两端渐近静态。","有界尺度使临界解类时和零测地线双侧完备。","半数转化时扰动半径倒数，仍可唯一选定带内过去和相应辐射谱。","偏差由正割线斜率放大，两侧解各自有限参数越界。","上穿初始半径倒数后必在有限共动固有时坍缩。","坍缩中反应参数无限，曲率发散阻止二阶连续可微的未来延拓。","下穿终态半径倒数后持续膨胀，未来反应积分有限且有残余母粒子。","连续密度的有限反应积分不能断定有限粒子存在末次碰撞。","固定偏离阈值前的斜率误差积分一致有界。","达到固定偏离的固有时按初始偏差倒数的对数增长，系数可求。","有限整数计数在无起点的相同单向催化律下仅有两种吸收常史的混合。","有限种子后的完成参数长有显式均值、方差与给定窗口概率上界。","最后一次的居中时刻趋于两个独立标准 Gumbel 随机量之和。","中间各日共享一个随机相位，首尾事件在连续极限退至无穷远。","在无最早事件的离散顺序上，用只看过去的权重分别检验继续与终止。","继续的平均态条件不能靠无穷总量相减给出终止条件。","后继重标与非负求和给任意有限剩余步数及尾部的终止效应。","有限维线性预测使无始事件史以正概率具有末项成为不可能。","有限次访问的递增集合给终止路径上全部终止预测的共同正下界。","有末项的历史向过去逃离一切紧集，预定紧集的远古访问有概率上界。","以后继计步的有限起点鞅给无始历史的远古预测极限。","该极限是相对于每件事的共同过去资料的终止条件概率。","向过去逃离任意固定有限维块的权重下极限至少为远古终止预测。","数态倒数与交替分支的混合使外逃权重界取等，非线性一比特也可有末项。","有日期的状态冻结和纯顺序的事件末项各自受到哪些假设的限制。","顺序、可加操作时长、后继存在与客观流逝分别依赖不同物理输入。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='封闭演化',title=h,entry=s+' ['+k+'](current.md)',source='work/closed-grain/current.md'))
(out/'Proof-Register-v50.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:18px;line-height:1.87}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(CF\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>把环境放回去，还会有最后一次变化吗 · 第五十版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
panel=read(p/'panel.html').replace('__DATA__',read(p/'curves.json'))
doc=doc.replace('<body><main>','<body>'+panel+'<main>',1)
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v50.html'
reg=read(out/'Proof-Register-v49.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-closed-grain">第 50 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　49</small>','研究索引　·　50</small>').replace('3398 条研究记录','3472 条研究记录').replace('<a href="#BF07">','<a href="#CF09">重现</a><a href="#CF23">记录</a><a href="#CF34">因果</a><a href="#CF48">临界</a><a href="#CF62">种子</a><a href="#CF66">无钟</a><a href="#BF07">',1)
reg=reg.replace('<button data-cat="BF"', '<button data-cat="CF" aria-pressed="false">封闭演化</button><button data-cat="BF"',1).replace('<article id="BF01">',pieces+'<article id="BF01">',1)
reg=reg.replace('<details id="proof-before-freeze">','<details id="proof-closed-grain"><summary>第五十版　把环境放回去，还会有最后一次变化吗</summary>'+''.join(chapters)+'</details><details id="proof-before-freeze">',1)
reg=reg.replace('Before-Freeze-v49.html">本版导读','Closed-Grain-v50.html">本版导读').replace('No-Program-v48.html">上版导读','Before-Freeze-v49.html">上版导读')
reg=reg.replace('<p>第四十九版 BF01–60。','<p>第五十版 CF01–74。全史重现、永久记录、局域传播、辐射引力与无钟事件。</p><p>第四十九版 BF01–60。',1)
assert '研究索引　·　50</small>' in reg and '3472 条研究记录' in reg
assert reg.count('<article id=')==3472
assert len(descriptions)==len(references)==74
idx.write_text(reg,'utf8')
with sync_playwright() as pw:
    b=pw.chromium.launch()
    t=b.new_page()
    t.goto(page.as_uri())
    t.evaluate("document.fonts.ready")
    assert t.locator('.katex-error').count()==0
    assert t.locator('main .katex-display').count()==61
    assert t.locator('main .math').count()==t.locator('main .katex').count()
    for width in (355,400,820):
        t.set_viewport_size({'width':width,'height':700})
        assert t.evaluate('document.body.scrollWidth<=innerWidth')
    def slide(key,x):
        t.locator('#'+key).evaluate("(e,x)=>{e.value=x;e.dispatchEvent(new Event('input'))}",x)
    def see(key,val):assert t.locator('#'+key).text_content()==val,(key,t.locator('#'+key).text_content(),val)
    def capture(key):
        for width in (390,920):
            t.set_viewport_size({'width':width,'height':1220})
            assert t.evaluate('document.body.scrollWidth<=innerWidth')
            t.locator('#island').screenshot(path=str(p/(key+'-%d.png'%width)))
    see('clockval','t = 3.50')
    capture('paths')
    slide('day',0)
    see('scaleval','1.1261')
    see('leftval','50.00%')
    slide('day',8)
    see('scaleval','1.2247')
    t.locator('#paths button').first.click()
    see('clockval','t = 4.03')
    assert float(t.locator('#scaleval').text_content())<.3
    t.locator('#paths button').last.click()
    slide('day',5.64)
    assert float(t.locator('#scaleval').text_content())>3.2
    t.locator('#choice button').last.click()
    assert t.locator('#record').is_visible()
    see('dist','0.60')
    capture('cost')
    slide('pa',90);see('dist','0.01');see('ob','91%')
    slide('pb',35);see('dist','0.01');see('oa','34%')
    slide('pa',0);slide('pb',100);see('dist','1.00')
    t.locator('#choice button').first.click()
    assert t.locator('#world').is_visible()
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==37 and max(heights)<982
    assert t.locator('h2[id^=CF]').count()==74
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 50 版　　 ·　　 CF01–74　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==37
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="CF"]').click()
    assert t.locator('article:visible').count()==74
    t.locator('#CF21 a[href="#proof-closed-grain"]').click()
    t.locator('#proof-closed-grain[open]').wait_for()
    assert t.locator('#proof-closed-grain .katex').count()>85
    assert t.locator('article[id^=CF] a[href^="Closed-Grain-v50"]').count()==74
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")