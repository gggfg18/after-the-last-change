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


name='Before-Freeze-v49'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (BF[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['BF%02d'%i for i in range(1,61)]
old=json.loads(read(out/'Proof-Register-v48.json'))
assert len(old)==3338
assert all('$' not in render(sec) for sec in mdtext.split('\n# '))
assert mdtext.count('$$')==82
descriptions=["单向局部相变、无起点随机律与局域量子跳对末次的限制不同。","冻结定义在一份完整状态和指定概率律上，区别无事、不可动、无读数和无后继点。","三球静态解几何完备，总应力满足主能量条件与协变守恒。","固定比能下，反应物和热能可在压强不变时重新分配。","闭集扩张与局域成核给自治、传播有限的有效规律。","未转化物质的相位来自早期成分，无从有限零初态自行启动。","首核后不超过直径传播时间，全体局部相变完成，最迟点取得。","在静态解与给定吸收律内，覆盖全体以后再无物质状态变化。","有限熵增、正温、严格守恒与反应能力耗尽可以共存。","终态活化程度可还原各地反应间隔，不能给出停止后的年龄。","物质史锚定的几何年龄可无限增大，而冻结后的记录不变。","局部生存概率与全局最迟期限的等号概率可分别积分。","从任意日期都按相同规律预测比固定一个有限开局要求更强。","齐次纯跳过程总率有上界时，无起点日期律必平稳。","确定性换时给日期分布相对熵和过去平均总率倒数积分的界。","有末跳的非平稳全史需要过去期望跳数超二次增长。","独立带符号指数和的密度由总方差平方根的倒数控制。","末跳全史逐路径要求跳前平均等待总和发散而平方和有限。","从嵌入链路线上的集中界证明两条必要级数，无平均总率假定。","单向链用中心化指数尾构造从无限过去抵达吸收的全史。","单向链非平凡全史仅有独立平移的分布自由。","幂律速率的指数须大于二分之一且至多一，线性率有泊松表示。","按末事件定位的间隔概率可以不容许在每个固定日期作同律预测。","只以状态总数和谁先动的权重比说明双过程问题。","两个从无限过去共同下降的计数不能在每次都公平竞争。","任一侧倒数平方和发散都阻止两组无起点顺序的合并。","一次和都发散时，平方和都有限足以实现两链竞争顺序。","相对偏移由高层状态差的极限确定，物理秒数未标定。","所有双活顺序律都是相对偏移的混合。","远古状态差唯一恢复混合分布，单轴历史被排除。","朝较长链略微偏置可通过有平稳差的双侧过程实现。","任意小固定正偏置都容许无起点先后律，不能拆为两套独立权重。","明确量子跳跃的状态、无跳演化、标记及条件概率。","积分恒等式给无跳概率，平方为零的非零跳必改变状态。","局域对易与远区全时平移生成全代数是额外输入。","局域算符若把一个非零指数能量向量映到另一指数域向量则为标量。","非零局域跳满足类时管假设时，任意正规态任意短未来都有跳的机会。","区别每个有限窗有正概率与下一跳几乎必然发生。","紧预解时，从任意正规态必再跳当且仅当总率核没有能量本征向量。","局域分离和谱紧性可推出无限多跳且无有限时间爆炸。","存在指数能量矩有限的平稳混态即足以消除指定局域耗散。","真空稳定的特例与放弃局域分离后的等能单跳对照。","定义加入独立线性衰变计数的纯顺序相容性检验。","有全日期律等价于可与指定的独立计数合并顺序。","通过高层调和和及竞争间隔构造各层进入日期。","最大不等式与单段尾界控制随机截断，使试算日期收敛。","日期只依过去信息，条件化后恢复原过程的齐次预测。","同地反馈可有末次顺序却无法加入指定比较者。","逐段随机选择速率时，每条路线都能满足两条必要级数。","整段分支的随机均值足以使全史日期无法成立。","辅助过程的高层调和和极限固定共同平移。","把有限未来条件独立提升为两条完整历史独立。","固定辅助过程相位后，日期律与合并顺序律一一对应。","两条级数外还须控制未来路线的均值和能否由当前资料居中。","联合弱极限与条件中位数给出过去可测的居中量。","适应过去的居中量与独立指数尾重构全日期律。","同态独立推演两次的总均值差给出不依赖额外过程的精确判据。","同样的单段统计，仅改变相邻相关性就可恢复日期律。","守恒、事件顺序、微观量子动力学分别约束不同的终止命题。","保留全史几何、只保留终态、撤去事件后继给出三种不同判断。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='冻结与先后',title=h,entry=s+' ['+k+'](current.md)',source='work/before-freeze/current.md'))
(out/'Proof-Register-v49.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.8px;line-height:1.88}section{font-size:18px;line-height:1.88}section:nth-child(6),section:nth-child(3),section:nth-child(13),section:nth-child(16){font-size:17.2px;line-height:1.8}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(BF\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>当一切变化都不再可能 · 第四十九版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
panel=read(p/'panel.html')
doc=doc.replace('<body><main>','<body>'+panel+'<main>',1)
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v49.html'
reg=read(out/'Proof-Register-v48.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-before-freeze">第 49 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　48</small>','研究索引　·　49</small>').replace('3338 条研究记录','3398 条研究记录').replace('<a href="#NT04">','<a href="#BF07">反应</a><a href="#BF22">末跳</a><a href="#BF25">先后</a><a href="#BF37">局域</a><a href="#BF44">比较</a><a href="#BF57">日期</a><a href="#NT04">',1)
reg=reg.replace('<button data-cat="NT"', '<button data-cat="BF" aria-pressed="false">冻结与先后</button><button data-cat="NT"',1).replace('<article id="NT01">',pieces+'<article id="NT01">',1)
reg=reg.replace('<details id="proof-no-program">','<details id="proof-before-freeze"><summary>第四十九版　当一切变化都不再可能</summary>'+''.join(chapters)+'</details><details id="proof-no-program">',1)
reg=reg.replace('No-Program-v48.html">本版导读','Before-Freeze-v49.html">本版导读').replace('Scale-Return-v47a.html">上版导读','No-Program-v48.html">上版导读')
reg=reg.replace('<p>第四十八版 NT01–76。','<p>第四十九版 BF01–60。反应终点、局域量子跳、事件顺序与日期。</p><p>第四十八版 NT01–76。',1)
assert '研究索引　·　49</small>' in reg and '3398 条研究记录' in reg
assert reg.count('<article id=')==3398
assert len(descriptions)==len(references)==60
idx.write_text(reg,'utf8')
with sync_playwright() as pw:
    b=pw.chromium.launch()
    t=b.new_page()
    t.goto(page.as_uri())
    t.evaluate("document.fonts.ready")
    assert t.locator('.katex-error').count()==0
    assert t.locator('main .katex-display').count()==41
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
    see('record','5.00'); see('age','4.00')
    assert t.locator('#south').get_attribute('y')==t.locator('#north').get_attribute('y')=='187'
    capture('field')
    z=t.locator('#zz').get_attribute('d')
    slide('day',15)
    assert z==t.locator('#zz').get_attribute('d')
    see('age','10.00')
    slide('day',0)
    see('age','还在变化'); see('pct','已反应体积 0.00%')
    slide('day',5); slide('delay',8)
    see('record','5.00');see('age','还在变化')
    slide('day',12);see('age','4.00')
    t.locator('#choice button').last.click()
    assert t.locator('#race').is_visible()
    see('infty','18.18%'); capture('race')
    slide('bias',50)
    see('infty','无法成立'); see('p2048','1.76%')
    slide('bias',80);see('infty','75.00%');see('p2048','75.00%')
    t.locator('#choice button').first.click()
    assert t.locator('#sphere').is_visible()
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==30 and max(heights)<982
    assert t.locator('h2[id^=BF]').count()==60
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 49 版　　 ·　　 BF01–60　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==30
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="BF"]').click()
    assert t.locator('article:visible').count()==60
    t.locator('#BF21 a[href="#proof-before-freeze"]').click()
    t.locator('#proof-before-freeze[open]').wait_for()
    assert t.locator('#proof-before-freeze .katex').count()>85
    assert t.locator('article[id^=BF] a[href^="Before-Freeze-v49"]').count()==60
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")