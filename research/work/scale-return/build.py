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


name='Scale-Return-v47a'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (SC[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['SC%02d'%i for i in range(1,33)]
old=json.loads(read(out/'Proof-Register-v47.json'))
assert len(old)==3230
descriptions=["有限日期的三位极限出现精确静止，区内能否分辨两个日期有一个锐半径。","用同一固定微观规律复现已准备的平均轨迹，限定初态与反应律的区别。","存位先升后降，校验位单调上升至同一末值。","共同分位同时安排四类操作，校验位只从第一存位复制。","可逆门把清空的旧标签交给粒子，程序不预填符号。","每条线的相邻跃迁给一个固定的非负局部生成元。","把日期编进位置，所有内部部件只在起点准备。","相位为四分之一周期的平移包残差为宽度负三次方阶。","只在试探波支撑上检查非对易门，绕开全位置换基的障碍。","控制全部分位的过键过渡层，恢复整张寄存器联合分布。","朝外传播的频率分量在后方有任意阶的核衰减。","键上总误差可积，直线三位在整个实时间轴上一致收敛。","按比例扩大观察范围，在较早日期以内的整个区域态丧失区分力。","越过门槛后，输入载荷的位置给出严格正的日期区分力。","有限次守恒操作对任意非负等待安排渐近无差别。","额外允许产生一粒子时，真空的两时关联仍会改变。","把四条线接成大环，固定日期的所有局部极限不变。","第二次过键让原输入回来，先取极限再问永久会改变答案。","对所有混合态自治的有限个期望将时间平移表的秩一致限制住。","有限时精确停止迫使平移表具有任意大的秩。","允许同矩态的未来有小误差，用距离对偶得到低秩逼近。","有固定小误差时，历史长度增长仍要求至少对数阶的期望个数。","相同规律和相同逐时局部极限过去仍可容纳任意晚的入射。","第五轨初始粒子数不同，完整微观数据并未分叉。","微观真空保持静止，放大时间的未来却未必由局部极限态确定。","区分有限视域、物质静止、全部可能性消失和客观流逝。","任意半径下区内最优区分距离恰趋于可见位置表的总变差。","格点读数的弱收敛给足以匹配的反向界。","有两轨时由中心差反推共同分位，再反推出日期。","单轨部分的偏移密度严格递减，给出有理数符号验证。","全链单读最优成功率有精确式，固定有限间隔仍有错误。","间隔小于波包宽度对应的时间量级时，全局区分距离也趋零。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='远处的信号',title=h,entry=s+' ['+k+'](current.md)',source='work/scale-return/current.md'))
(out/'Proof-Register-v47a.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.8px;line-height:1.88}section:is(:nth-child(1),:nth-child(2),:nth-child(3),:nth-child(4),:nth-child(6),:nth-child(9),:nth-child(11),:nth-child(13),:nth-child(20),:nth-child(28),:nth-child(31)){font-size:17.2px;line-height:1.82}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(SC\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>停止的信号，能在远处找回来吗 · 第四十七版补篇</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
from position_test import z_age,alpha
data=dict(z=[z_age(j/200) for j in range(501)],best=[z_age(alpha+j/100) for j in range(151)])
panel=read(p/'panel.html').replace('__MODEL__',json.dumps(data,separators=(',',':')))
doc=doc.replace('<body><main>', '<body>'+panel+'<main>',1)
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v47a.html'
reg=read(out/'Proof-Register-v47.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-scale-return">第 47 版补篇 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　47</small>','研究索引　·　47a</small>').replace('3230 条研究记录','3262 条研究记录').replace('<a href="#KP15">','<a href="#SC13">观察半径</a><a href="#SC18">绕回</a><a href="#SC20">有限期望</a><a href="#SC23">入射</a><a href="#SC31">最优读数</a><a href="#KP15">',1)
reg=reg.replace('<button data-cat="KP"', '<button data-cat="SC" aria-pressed="false">远处的信号</button><button data-cat="KP"',1).replace('<article id="KP01">',pieces+'<article id="KP01">',1)
reg=reg.replace('<details id="proof-kept-past">','<details id="proof-scale-return"><summary>第四十七版补篇　停止的信号，能在远处找回来吗</summary>'+''.join(chapters)+'</details><details id="proof-kept-past">',1)
reg=reg.replace('Kept-Past-v47.html">本版导读','Scale-Return-v47a.html">本版导读').replace('Origin-Weights-v46.html">上版导读','Kept-Past-v47.html">上版导读')
reg=reg.replace('<p>第四十七版 KP01–70。','<p>第四十七版补篇 SC01–32。观察半径、入射资料和封闭条件。</p><p>第四十七版 KP01–70。',1)
assert reg.count('<article id=')==3262
assert len(descriptions)==len(references)==32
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
    assert t.locator('#all').text_content()=='93.17%' and t.locator('#one').text_content()=='50.00%'
    t.locator('#radius').evaluate("e=>{e.value='180'; e.dispatchEvent(new Event('input'))}")
    assert t.locator('#one').text_content()==f'{50*(1+z_age(.5)):.2f}%'
    t.locator('#gap').evaluate("e=>{e.value='10'; e.dispatchEvent(new Event('input'))}")
    assert t.locator('#all').text_content()=='74.11%'
    t.reload()
    t.set_viewport_size({'width':970,'height':1200})
    t.locator('#compare').screenshot(path=str(p/'compare.png'))
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==16 and max(heights)<982
    assert t.locator('h2[id^=SC]').count()==32
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 47 版补篇　　 ·　　 SC01–32　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==16
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="SC"]').click()
    assert t.locator('article:visible').count()==32
    t.locator('#SC21 a[href="#proof-scale-return"]').click()
    t.locator('#proof-scale-return[open]').wait_for()
    assert t.locator('#proof-scale-return .katex').count()>85
    assert t.locator('article[id^=SC] a[href^="Scale-Return-v47a"]').count()==32
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
