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


name='Causal-End-v51'
parts=[read(p/f'part{i}.md').strip() for i in range(1,6)]
mdtext='\n\n'.join(parts)
assert list(map(int,re.findall(r'^第 (\d+) 轮',mdtext,re.M)))==list(range(826,866))
(p/'current.md').write_text(mdtext,'utf8')
references=[(m[1],m[2]) for m in re.finditer('^## (CE[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['CE%02d'%i for i in range(1,81)]
old=json.loads(read(out/'Proof-Register-v50.json'))
assert len(old)==3472
assert all('$' not in render(sec) for sec in mdtext.split('\n# '))
assert mdtext.count('$$')%2==0
descriptions=[r for i in range(1,6) for r in read(p/f'part{i}.txt').strip().splitlines()]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='因果网与重启',title=h,entry=s+' ['+k+'](current.md)',source='work/causal-end/current.md'))
(out/'Proof-Register-v51.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.6px;line-height:1.80}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(CE\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>如果宇宙没有统一的最后一刻 · 第五十一版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
panel=read(p/'panel.html').replace('__DATA__',read(p/'curves.json'))
doc=doc.replace('<body><main>','<body>'+panel+'<main>',1)
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v51.html'
reg=read(out/'Proof-Register-v50.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-causal-end">第 51 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　50</small>','研究索引　·　51</small>').replace('3472 条研究记录','3552 条研究记录').replace('<a href="#CF09">','<a href="#CE03">末点</a><a href="#CE28">共同过去</a><a href="#CE40">无声</a><a href="#CE58">几何</a><a href="#CE66">识别</a><a href="#CE75">静止</a><a href="#CF09">',1)
reg=reg.replace('<button data-cat="CF"', '<button data-cat="CE" aria-pressed="false">因果网与重启</button><button data-cat="CF"',1).replace('<article id="CF01">',pieces+'<article id="CF01">',1)
reg=reg.replace('<details id="proof-closed-grain">','<details id="proof-causal-end"><summary>第五十一版　如果宇宙没有统一的最后一刻</summary>'+''.join(chapters)+'</details><details id="proof-closed-grain">',1)
reg=reg.replace('Closed-Grain-v50.html">本版导读','Causal-End-v51.html">本版导读').replace('Before-Freeze-v49.html">上版导读','Closed-Grain-v50.html">上版导读')
reg=reg.replace('<p>第五十版 CF01–74。','<p>第五十一版 CE01–80。共同过去、事件网、相同历史和重启判据。</p><p>第五十版 CF01–74。',1)
assert '研究索引　·　51</small>' in reg and '3552 条研究记录' in reg
assert reg.count('<article id=')==3552
assert len(descriptions)==len(references)==80
idx.write_text(reg,'utf8')
with sync_playwright() as pw:
    b=pw.chromium.launch()
    t=b.new_page()
    t.goto(page.as_uri())
    t.evaluate("document.fonts.ready")
    assert t.locator('.katex-error').count()==0
    assert t.locator('main .katex-display').count()==mdtext.count('$$')//2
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
    see('delay','1.4')
    see('futures','2.987')
    path=t.locator('#actual').get_attribute('d')
    capture('active')
    slide('wait',0); see('futures','1.587')
    slide('wait',3.8); see('futures','5.387')
    t.locator('#must').click()
    assert t.locator('#wait').is_disabled()
    assert path==t.locator('#actual').get_attribute('d')
    see('futures','没有另一解')
    t.locator('#can').click();see('futures','5.387')
    t.locator('#choice button').last.click()
    assert t.locator('#sample').is_visible()
    capture('sampling')
    for b0 in (1.,1.5,1.75,2.,2.25,2.5,3.):
        slide('beta',b0)
        see('ao','有末点' if b0>1.5 else '无末点')
        see('bo','有末点' if b0<2.5 else '无末点')
        assert ('为零。' in t.locator('#limit').text_content())==(b0<=1.5 or b0>=2.5)
    t.locator('#choice button').first.click()
    assert t.locator('#freeze').is_visible()
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==40 and max(heights)<982
    assert t.locator('h2[id^=CE]').count()==80
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 51 版　　 ·　　 CE01–80　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==40
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="CE"]').click()
    assert t.locator('article:visible').count()==80
    t.locator('#CE21 a[href="#proof-causal-end"]').click()
    t.locator('#proof-causal-end[open]').wait_for()
    assert t.locator('#proof-causal-end .katex').count()>85
    assert t.locator('article[id^=CE] a[href^="Causal-End-v51"]').count()==80
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")