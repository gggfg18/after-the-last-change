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


name='One-Slice'
mdtext='\n\n'.join(read(p/(s+'.md')).strip() for s in ['guide','one','two','three','four','limit'])
refs=json.loads(read(p/'register.json'))
old=json.loads(read(out/'Proof-Register-v52.json'))
assert refs[16:]==old
references=[(v['id'],v['title']) for v in refs[:16]]
descriptions=[v['entry'].split(' [')[0] for v in refs[:16]]
assert all('## '+k+'　'+h in mdtext for k,h in references)
assert '$' not in render(mdtext)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.8px;line-height:1.78}section.tight{font-size:16px;line-height:1.69}section.small{font-size:15.6px;line-height:1.63}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(SS\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>一张快照，能证明宇宙永远停下了吗？</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'

panel='<div class="band" style="max-width:850px;background:#123c40;color:#eff7f5;padding:24px 6%;margin:auto"><style>@media print{.band{display:none}}.band a{color:#ffc685;margin-right:14px;display:inline-block}</style>最后一次变化之后　 /　单切片定理　·　研究补充<br><a href="#SS01">极值判据</a><a href="#SS05">相同快照</a><a href="#SS11">整体零值</a><a href="#SS13">不能合并的条件</a><a href="Proof-Register-Slice.html">已证清单</a></div>'
doc=doc.replace('<body><main>','<body>'+panel+'<main>',1)
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-Slice.html'
reg=read(out/'Proof-Register-v52.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-one-slice">单片补充 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　52</small>','研究索引　·　单片补充</small>').replace('3602 条研究记录','3618 条研究记录').replace('<a href="#FD43">','<a href="#SS01">单片</a><a href="#SS10">反例</a><a href="#SS11">体积</a><a href="#FD43">',1)
reg=reg.replace('<button data-cat="FD"', '<button data-cat="SS" aria-pressed="false">单片判据</button><button data-cat="FD"',1).replace('<article id="FD01">',pieces+'<article id="FD01">',1)
reg=reg.replace('<details id="proof-causal-fluid">','<details id="proof-one-slice"><summary>单片补充　从空间初值识别静止</summary>'+''.join(chapters)+'</details><details id="proof-causal-fluid">',1)
reg=reg.replace('Causal-Fluid-v52.html">本版导读','One-Slice.html">本版导读').replace('Causal-End-v51.html">上版导读','Causal-Fluid-v52.html">上版导读')
assert reg.count('<article id=')==3618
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
    t.add_style_tag(content='main h1{font-size:25px}')
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    t.evaluate("""document.querySelectorAll('section').forEach(e=>{if(e.offsetHeight>963)e.classList.add('tight');if(e.offsetHeight>963)e.classList.add('small')})""")
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==len(chapters) and max(heights)<982
    assert t.locator('h2[id^=SS]').count()==16
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 单片判据　　 ·　　 SS01–16　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==len(chapters)
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="SS"]').click()
    assert t.locator('article:visible').count()==16
    t.locator('#SS11 a[href="#proof-one-slice"]').click()
    t.locator('#proof-one-slice[open]').wait_for()
    assert t.locator('#proof-one-slice .katex').count()>85
    assert t.locator('article[id^=SS] a[href^="One-Slice"]').count()==16
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")