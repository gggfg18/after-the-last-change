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


name='Positive-Boundary-v43a'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (DS[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['DS%02d'%i for i in range(1,11)]
old=json.loads(read(out/'Proof-Register-v43.json'))
assert len(old)==2956
descriptions=[
'固定正宇宙学常数，完整光滑紧未来边界条件下的类时重现判据。',
'Nariai 是有非零无迹潮汐、允许类时重现的非光滑边界反例。',
'未来零测地完备与 L30 将整个时序的自同构缩成等距。',
'横截零测地线与共形边界唯一性保证等距光滑延拓。',
'重标度 Weyl 电部的范数乘边界体积是有限不变测度。',
'圆球上的逃逸共形变换压缩除一点外的全体，迫使边界电部恒零。',
'边界共形像不相对紧时，由共形初值唯一性得到标准全德西特。',
'边界像相对紧时，测地规范恢复共同领圈与紧的时空等距群。',
'除标准德西特外，边界条件下均有不变光滑柯西时标。射影商给局部相同、整体不同的例子。',
'在所述完整边界条件下，非局部德西特真空的任一整片均有一处瞬时潮汐变化。'
]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='正宇宙学常数',title=h,entry=s+' ['+k+'](current.md)',source='work/positive-boundary/current.md'))
(out/'Proof-Register-v43a.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:16px;line-height:1.77}section:nth-child(n+6){font-size:15.3px;line-height:1.69}th:first-child{width:10%}div.math{overflow:visible}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(DS\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>宇宙学常数为正时，日期还能重现吗 · 第四十三版补注</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v43a.html'
reg=read(out/'Proof-Register-v43.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-positive-boundary">补注 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　43</small>','研究索引　·　43a</small>').replace('2956 条研究记录','2966 条研究记录').replace('<a href="#GO40">','<a href="#DS01">正宇宙学常数</a><a href="#DS02">反例</a><a href="#DS10">潮汐</a><a href="#GO40">',1)
reg=reg.replace('<button data-cat="GO"', '<button data-cat="DS" aria-pressed="false">正宇宙学常数</button><button data-cat="GO"',1).replace('<article id="GO01">',pieces+'<article id="GO01">',1)
reg=reg.replace('<details id="proof-orbit-order">','<details id="proof-positive-boundary"><summary>第四十三版补注　宇宙学常数为正时，日期还能重现吗</summary>'+''.join(chapters)+'</details><details id="proof-orbit-order">',1)
reg=reg.replace('<p>第四十三版 GO01–44。','<p>补注 DS01–10。比较正宇宙学常数下有无完整光滑边界时的日期重现条件。</p><p>第四十三版 GO01–44。',1)
assert reg.count('<article id=')==2966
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
    print('Section heights',t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)'))
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 43 版补注　　 ·　　 DS01–10　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==5
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="DS"]').click()
    assert t.locator('article:visible').count()==10
    t.locator('#DS09 a[href="#proof-positive-boundary"]').click()
    t.locator('#proof-positive-boundary[open]').wait_for()
    assert t.locator('#proof-positive-boundary .katex').count()>20
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
test=sp.check_output([sys.executable,'-B','-W','error',str(p/'boundary_test.py')])
print(test.decode().strip())
(p/'checks.txt').write_bytes(test)
files=[pdf,page,idx,out/'Proof-Register-v43a.json',p/'current.md',p/'build.py',p/'boundary_test.py',p/'checks.txt']
docs={k.relative_to(p.parents[1]).as_posix():k.read_bytes() for k in files}
docs['README.txt']='第四十三版补注。PDF、离线 HTML、补注源稿和可单独执行的 boundary_test.py 在包内。合并清单 HTML 与 JSON 包含 2966 条记录。若须重建排版，请将本包与 Orbit-Order-v43-Research.zip 解压在同一根目录。需要同版 Python 依赖。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/(name+'.zip')
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    for k,v in docs.items():assert z.read(k)==v
print('Archive, supplementary register and source verified')
