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


name='Autonomous-Echo-v41a'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (AF[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['AF%02d'%i for i in range(1,10)]
old=json.loads(read(out/'Proof-Register-v41.json'))
assert len(old)==2815
descriptions=[
'用内部运动代替外部的重复触发与写入安排。',
'两个间隔来自指针的不同初始偏置，没有改变完整哈密顿量。',
'四个指针的动能、振子、控制与写入全部进入同一个有下界的生成元。',
'三次平移位移归零，相位正交，第四次相互作用把理想结果写入寄存位。',
'在初始振子均能受限时，有限窗口的真实态误差为质量参数平方根的倒数阶。',
'光滑截断仅作参照估计，远时作用区内自由波包振幅有可积衰减。',
'在任意一个足够晚的时刻只读一次，错误概率一致不超过常数除以质量参数。',
'两种准备的几何相同，有限振子叠加下全体能量矩相同，末态记录可分。',
'记录依赖无界的内部坐标。纯点谱回归会破坏永久保证。'
]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='自治回声补注',title=h,entry=s+' ['+k+'](current.md)',source='work/autonomous-echo/current.md'))
(out/'Proof-Register-v41a.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section:nth-child(4){font-size:15.7px}th:first-child{width:10%}div.math{overflow:visible}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(AF\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>四个内部指针 · 第四十一版补注</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v41a.html'
reg=read(out/'Proof-Register-v41.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-autonomous-echo">补注 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　41</small>','研究索引　·　41a</small>').replace('2815 条研究记录','2824 条研究记录').replace('<a href="#LR04">','<a href="#AF07">任意晚查询</a><a href="#AF08">装置与引力</a><a href="#LR04">',1)
reg=reg.replace('<button data-cat="LR"', '<button data-cat="AF" aria-pressed="false">自治回声补注</button><button data-cat="LR"',1).replace('<article id="LR01">',pieces+'<article id="LR01">',1)
reg=reg.replace('<details id="proof-near-change">','<details id="proof-autonomous-echo"><summary>第四十一版补注　四个内部指针</summary>'+''.join(chapters)+'</details><details id="proof-near-change">',1)
reg=reg.replace('<p>第四十一版 LR01–54。','<p>补注 AF01–09。把三次触发与一次写入放进同一个自治系统，给出永久的一次查询界和静态尘埃模型。</p><p>第四十一版 LR01–54。',1)
assert reg.count('<article id=')==2824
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
    t.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 41 版补注　　 ·　　 AF01–09　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==5
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="AF"]').click()
    assert t.locator('article:visible').count()==9
    t.locator('#AF07 a[href="#proof-autonomous-echo"]').click()
    t.locator('#proof-autonomous-echo[open]').wait_for()
    assert t.locator('#proof-autonomous-echo .katex').count()>20
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
test=sp.check_output([sys.executable,'-B','-W','error',str(p/'pulse_check.py')])
print(test.decode().strip())
(p/'checks.txt').write_bytes(test)
files=[pdf,page,idx,out/'Proof-Register-v41a.json',p/'current.md',p/'build.py',p/'pulse_check.py',p/'checks.txt']
docs={k.relative_to(p.parents[1]).as_posix():k.read_bytes() for k in files}
docs['README.txt']='第四十一版补注。PDF、离线 HTML、补注源稿和可单独执行的 pulse_check.py 在包内。合并清单 HTML 与 JSON 包含 2824 条记录。若须重建排版，请将本包与 Local-Response-v41-Research.zip 解压在同一根目录。需要同版 Python 依赖。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/(name+'.zip')
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    for k,v in docs.items():assert z.read(k)==v
print('Archive, supplementary register and source verified')
