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


name='Bounded-Spin-v42a'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (SR[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['SR%02d'%i for i in range(1,17)]
old=json.loads(read(out/'Proof-Register-v42.json'))
assert len(old)==2896
descriptions=["区分总能量约束和装置内部的类空对易。","有限维简并寄存器与场用固定酉共轭实现自治动力学。","精确乘积空白的应力增量是与消息无关的光滑动量二阶矩。","用统一储备配平不同门槛，固定几何、源和总应力。","对每个正误差可选固定门槛，在每个足够晚的日期读对正负。","固定角度模型的指定读法有严格正的极限错误，给出两侧界。","端点酉极限与高斯振子噪声迫使两支有限寄存器极限态支撑相交。","改用起初相关的寄存器可去掉极限误差，已更改制备。","原始正则场类空对易迫使单一涂抹耦合的矩阵生成元为常数。","常矩阵条件下两支寄存器趋于同一态，即使逐日最佳读取也只剩猜测。"]
descriptions.extend([
'撤去单一坐标及酉共轭要求，明列有限多路相互作用与弱微分条件。',
'若场满足类空对易，有限多路有界非线性余项只能独立于场。',
'对类空对易关系再作混合时间微分，线性耦合和内部生成元同时分块。',
'能量有下界排除均匀坐标线性力。不同动量耦合的相干性消失。',
'多路模型有相对稠密的晚期近盲日期，也可有任意晚的可读日期。',
'若有限寄存器全矩阵代数也点局域，光滑有限多路场耦合必退化。'
])
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='寄存器补注',title=h,entry=s+' ['+k+'](current.md)',source='work/bounded-spin/current.md'))
(out/'Proof-Register-v42a.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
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
body=re.sub(r'<h2>(SR\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>谁来把这一位消息抄下来 · 第四十二版补注</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v42a.html'
reg=read(out/'Proof-Register-v42.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-bounded-spin">补注 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　42</small>','研究索引　·　42a</small>').replace('2896 条研究记录','2912 条研究记录').replace('<a href="#FM03">','<a href="#SR15">多路上限</a><a href="#SR07">极限误差</a><a href="#SR10">因果限制</a><a href="#FM03">',1)
reg=reg.replace('<button data-cat="FM"', '<button data-cat="SR" aria-pressed="false">寄存器补注</button><button data-cat="FM"',1).replace('<article id="FM01">',pieces+'<article id="FM01">',1)
reg=reg.replace('<details id="proof-moving-proof">','<details id="proof-bounded-spin"><summary>第四十二版补注　谁来把这一位消息抄下来</summary>'+''.join(chapters)+'</details><details id="proof-moving-proof">',1)
reg=reg.replace('<p>第四十二版 FM01–72，','<p>补注 SR01–16。寄存器初始严格独立时的成本、极限误差和因果限制。</p><p>第四十二版 FM01–72，',1)
assert reg.count('<article id=')==2912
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
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 42 版补注　　 ·　　 SR01–16　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==8
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="SR"]').click()
    assert t.locator('article:visible').count()==16
    t.locator('#SR15 a[href="#proof-bounded-spin"]').click()
    t.locator('#proof-bounded-spin[open]').wait_for()
    assert t.locator('#proof-bounded-spin .katex').count()>20
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
test=sp.check_output([sys.executable,'-B','-W','error',str(p/'spin_check.py')])
print(test.decode().strip())
(p/'checks.txt').write_bytes(test)
files=[pdf,page,idx,out/'Proof-Register-v42a.json',p/'current.md',p/'build.py',p/'spin_check.py',p/'checks.txt']
docs={k.relative_to(p.parents[1]).as_posix():k.read_bytes() for k in files}
docs['README.txt']='第四十二版补注。PDF、离线 HTML、补注源稿和可单独执行的 spin_check.py 在包内。合并清单 HTML 与 JSON 包含 2912 条记录。若须重建排版，请将本包与 Field-Memory-v42-Research.zip 解压在同一根目录。需要同版 Python 依赖。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/(name+'.zip')
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    for k,v in docs.items():assert z.read(k)==v
print('Archive, supplementary register and source verified')
