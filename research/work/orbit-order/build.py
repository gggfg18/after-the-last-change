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


name='Orbit-Order-v43-Proofs'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (GO[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['GO%02d'%i for i in range(1,45)]
old=json.loads(read(out/'Proof-Register-v42a.json'))
assert len(old)==2912
descriptions=["紧空间、全局双曲、类时收敛时，某点可由保时向全局等距移至其类时未来，当且仅当全时空为静态直积。","区分全历史等价、局部读数和实际记录，保留时空与时向。","一点的严格类时移动给出长度至少线性增长的最长段。","即使切片交叉，带符号距离仍精确记录乱序交点。","首次越级计数在双侧抽取任意给定长度，不要求单位类时向量紧致。","对角极限按有符号距离重排，得一条完整类时直线，再用经典分裂定理。","在非直积情形，等距轨道的全部过去沿类时线严格嵌套。","任意有限满支撑测度给出不变的下半连续数值。撤去时向也不能使三个严格相继点同轨。","任一紧柯西面与每个保时向等距像相交。最大真空发展中，前后完整切片资料不能在非直积重现。","过去包含完整柯西面时，两个严格类时相继点的开过去等距亦强迫静态直积。","非直积时，等距群紧性等价于有不变光滑柯西时间。","非 proper 的等距作用使连续不变函数在一段光线上取常值。","投影平均曲率方程在退化初面仍给局部 CMC 叶。","真空时间对称面若非平坦，平均曲率三次、总体积四次变化。","经典 Taub 真空区有精确的四次起步例，体积首项系数为负八。","非直积紧真空最大整体双曲发展中，同一平均曲率值至多对应一张紧 CMC 柯西面。","一张非零 CMC 面足以给出有限连续严格递增的过去或负未来四体积。","全时序相同的紧空间非平坦四维零宇宙学常数真空度规只差常倍率，不需光线完备。","存在一张 CMC 面时，非平凡同似会产生相等的归一化体积。","单调量取等迫使真空锥平坦，排除非平坦同似。","任一紧类空柯西面上某处的潮汐沿开稠密类时方向即时变化，前提是四维非平坦 Ricci 平坦。","真空曲率算子与 Hodge 星对易，将切向交换恒等式推广到所有方向。","真空 Bianchi 与波方程唯一性把一片上的曲率导数消失升级到全域。","非平坦局部对称真空的平行零方向可用横向潮汐范数唯一归一。","在紧类空面上积分，二阶矩阵恒等式排除非零无迹横向矩阵。","Jacobi 三阶项使非零曲率导数可由某些方向的潮汐变化检出。","撤去 CMC 假设。保时向全局同似微分同胚若倍率不为一，四维真空必为平坦全锥。","反复缩小紧面，有符号时距一致收敛到尺度协变的连续函数。","若存在内部零层，图方程和面积界迫其成为光滑全测地光状超曲面。","光状生成线保横截面积，与同似缩放矛盾。极限只能恒同号。","正层带紧，极限是最大过去固有时，另一时向同理。","截断法线的雅可比单调性与离散缩放迫使四体积具有精确四次律。","短切法线所占体积趋零，紧性给出经过每点的两侧校准段。","两侧光滑支撑与统一速度界给出局部 C¹,¹ 正则性。","沿最大法线分部积分得到波算子不等式，精确体积律强迫等号。","弱 Bochner 等式恢复光滑锥，四维 Ricci 平坦使底为常负曲率。","非常数的共形因子只可能把紧双曲底的一个全锥变成反向锥。","同一最大真空发展的保时序自同构必为常倍率同似。","全锥不能作为同一柯西初值的真子发展延过锥尖。","完整时序允许类时同轨的全部例外是静态平坦直积和紧双曲底全锥。","两个例外都保留可加间隔；锥的两种真空代表甚至可颠倒固有时长短。","正宇宙学常数、非紧、仅局部比较及非双射各有反例。","几何差异、内部记录和时空是否还能延续应分别判断。","文献状态和下一轮待检验的正宇宙学常数边界。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='时序与等距',title=h,entry=s+' ['+k+'](current.md)',source='work/orbit-order/current.md'))
(out/'Proof-Register-v43.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:16.5px;line-height:1.80}section:is(:nth-child(13),:nth-child(18),:nth-child(20)){font-size:15.7px;line-height:1.73}th:first-child{width:30%}div.math{overflow:visible}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(GO\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>没有钟，宇宙会重复同一刻吗 · 第四十三版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v43.html'
reg=read(out/'Proof-Register-v42a.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-orbit-order">第 43 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　42a</small>','研究索引　·　43</small>').replace('2912 条研究记录','2956 条研究记录').replace('<a href="#FM03">','<a href="#GO40">分类</a><a href="#GO07">先后</a><a href="#GO21">潮汐</a><a href="#FM03">',1)
reg=reg.replace('<button data-cat="SR"', '<button data-cat="GO" aria-pressed="false">时序与等距</button><button data-cat="SR"',1).replace('<article id="SR01">',pieces+'<article id="SR01">',1)
reg=reg.replace('<details id="proof-bounded-spin">','<details id="proof-orbit-order"><summary>第四十三版　没有钟，宇宙会重复同一刻吗</summary>'+''.join(chapters)+'</details><details id="proof-bounded-spin">',1)
reg=reg.replace('Field-Memory-v42.html">本版导读','Orbit-Order-v43.html">本版导读')
reg=reg.replace('<p>第四十二版 FM01–72，','<p>第四十三版 GO01–44。由场与寄存器改查几何，撤去特殊切片，给出真空重现分类和潮汐变化判据。</p><p>第四十二版 FM01–72，',1)
assert reg.count('<article id=')==2956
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
    assert len(heights)==22 and max(heights)<982
    assert t.locator('h2[id^=GO]').count()==44
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 43 版　　 ·　　 GO01–44　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==22
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="GO"]').click()
    assert t.locator('article:visible').count()==44
    t.locator('#GO40 a[href="#proof-orbit-order"]').click()
    t.locator('#proof-orbit-order[open]').wait_for()
    assert t.locator('#proof-orbit-order .katex').count()>180
    assert t.locator('article[id^=GO] a[href^="Orbit-Order-v43-Proofs"]').count()==44
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
