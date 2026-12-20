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


name='After-Possibility-v45-Proofs'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (NP[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['NP%02d'%i for i in range(1,69)]
old=json.loads(read(out/'Proof-Register-v44.json'))
assert len(old)==3030
descriptions=["分清有解、每解皆有、概率一与是否较晚。","只规定禁止共现、允许删减的规则不能强迫新增事实。","固定无向树层图与完整既有半区，只以有限改动检验合法性。","图距给相对层次，解释为后来仍须附加语义。","有限新增的精确代价由点数、横向树块数与纵向跳空数给出。","只保留过去的解在 h≤J(q−2) 严格稳定，超过阈值有最小联合改动数。","超过阈值后唯一完整实现为全占，无须解对称或另加最大性。","给定位置的必然占据有对任意外界都有效的有限柱形证据。","低于或等于阈值时任意有限截止层和无限延伸都能严格稳定。","临界场上保留全部输入对称的稳定解恰好是截止层族。","无侧壁有限横截面在任何正场下都强制全占，并有一致热误差界。","有限正逆温下每个有限图样有正概率，每个未钉层几乎必有无穷占点和空点。","临界横向树球的占空比可用子枝递推精算。","临界时先取无限体积极限再降温给全占，空壁下相反次序给全空。","沿场为临界值减 α/β 的曲线，α 小于阈值时所有无限 Gibbs 解都趋全占。","α 达到或超过窗口阈值时空外壁的逐层占率有统一小上界。","后一侧包括等号，任意截止层都可作无限 Gibbs 解的零温局部极限。","以局部量子地态式及共同占位的 Born 分布明确待判事件。","一般非负边割模型中，每个稳定解都占据某点恰当有有限强迫证据。","抽象过去半区即使只给单射保边嵌入也确定余下层次到自同构。","局部投影后降能幅度与横场平方和控制指定图样的概率。","有界横场权重不平方可和时，任意地态的占位分布都无原子。","临界时小强度可保留空原子恰当平方可和且等代价翻转权重比有界。","等代价权重比无界时独立叠加排除一切有限新增原子。","图样中来自更低代价的单翻边数至多是块数与跳空数之和的两倍。","临界小横场下存在正空概率地态的显式强度范围。","相同权重放在主干或侧枝可使判据一真一假。","亚临界平方可和给有限新增期望控制，超临界排除有限新增原子。","正横场有限盒极限保留每个有限图样，亚临界平方可和下有正空原子。","在有限占集的平方可和空间构造候选算符。","平方可和时按占点数分块，缺陷核为零。","任意强度下空概率的最大值由有限占集算符的底本征投影决定。","对已有空区的所有有限填补不等式等价于一个有界流证书。","证书存在不保证有对称证书，若要求联合律对称则强制全占。","有限约束净流必闭合，不能单独充当严格无环的先后。","定义域保持割投影时正规本征态的单桥净流必须为零。","有限总电阻离散直线有只在两端耦合的非负闭型。","同一局部算符配不同端点相位可得概率相同而反向的单桥流。","标定净流后，对称流量与行缺额仍可改变停止概率。","根停止概率的范围由剩余质量的最大邻域缺口给出。","无偏重根排除单端无限词的正概率，不能由此断定现实现在无偏。","有限窗及相邻窗表给双向无限历史概率的精确上下界。","双向条件延伸和最大循环流构造达到两界。","每个指定的有限观察半径都容许局部完全相同、全局终局不同的两律。","撤掉无偏性，同一个正概率的完整过去可以有不同永久继续率。","全部窗口恢复无限概率，已知有限部分一阶矩时有锐误差界。","一份固定势、定能量和独立循环变量的自然机械约束。","同一完整来路允许立即反弹、任意等待反弹或永久吸收的最大参数解。","正则同能轨道的转向时间在一列临界横向动量附近无界。","普通转向的解析最大轨道可在紧累计窗逼近全部等待极限。","均匀入射通量使同一族轨道依概率趋向立即反弹。","一致可积偏置或按驻留加权不改变此极限，集中制备可以改变。","临界转向的三次退化给两侧延迟主项与明确常数。","固定正延迟所需的相对精度随临界层按幂缩小。","自然通量下正延迟尾率可精算，尽管概率趋零，高阶矩仍可发散。","用相对熵量化把罕见等待提升为固定概率的最低领先偏置。","Jacobi 补点允许异角局部最短拼接，排除同角折返的局部最短性。","同一批轨道的紧累计窗极限永久停下，完整度量弧的极限却穿过补点。","固定同一组严格正权重，两种层排布的空原子临界强度相差两倍。","试态与单点对角化把固定场强问题化为各层的能量比较。","含临界等号的零尾模型有一致正谱隙。","足够小的总和可控正尾保留空原子和临界值。","无权标签在所有合并下一致时，布尔出现表只能是全有或全无的混合。","任意无权合并相容排除正有限的可加事件总数。","每次合并误差至多 δ 时正有限总数概率至多 2δ。","有限计数界的常数可达，布尔表的部分出现也有统一上界。","随机二分证明布尔界，保权合并则完全容许恰好一次出现。","区分静态强迫、可实现性、抽样与客观流逝的结论边界。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='可行与必然',title=h,entry=s+' ['+k+'](current.md)',source='work/after-possibility/current.md'))
(out/'Proof-Register-v45.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:16.8px;line-height:1.81}section:is(:nth-child(7),:nth-child(8),:nth-child(16),:nth-child(25),:nth-child(29),:nth-child(31)){font-size:16.1px;line-height:1.75}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(NP\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>可以发生，为什么一定会发生 · 第四十五版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v45.html'
reg=read(out/'Proof-Register-v44.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-after-possibility">第 45 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　44</small>','研究索引　·　45</small>').replace('3030 条研究记录','3098 条研究记录').replace('<a href="#NC07">','<a href="#NP07">强迫</a><a href="#NP23">量子</a><a href="#NP50">反弹</a><a href="#NP64">计数</a><a href="#NC07">',1)
reg=reg.replace('<button data-cat="NC"', '<button data-cat="NP" aria-pressed="false">可行与必然</button><button data-cat="NC"',1).replace('<article id="NC01">',pieces+'<article id="NC01">',1)
reg=reg.replace('<details id="proof-state-constraint">','<details id="proof-after-possibility"><summary>第四十五版　可以发生，为什么一定会发生</summary>'+''.join(chapters)+'</details><details id="proof-state-constraint">',1)
reg=reg.replace('State-Constraint-v44.html">本版导读','After-Possibility-v45.html">本版导读').replace('Orbit-Order-v43.html">上版导读','State-Constraint-v44.html">上版导读')
reg=reg.replace('<p>第四十四版 NC01–64。','<p>第四十五版 NP01–68。撤去历史极大性，检验局部强迫、量子地态、抽样与无权合并。</p><p>第四十四版 NC01–64。',1)
assert reg.count('<article id=')==3098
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
    assert len(heights)==34 and max(heights)<982
    assert t.locator('h2[id^=NP]').count()==68
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 45 版　　 ·　　 NP01–68　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==34
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="NP"]').click()
    assert t.locator('article:visible').count()==68
    t.locator('#NP40 a[href="#proof-after-possibility"]').click()
    t.locator('#proof-after-possibility[open]').wait_for()
    assert t.locator('#proof-after-possibility .katex').count()>180
    assert t.locator('article[id^=NP] a[href^="After-Possibility-v45-Proofs"]').count()==68
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
