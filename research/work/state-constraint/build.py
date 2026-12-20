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


name='State-Constraint-v44-Proofs'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (NC[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['NC%02d'%i for i in range(1,65)]
old=json.loads(read(out/'Proof-Register-v43a.json'))
assert len(old)==2966
descriptions=["无时序数据的五种条件结论与适用范围见 NC03–53。","遗忘发生次数后，单点像无法区分一次或重复出现。","正则超曲面与辛形式确定无参数特征叶。","局部保向重标号可扩为保持约束面的环境辛变换。","该对称下任何自然的有限可加弧长为零。","固定原始形式可恢复作用量，换全微分能改变尾长完备性。","有向特征线的首次吸收入点不能与后来的代表局部对称。","正向不变类若从外部首次进入，入点的所有局部同调为零。","紧致正则模型能让指定全部读数永久归零而底层运动继续。","所有阶局部动力学运算封闭仍不保证逆向有限流封闭。","主约束的二阶响应给单方向尺度，主约束自身向量场仍为零。","多个独立约束确定规范方向上的度量，不选一条历史。","加权非负微分算符的核只容许平行分量。","当常数属于闭型零空间，全部同名静态效应的压缩与系数无关。","有限质量下常数属于 Friedrichs 零空间恰当两端电阻都无限。","幂族本质自伴恰当 γ≤9/4，临界也成立。","逐点双交换子上界给内蕴距离积分。","同一物理核、自伴实现各自唯一，尾长仍在 γ=1 分界。","平均代价、逐点上限和强制同端值会给不同距离。","全体局部相位扰动的精确代价能恢复距离系数。","扩充空间保留旧初域的全部向量作用时，本质自伴迫使正交直和。","相同径向算符的端点可以是球极或曲率奇点。","整个左侧的所有局部谱矩都相同仍不定远端长度。","对指定单调拼接对，一个非局部正参数响应严格分开二者。","单个左探头的谱响应恢复右侧边界能量。","已知左侧与完整响应曲线时，弦对应唯一恢复右尾长度。","光滑自由系数族中，任意有限个不同谱点可独立局部调节。","有限次精确询问整个左侧压缩预解算符仍不足以保证判别尾长。","补入超静态时间后，同径向潮汐及有限固有时仍有相反延拓结论。","四维静态尘埃模型有局部完全相同而全局拓扑不同的两种开区。","射影面模型中缩短的反向闭路排除径向类时线的正则延拓。","二阶尺度在退化点按距离平方衰减时，有限长曲线不能进入或离开。","非负 C³,¹ 约束在二阶尺度全零点自动满足上述障碍。","每个较弱的 C³,α 类均有有限抵达反例，另有对数阈值。","全部可加副本的精确守恒酉表等价于能级分块和整数关系格。","有理秩一时只剩倍率和平移，更高秩一般有不可数多方向。","两组相同守恒表和三个相同相位点能给不同的居中者。","二维三个、高维两个整数独立精确位移确定无向稠密直线，且界最优。","已知非零耦合图为树时单份守恒群确定生成元到倍率和平移。","四边形反例及一般实线性限制的维数判据。","精确单份许可表的正容差小于谱直径时可恢复全部相对能级。","固定独立有限辅助与总能量守恒不能精确实现非守恒系统酉。","给定平稳态，单份能级分块就能判断子代数的全部时间关联是否恒定。","无孤点的耦合图在站点两时关联中必有区别。","全态酉协变与允许独立正倍率的拼合迫使非零差比可加。","再给三能级族可测性只余正负对数方向或全零。","同态全部幂的精确等权不足，近等权下总差一致有界则足够。","全幂近保分布置换的稳定性等价于总量来自对数权重。","固定候选流下以分支可达空间描述允许的全部有限等待历史。","删除最后等待的迹配对给全盲的有限代数检验。","若有等待可读，至多需要不同权本征矢的无序对数那么多段。","平均保态仪器可达到该上限，即使频率重合也有效。","逐分支协变与初态不变给全盲，内部实现和实际记录需另证。","区分标签合并、后继存在、几何延拓和客观流逝。","在不含邻近首次进入点的盒里，正则叶内的保向重标号仍保持终态类。","只由这些资料给出的自然局部有限长度测度，支撑包含于入点集的闭包。","可使每个中心后段位置均为别的入点的极限，指定读数及全部局部导数仍相同。","邻近各组入点的计数极限给中心后段的长度比。","计数极限与光滑适配图无关，因而所有全局自同构都逐点固定中心后段。","只改其他叶的入点分布，可保持中心读数不动而将计数总长从无限改为有限。","在闭终态类和入点闭包的任意小 Hausdorff 误差内，计数总长可有限或无限。","任意叶内局部伸缩可用收缩的横向管实现，终态类随之趋回原值。","在指定资料拓扑中，连续自然输出至多分辨次序和重合，半连续有限可加弧长为零。","即使另给逐项光滑收敛的平坦标量族，稳定性障碍仍然成立。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='从状态推时间',title=h,entry=s+' ['+k+'](current.md)',source='work/state-constraint/current.md'))
(out/'Proof-Register-v44.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.3px;line-height:1.88}section:is(:nth-child(1),:nth-child(9),:nth-child(10)){font-size:17.1px;line-height:1.87}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(NC\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>只给状态和关系，能推出时间吗 · 第四十四版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v44.html'
reg=read(out/'Proof-Register-v43a.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-state-constraint">第 44 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　43a</small>','研究索引　·　44</small>').replace('2966 条研究记录','3030 条研究记录').replace('<a href="#SR15">','<a href="#NC07">入点</a><a href="#NC18">尾长</a><a href="#NC26">反演</a><a href="#NC54">结论</a><a href="#NC59">邻近历史</a><a href="#NC63">稳定性</a><a href="#SR15">',1)
reg=reg.replace('<button data-cat="DS"', '<button data-cat="NC" aria-pressed="false">从状态推时间</button><button data-cat="DS"',1).replace('<article id="DS01">',pieces+'<article id="DS01">',1)
reg=reg.replace('<details id="proof-positive-boundary">','<details id="proof-state-constraint"><summary>第四十四版　只给状态和关系，能推出时间吗</summary>'+''.join(chapters)+'</details><details id="proof-positive-boundary">',1)
reg=reg.replace('Orbit-Order-v43.html">本版导读','State-Constraint-v44.html">本版导读').replace('Local-Response-v41.html">上版导读','Orbit-Order-v43.html">上版导读')
reg=reg.replace('<p>补注 DS01–10。','<p>第四十四版 NC01–64。撤去预设时序，检验静态关系能否确定路径、间隔和后继事件。</p><p>补注 DS01–10。',1)
assert reg.count('<article id=')==3030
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
    assert len(heights)==32 and max(heights)<982
    assert t.locator('h2[id^=NC]').count()==64
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 44 版　　 ·　　 NC01–64　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==32
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="NC"]').click()
    assert t.locator('article:visible').count()==64
    t.locator('#NC40 a[href="#proof-state-constraint"]').click()
    t.locator('#proof-state-constraint[open]').wait_for()
    assert t.locator('#proof-state-constraint .katex').count()>180
    assert t.locator('article[id^=NC] a[href^="State-Constraint-v44-Proofs"]').count()==64
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
