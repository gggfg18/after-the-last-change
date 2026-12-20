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


name='No-Program-v48'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (NT[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['NT%02d'%i for i in range(1,77)]
old=json.loads(read(out/'Proof-Register-v47a.json'))
assert len(old)==3262
descriptions=["无预排日期时，分别检验路径冻结、宏观停止和内部证据。","固定冻结、路径最终静止、可逆一步与平衡的含义。","后继提议总速率一致有界时，任何有限区间几乎必然无无限见证链。","每次真实改变后局部可逆且不存在无限接力时，活动路径不能有限进入永久冻结。","条件可动概率下界和初始相对熵约束任一日期的平均可动块数。","以同一路径核和一次初始相对熵控制多个观察窗中的全域静止概率。","互不干扰的可动块给任意长延迟下两日差异数的概率下界。","独立三态块可取等号，正温允许原本就冻结的特殊准备。","详细平衡给期望速度平方与相对熵下降速度之间的矩阵界。","按偏差逐次减半累加时间，得到不依赖混合封闭的有限到达障碍。","非平衡熵由有二次压力下界的倾斜族解释时，偏差每过半有统一时间成本。","有限温全支撑自旋用条件方差和作用图染色控制非均匀倾斜响应。","允许任意强局部倾斜，仍有按自旋均值偏差平方的一致控制。","相邻交换对光滑密度矩在扩散时间仍有有界速度系数。","对数幂至多一时禁止有限降至零，并给出 KP04 轨迹所必需的熵余量。","指出有限停止必须失去的均匀二次控制、速率或可见度条件。","单界面局部材料用固定能级和翻转率实现标量反应。","以补偿计数、端点反射和唯一性证明一族初始密度的宏观极限。","界面模型实现从内点出发的有限停止门槛，有限系统仍会双向跳动。","末段可由倾斜平衡制备，但归一化压力失去二次下界。","均匀固定粒子数的有偏排斥过程在缩放日期一形成静态阶跃。","由逐初态混合定理推得均匀初态在日期一之后全态总变差趋零。","界面左粒子数给日期一之前总变差趋一，未假定临界点数值。","平衡界面仍有正活动率，均匀初始相对熵是长度平方量级。","平移均匀的双畴壁环以有偏反射生灭链描述长度。","给定长度时位置均匀，使全态混合距离恰等于长度混合距离。","低位两种等能颜色、每条边对称也能产生相同长度偏置。","稀有扇区的条件局部平衡可以掩盖广延的非平衡熵。","大块物质的占比按线性曲线下降到零，紧窗一致收敛。","全链总跳率始终有正下界，即使宏观占比为零。","到达微小长度的时间在平方根宽的窗口中具有高斯极限。","平移均匀准备的全态总变差在宏观停止点趋于一半。","中心扫过距离和平均最大长度给连续观察错过变化的范围。","全低解与两墙平衡的局部紧窗历史极限相同，完整状态不同。","单个位只看三个相邻位置即可被残余变化自动触发。","早期刷新概率消失，末位差异和联合平衡距离均由首次刷新控制。","平衡首次刷新时间的变换和均值可由单点回访积分精确计算。","半格中心坐标的傅里叶分解给长度生成元和对角势。","长度谱隙使每个固定长波模只留下平衡方向。","一致可和界确定去常数回访积分及其零频极限。","响应速率乘环长决定等待由扩散还是慢标记控制。","奇数频率级数给指定位置的可见翻转与重抽生存曲线。","宏观再现的平均首达时间有精确表达，归一化后趋于指数律。","全窗最大占比由窗长对数除以环长的极限决定。","撤去统一速率界，局部可逆单粒子链可逃出每一固定区域。","无限跳跃的平均累计时间为三分之四，吸收边界可接上永久静止。","吸收解对有限格读数满足局部积分式并连续作用于紧化空间。","用有限反射截断的统一通量界构造另一保守延拓。","局部积分式加无边界质量的平衡和连续性唯一确定反射半群。","两种延拓在局部读数的全部起始导数上一致，差在边界条件。","反射解从全空到零号格在任意正时间有严格正概率。","单纯形上界与指定向下路径下界确定短时对数响应的前两阶。","热核的加权能量控制给短时分辨范围的上限。","所有固定探头响应全平而完整状态的两律总变差为一。","一格换四倍时间给临界分辨曲线及一致误差。","由双向通量与顺序耦合证明临界分辨曲线严格递增。","对任意远位置有微弱响应的连续函数可在初始斜率上区分两种边界。","从有限反射链推回无限链的截断误差有可计算上界。","按路径、宏观、记录、边界分别列出被排除的推论。","时间参数、物理关系和无效应的客观流逝仍须分开。","因果影响、紧集内局部有限及每次变化保留的可用机制阻止整张柯西面冻结。","速度上限和应力守恒单独都没有给出持续可用性。","每次变化后的触发危险率积分发散时，因果后继几乎必然存在。","稀释率可使实际触发次数有限而每个有限日期仍有下一次的可能。","加速膨胀下能否送达由剩余共形光程决定。","空间紧致时，全局发射无穷与固定地点可接收无穷有不同的幂次门槛。","独立泊松发射下，任何预先选定的非预知因果策略都只接触有限个晚期事件。","利用整份未来选址，可无限收信的共动点几乎必然稠密却体积为零。","质量转移原理给无限收信地点集的准确豪斯多夫维数。","共动持续源具有同样的平均发射强度，但可以被追踪。","最后到达时间的矩门槛由新发射和在途信号共同决定。","全空间每单位平均发射一次，固定点末次到达几乎必然有限而平均无穷。","只依已收到的资料选定有限宣布时刻，仍然有严格正的误判概率。","误判容限充分小时，确定日期等候已使平均宣布日期最小。","最后收到、最后发生和永远不可能再发生对应三种不同问题。","限定试验信号与物质模型的适用范围，保留微观持续机制的来源问题。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='停止与重启',title=h,entry=s+' ['+k+'](current.md)',source='work/no-program/current.md'))
(out/'Proof-Register-v48.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.8px;line-height:1.88}section:is(:nth-child(1),:nth-child(2),:nth-child(3),:nth-child(4),:nth-child(6),:nth-child(9),:nth-child(11),:nth-child(13),:nth-child(20),:nth-child(28),:nth-child(31),:nth-child(37)){font-size:17.2px;line-height:1.82}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(NT\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>物质自己能走到最后一次变化吗 · 第四十八版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
from marker_test import survival
series=[round(survival(j/100),13) for j in range(401)]
assert series[0]==1 and all(1>=a>b>0 for a,b in zip(series,series[1:]))
panel=read(p/'panel.html').replace('__MODEL__',json.dumps(series,separators=(',',':')))
doc=doc.replace('<body><main>','<body>'+panel+'<main>',1)
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v48.html'
reg=read(out/'Proof-Register-v47a.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-no-program">第 48 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　47a</small>','研究索引　·　48</small>').replace('3262 条研究记录','3338 条研究记录').replace('<a href="#SC13">','<a href="#NT04">路径</a><a href="#NT15">熵界</a><a href="#NT25">物质环</a><a href="#NT42">记录</a><a href="#NT49">重启</a><a href="#NT66">视界</a><a href="#NT72">最后的光</a><a href="#SC13">',1)
reg=reg.replace('<button data-cat="SC"', '<button data-cat="NT" aria-pressed="false">停止与重启</button><button data-cat="SC"',1).replace('<article id="SC01">',pieces+'<article id="SC01">',1)
reg=reg.replace('<details id="proof-scale-return">','<details id="proof-no-program"><summary>第四十八版　物质自己能走到最后一次变化吗</summary>'+''.join(chapters)+'</details><details id="proof-scale-return">',1)
reg=reg.replace('Scale-Return-v47a.html">本版导读','No-Program-v48.html">本版导读').replace('Kept-Past-v47.html">上版导读','Scale-Return-v47a.html">上版导读')
reg=reg.replace('<p>第四十七版补篇 SC01–32。','<p>第四十八版 NT01–76。有限停止、内部记录、重启与宇宙视界。</p><p>第四十七版补篇 SC01–32。',1)
assert reg.count('<article id=')==3338
assert len(descriptions)==len(references)==76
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
    assert t.locator('#more').text_content()=='23.21%' and t.locator('#later').text_content()=='0.81%'
    for v in (390,920):
        t.set_viewport_size({'width':v,'height':1170})
        t.locator('#island').screenshot(path=str(p/('sky-%d.png'%v)))
    t.locator('#when').evaluate("e=>{e.value='0';e.dispatchEvent(new Event('input'))}")
    assert t.locator('#more').text_content()=='40.76%' and t.locator('#later').text_content()=='40.76%'
    t.locator('#when').evaluate("e=>{e.value='900';e.dispatchEvent(new Event('input'))}")
    assert t.locator('#more').text_content()=='0.60%' and t.locator('#later').text_content()=='0.0002%'
    t.locator('#choice button').nth(1).click()
    assert t.locator('#isle').is_visible() and not t.locator('#universe').is_visible()
    assert t.locator('#island figure circle').count()==120
    assert t.locator('#a').text_content()=='64.38%' and t.locator('#b').text_content()=='32.19%'
    t.locator('#elapsed').evaluate("e=>{e.value='0';e.dispatchEvent(new Event('input'))}")
    assert t.locator('#a').text_content()=='0.00%' and t.locator('#b').text_content()=='0.00%'
    t.locator('#elapsed').evaluate("e=>{e.value='400';e.dispatchEvent(new Event('input'))}")
    assert t.locator('#a').text_content()=='96.98%' and t.locator('#b').text_content()=='48.49%'
    t.locator('#elapsed').evaluate("e=>{e.value='100';e.dispatchEvent(new Event('input'))}")
    for v in (390,920):
        t.set_viewport_size({'width':v,'height':1200})
        t.locator('#island').screenshot(path=str(p/('panel-%d.png'%v)))
    t.locator('#choice button').first.click()
    assert t.locator('#universe').is_visible() and not t.locator('#isle').is_visible()
    t.emulate_media(media='print')
    t.set_viewport_size({'width':658,'height':1220})
    t.evaluate('document.querySelector("details").remove()')
    heights=t.locator('section').evaluate_all('es=>es.map(e=>e.offsetHeight)')
    print('Section heights',heights)
    assert len(heights)==38 and max(heights)<982
    assert t.locator('h2[id^=NT]').count()==76
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 48 版　　 ·　　 NT01–76　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==38
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="NT"]').click()
    assert t.locator('article:visible').count()==76
    t.locator('#NT21 a[href="#proof-no-program"]').click()
    t.locator('#proof-no-program[open]').wait_for()
    assert t.locator('#proof-no-program .katex').count()>85
    assert t.locator('article[id^=NT] a[href^="No-Program-v48"]').count()==76
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
