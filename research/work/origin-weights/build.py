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


name='Origin-Weights-v46-Proofs'
mdtext=read(p/'current.md')
references=[(m[1],m[2]) for m in re.finditer('^## (MW[0-9]{2})　(.*?)$',mdtext,re.M)]
assert [k for k,_ in references]==['MW%02d'%i for i in range(1,63)]
old=json.loads(read(out/'Proof-Register-v45.json'))
assert len(old)==3098
descriptions=["继续若是换名不变的命题且两类都合法，单靠换名允许任意继续率。","同一组带方向候选，轨道等权与按代表数赋权给不同停止率。","共同换名与近似删份相容给轨道律到重数律的有限熵界。","次指数最大偏重及精确任意删份相容强制均匀乘积提升。","误差阶可达，独立换名、只删末尾或指数偏重均可破坏唯一性。","同稳定子类型等权的相容律恰为不动点集均匀乘积的共轭不变混合。","二、三结果效应归一且同效应同值给出密度矩阵表示。","块内酉对称固定块内迹，未固定扇区总权或提供指针。","区分单支末态无差别与所有末端检验下相干合并可加。","单支无差别允许把两条归一规则限制到输入支撑。","同态分支限制到支撑为保态酉乘常数，全效应复交叉为零时只余一项。","纯相位可实现任意二项权重，所有归一条件关系相同。","全矩阵单支无差别且带检验可加的正项数受正谱重数的二因子限制。","泡利串达到正项数上限并可指定任意正概率。","固定无反馈二分的归一历史化成共同酉乘有序反厄米酉字。","四项检验采用相对全零字的归一实交叉迹范数。","三次固定二分的四项归一合并缺口之和至少一。","两次可以全部相容，三次四项中最大值的下界四分之一可达。","近似无差别的有限维二分可用谱取整改写为近似保态酉。","用最小概率与末态残差控制归一算符改动及对易误差。","三次合并缺口的稳定下界不依赖维数，要求各处概率有正下限。","允许按前缀选算符时，八维可给出三次无差别二分。","投影树每个节点的反面重读失配等于指定合并缺口。","失配全零等价于重读必复现，若所有投影答案相同则至多一叶有权。","深度 n 的原树重读错误至多为失配和乘 2+2cos(π/n)。","三维原树自身产生的末叶达到该系数的上确界。","允许代数可读与全允许复交叉消失分别对应两侧代数的正交支撑。","面对未知共同允许酉，固定读法的最高保证率为各块最重质量之和。","全效应复交叉消失且两条和式成立时，输入上已有可预测分支的效应。","投影历史的全效应实可加经兄弟交叉检验提升至复交叉为零。","两份独立系统的交换对合并单独检出每一项虚干涉。","任意多份上指定乘积划分的总质量有界也强制正交。","半正定规划给出张量可乘的相干增长因子。","最优相关矩阵的球面符号投影把向量界转为单个集合界。","单个粗集合最大质量的精确指数率为一加相干鲁棒性。","跨所有维数的单格质量普遍首项下界系数 1/(4π) 不能提高。","只能按字母次数提问时，精确增长率为相位最大值。","共同有限换名保留不受限指数，逐份独立换名可使检验消失。","四方向构造使次数限制下的指数严格较小。","把对偶补块补入两次投影的完整历史，仍保留严格指数差。","正交地址直接读取与相干擦除的归一成本不同。","共享地址参照时，交换减同标签投影读出二次干涉超额。","任意相关弱可加联合表的偏迹边缘平均虚部迹范数有二项式上界。","二值构造达到偏迹界，无限同边缘扩展排除固定虚部。","独立对角与相干删份一致要求虚部行和按平方根阶受控。","虚部行和零足以构造任意多份相干扩展，三值已有非零例。","正规密度矩阵下全分割通过两项检验强制有限点支撑。","单个非退化正本征值已限制至多二项，子代数状态须另验。","无限自旋链迹态能对连续测度的所有分割实现单态无差别可加。","同一自旋链的前后关系仍能检出连续分割作用。","分离末端算符的旧关系全保留时，各正权项为中心酉乘常数。","合并也保留全部旧关系时至多两个正权标签。","内部读出正权标签要求可区分状态，给出二值近似上界。","全部旧关系无差别的两正项分割无法再细分出第三个正项。","逐一分开后继位置、抽取规律与发生日期。","关系同一性原则与不受观测影响的客观流逝须独立处理。","保留固定旧记录时，联合无差别要求各局部分支酉与联合态所有块对易。","一位旧记录与简单谱的任意非零相关可将无差别容量压到二。","局部无差别的任意三个正项必有一对在联合关系上达到给定距离。","用相对酉反对易性和谱间距将关系差转为迹距离下界。","二能级精确下界为相关强度乘 √(2/3)，任意三项正概率均能取到。","记录不可访问、相关为零及共同改写给出不同结论。"]
new=[]
for k,h in references:
    s=descriptions[len(new)]
    new.append(dict(id=k,group='无差别与权重',title=h,entry=s+' ['+k+'](current.md)',source='work/origin-weights/current.md'))
(out/'Proof-Register-v46.json').write_text(json.dumps(new+old,ensure_ascii=False,indent=2),'utf8')
assert len(set(q['id'] for q in new+old))==len(new)+len(old)
style="""
*{box-sizing:border-box}body{margin:0;background:#f4f5f0;color:#1d3941;font:16px/1.8 'Microsoft YaHei',sans-serif;}
main{margin:0 auto;max-width:850px}section{background:white;padding:6% 8%;margin:18px auto}h1,h2{color:#064c4d;line-height:1.4;font-family:SimSun,serif;break-after:avoid}h1{border-bottom:2px solid #176267;padding-bottom:10px;font-size:28px;margin:0 0 18px}h2{font-size:21px;border-left:3px solid #ae4e20;padding-left:12px;margin:22px 0 10px}a{color:#07635e;text-underline-offset:4px}p{margin:8px 0;orphans:2;widows:2}.math{color:#133959}.katex{font-size:1.06em}span.math{display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}div.math{overflow-x:auto;break-inside:avoid}table{border-collapse:collapse;font-size:.95em}th,td{border:1px solid #c8d3d1;padding:7px 9px}th{background:#eaf3f0}td:nth-child(2){width:27%}
@media(max-width:600px){section{padding:7% 5%}h1{font-size:24px}h2{font-size:19px}body{font-size:15px}table{font-size:.88em;word-break:break-word}td{padding:4px 5px}}
@page{size:A4;margin:18mm 18mm}
@media print{*{print-color-adjust:exact}body{font-size:16px;line-height:1.79;background:white}section{padding:0;margin:0}section+section{break-before:page}h1,h2{font-family:'Microsoft YaHei',sans-serif}h1{font-size:25px}h2{font-size:19px;margin:16px 0 8px}section{font-size:17.8px;line-height:1.88}section:is(:nth-child(2),:nth-child(4),:nth-child(6),:nth-child(9),:nth-child(11),:nth-child(13),:nth-child(20),:nth-child(28),:nth-child(31)){font-size:17.2px;line-height:1.82}th:first-child{width:30%}div.math,span.math{overflow:visible}span.math{display:inline}.katex-display{margin:.7em 0}}
"""
chapters=[render(x) for x in re.split(r'(?m)(?=^# )',mdtext) if x.strip()]
body='<main>'+''.join('<section>'+c+'</section>' for c in chapters)+'</main>'
body=re.sub(r'<h2>(MW\d+)',r'<h2 id="\1">\1',body)
doc='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>无差别的世界如何分配概率 · 第四十六版</title><style>'+css+style+'</style><body>'+body+'<details><summary>KaTeX · MIT License</summary><div>'+html.escape(read(kp.parent/'LICENSE'))+'</div></details><script>'+read(kp/'katex.min.js')+'</script><script>document.querySelectorAll(".math").forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName==="DIV",throwOnError:false}))</script></body></html>'
page=out/(name+'.html')
page.write_text(doc,'utf8')
idx=out/'Proof-Register-v46.html'
reg=read(out/'Proof-Register-v45.html')
pieces=''.join('<article id="'+k+'"><h2><a href="#'+k+'">'+k+'</a>'+h+'</h2><p>'+d+' <a href="#proof-origin-weights">第 46 版 '+k+'</a> · <a href="'+name+'.html#'+k+'">单独查阅</a></p></article>' for (k,h),d in zip(references,descriptions))
reg=reg.replace('研究索引　·　45</small>','研究索引　·　46</small>').replace('3098 条研究记录','3160 条研究记录').replace('<a href="#NP07">','<a href="#MW01">停止率</a><a href="#MW17">三次</a><a href="#MW51">旧关系</a><a href="#MW59">一位</a><a href="#NP07">',1)
reg=reg.replace('<button data-cat="NP"', '<button data-cat="MW" aria-pressed="false">无差别与权重</button><button data-cat="NP"',1).replace('<article id="NP01">',pieces+'<article id="NP01">',1)
reg=reg.replace('<details id="proof-after-possibility">','<details id="proof-origin-weights"><summary>第四十六版　无差别的世界如何分配概率</summary>'+''.join(chapters)+'</details><details id="proof-after-possibility">',1)
reg=reg.replace('After-Possibility-v45.html">本版导读','Origin-Weights-v46.html">本版导读').replace('State-Constraint-v44.html">上版导读','After-Possibility-v45.html">上版导读')
reg=reg.replace('<p>第四十五版 NP01–68。','<p>第四十六版 MW01–62。区分权重、无痕分支、过去的关系和后继事件。</p><p>第四十五版 NP01–68。',1)
assert reg.count('<article id=')==3160
assert len(descriptions)==len(references)==62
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
    assert len(heights)==31 and max(heights)<982
    assert t.locator('h2[id^=MW]').count()==62
    assert t.locator('.math').evaluate_all('es=>es.every(x=>x.scrollWidth<=660)')
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    pdf=out/(name+'.pdf')
    t.pdf(outline=True,tagged=True,path=str(pdf),print_background=True,prefer_css_page_size=True,display_header_footer=True,
          header_template='<div style="font:10px sans-serif;margin:0 18mm;color:#195257">最后一次变化之后　　　 /　　 第 46 版　　 ·　　 MW01–62　　 /　　 本地研究稿</div>',
          footer_template='<div style="font:10px sans-serif;width:100%;margin:0 18mm;color:#195257;text-align:right"><span class=pageNumber></span>　 /　<span class=totalPages></span></div>')
    pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])
    print('Pages',pg)
    assert pg==31
    t.goto(idx.as_uri())
    t.set_viewport_size({'width':390,'height':820})
    t.locator('button[data-cat="MW"]').click()
    assert t.locator('article:visible').count()==62
    t.locator('#MW40 a[href="#proof-origin-weights"]').click()
    t.locator('#proof-origin-weights[open]').wait_for()
    assert t.locator('#proof-origin-weights .katex').count()>180
    assert t.locator('article[id^=MW] a[href^="Origin-Weights-v46-Proofs"]').count()==62
    assert t.locator('.katex-error').count()==0
    assert t.evaluate('document.body.scrollWidth<=innerWidth+2')
    assert t.evaluate("Array.from(document.querySelectorAll('a[href^=\"#\"]')).every(a=>!!document.getElementById(a.hash.slice(1)))")
    b.close()
print("Verified proof pages, register entries, formula layout, anchors.")
