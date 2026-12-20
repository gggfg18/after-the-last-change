"""Offline searchable proof register. Local links are checked before archiving."""
import os,base64,re,json,html
from pathlib import Path
from markdown_it import MarkdownIt
from playwright.sync_api import sync_playwright
p=Path(__file__).resolve().parent
os.chdir(p)
out=p.parents[1]/'outputs';out.mkdir(exist_ok=True)
catalog=[('N','本轮结果','current',20),('C','零度与宇宙','previous-cosmos',10),('K','有限时钟','previous-clock',18),('R','记录与终止','previous-record',37),('L','回归与几何','previous-late',55)]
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
kp=Path('package/dist')
def inline(m):
    raw=(kp/m[1]).read_bytes()
    return 'src:url(data:font/woff2;base64,'+base64.b64encode(raw).decode()+') format("woff2")'
css=re.sub(r'src:url\(([^)]+\.woff2)\)[^}]+',inline,read(kp/'katex.min.css'))
doc="""<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>时间与变化 · 已证命题清单</title><style>"""+css+"""
*{box-sizing:border-box}body{margin:0;color:#142c3b;background:#f4f6f4;font:16px/1.84 'Microsoft YaHei',sans-serif}
header{background:#102f41;color:white;padding:38px max(calc(50% - 490px),5%)}h1,h2{font-family:'Noto Serif SC',SimSun,serif;line-height:1.4}
h1{font-size:clamp(27px,5vw,39px);margin:10px 0}header p{margin:6px 0 12px;max-width:810px}small{color:#badeda;letter-spacing:2px}
header a{color:#ffe5ae;white-space:nowrap;display:inline-block}a{color:#076256;text-underline-offset:4px}header a{margin-right:15px}header h1{text-wrap:balance}
nav{background:#fff;border-bottom:1px solid #c4d4d6;position:sticky;top:0;z-index:3;padding:12px 5%}
.row,main{max-width:980px;margin:0 auto}.row{display:flex;align-items:center;gap:9px;flex-wrap:wrap}
input,button{font:inherit;color:#163d4a;background:#fff;border:1px solid #a5bfc0;border-radius:7px;padding:4px 11px}
input{flex:1;min-width:125px}button{cursor:pointer;font-size:14px}button[aria-pressed=true]{background:#075f57;color:white}
main{padding:12px 0 70px;width:92%}article,details{padding:20px 26px;margin:14px 0;background:white;border:1px solid #d2dfdd;border-radius:8px;overflow-wrap:anywhere;scroll-margin:192px}
summary{cursor:pointer;color:#07554f;font-weight:600}h2{font-size:22px;margin:0 0 11px}h2 a{text-decoration:none;margin-right:12px;font:600 16px/1.8 Consolas;color:#a3381d}
p{margin:6px 0}article:target,details:target{border:2px solid #cf6634}.katex{font-size:1.05em}.katex-display{margin:.35em auto}.math{max-width:100%;overflow-x:auto;vertical-align:middle}span.math{display:inline-block}
pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f2f6f6;padding:15px;font:15px/1.65 Consolas,monospace}
details h1{font-size:25px}details h2{margin-top:20px}td,th{padding:6px;border-top:1px solid #bed1d0}table{font-size:14px}
footer{margin:25px auto;color:#425e66}#status{font-weight:600;color:#155660}
@media(max-width:620px){article,details{padding:18px 14px}nav{padding:9px 4%}input{flex-basis:75%}.row{gap:5px}button{font-size:13px;padding:3px 8px}h2{font-size:19px}header{padding-block:25px}header p{font-size:14px}}
</style></head><body><header><small>最后一次变化之后　 /　研究索引　·　01</small>
<h1>时间与变化 · 140 条命题</h1>
<p>收录已给出条件证明、构造或反例的结论。K01、K02 明确记录了旧猜想被推翻。每条都有引用编号，需连同条件使用。清单没有把物理假设当成观测事实。</p>
<a href="#N02">哪条边还会动</a><a href="#N09">一块电池</a><a href="#N19">内部方向</a><a href="#K01">已推翻的猜想</a><a href="#L27">时间的意义</a>
</header><nav><div class="row"><input aria-label="搜索命题" placeholder="输入编号或关键词" id="query">
<button data-cat="*" aria-pressed="true">全部</button>"""
for c,label,f,n in catalog:doc+=f'<button data-cat="{c}" aria-pressed="false">{label}</button>'
doc+='</div></nav><main><p id="status" aria-live="polite"></p><details id="changes"><summary>重返旧问题时，这轮增加了什么？</summary><p>R01、L07 已经给出独立闪光的反例与条件概率判据。本轮 N01–N05 从能量、鞍点和热史出发，确定哪些无向边会无限次走过，并算出三态例子的严格概率区间。</p><p>K05 对一次末态判别给出限制。N06–N07 改为整部录像或精确计数。L51 的耦合常数改变量没有计入热成本，N08–N14 分开核算净功、最坏电池容量与排熵。C06 的被动收光改为有时限的主动通信，见 N15–N17。</p><p>N10 先规定时刻，N18–N19 撤去排程，检查一条轨迹上真实发生的各次相位变化。N20 又撤去详细平衡，用熵产和计数边的占据概率控制方向误差。全部结论保留模型条件。修改物理假设时请先查原证明。</p></details><details id="models"><summary>查阅前先看模型定义和引用边界</summary>'
for c,label,f,n in catalog:
    if c=='K':doc+=render(read(f+'.md').split('## 一')[0].split('**共同模型。**')[-1])
doc+='<p>K 组未特别说明时使用上面的假设。其他分组符号互相独立。点击每条标题左侧的编号可复制页内位置。本轮证明在本页下方，其他原文链接使用工作区的相对路径。移动文件时请保留压缩包内的目录层次。</p></details>'
sources=set();refs=0;records=[]
appendices={'dissipation':'E　有限熵产与单向控制','event':'D　事件触发与单条历史','basins':'A1–A8　单调冷却','certificate':'A9　三态概率证书','reset':'B　有限电池','jumps':'固定热浴与有限记忆','entropy':'排熵与复位','photons':'消息与截止时刻'}
def update(m):
    global refs
    ref=m[1]
    if ref.startswith(('https:','http:','#')):return m[0]
    f,_,anchor=ref.partition('#')
    target=(p/f).resolve()
    assert target.is_file() and target.is_relative_to(p.parent),ref
    if anchor:assert re.search(r'''id=["']'''+re.escape(anchor)+r'''["']''',read(target)),ref
    refs+=1;sources.add(str(target.relative_to(p.parents[1]).as_posix()))
    if target.stem in appendices and target.parent==p and target.suffix=='.md':
        return 'href="#proof-'+target.stem+'"'
    rel=os.path.relpath(target,out).replace(os.sep,'/')
    return 'href="'+rel+('#'+anchor if anchor else '')+'"'
for c,label,f,n in catalog:
    s=read(f+'.md')
    entries=list(re.finditer(r'^(?:- )?\*\*('+c+r'\d\d)　(.*?)\*\*',s,re.M))
    assert len(entries)==n,(f,len(entries))
    for j,m in enumerate(entries):
        id_,title=m.groups()
        assert id_==c+str(j+1).zfill(2)
        t=s[m.end():entries[j+1].start() if j+1<n else len(s)]
        t=re.split(r'\n(?:##|---|\*\*重返|\*\*本组|\*\*增量|\*\*再次)',t)[0]
        records.append({'id':id_,'group':label,'title':title.rstrip('。'),'entry':t.strip(),'source':'work/infinite-change/'+f+'.md'})
        t=render(t.strip())
        doc+=f'<article id="{id_}"><h2><a href="#{id_}">{id_}</a>{title.rstrip("。")}</h2>'+re.sub('href="(.*?)"',update,t)+'</article>'
doc+='<h2>本轮完整证明</h2>'
for f,title in appendices.items():
    body=re.sub('href="(.*?)"',update,render(read(f+'.md')))
    doc+=f'<details id="proof-{f}"><summary>{title}</summary>{body}</details>'
doc+='<footer>公式使用 KaTeX 渲染。<a href="Last-Transition.html">返回图解</a></footer></main><script>'+read(kp/'katex.min.js')+'</script>'
doc+='<details><summary>KaTeX · MIT License</summary><pre>'+html.escape(read('package/LICENSE'))+'</pre></details>'
doc+="""<script>
const all=[...document.querySelectorAll('article')],query=document.querySelector('#query'),btn=[...document.querySelectorAll('button')];let cat='*'
function search(){
 let n=0,q=query.value.toLowerCase().trim().split(/\\s+/);
 for(let e of all){e.hidden=!(cat=='*'||e.id[0]==cat)||!q.every(w=>e.textContent.toLowerCase().includes(w));n+=+!e.hidden}
 btn.forEach(e=>e.setAttribute('aria-pressed',e.dataset.cat==cat));
 document.getElementById('status').textContent=n?'匹配 '+n+' / '+all.length+' 条':'没有匹配项。试试“能量”“末态”或“复位”。'
}
query.oninput=search;btn.forEach(e=>e.onclick=()=>{cat=e.dataset.cat;query.value='';search();document.querySelector('main').scrollIntoView()})
function jump(){
 let e=document.getElementById(location.hash.slice(1));if(!e)return;
 if(e.tagName=='DETAILS')e.open=true;else if(e.hidden){query.value='';cat='*';search()}
 e.scrollIntoView({block:'start'})
}
document.querySelectorAll('.math').forEach(e=>katex.render(e.textContent,e,{displayMode:e.tagName=='DIV',throwOnError:false,strict:false}));
search();window.addEventListener('hashchange',jump);document.fonts.ready.then(jump);document.addEventListener('click',e=>{if(e.target.hash==location.hash&&location.hash)jump()});
</script></body></html>"""
(out/'Proof-Register.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),'utf8')
page=out/'Proof-Register.html';page.write_text(doc,'utf8')
Path("references.json").write_text(json.dumps(sorted(sources),ensure_ascii=False,indent=2),'utf8')
print('References verified:',refs,'files:',len(sources))
with sync_playwright() as pw:
    b=pw.chromium.launch()
    tab=b.new_page(viewport={'width':390,'height':820});errors=[]
    tab.on('pageerror',lambda x:errors.append(str(x)))
    tab.goto(page.as_uri());tab.screenshot(path='registry-mobile.png');tab.evaluate('document.fonts.ready')
    assert tab.locator('article:visible').count()==140
    tab.locator('#query').fill('N03');assert tab.locator('#N03').is_visible()
    tab.locator('#N03 a[href="#proof-certificate"]').click()
    assert not errors,errors
    tab.locator('#proof-certificate[open]').wait_for(timeout=3000)
    for c,label,f,n in catalog:
        tab.locator('button[data-cat="'+c+'"]').click()
        assert tab.locator('article:visible').count()==n
    tab.locator('button[data-cat="*"]').click()
    tab.evaluate("document.querySelectorAll('details').forEach(e=>e.open=true)")
    assert tab.locator('.katex-error').count()==0
    for w in [360,390,820,1280]:
        tab.set_viewport_size({'width':w,'height':800})
        assert tab.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0
    assert not errors,errors
    assert tab.evaluate("Array.from(document.querySelectorAll('a')).filter(a=>a.getAttribute('href').startsWith('#')).every(a=>!!document.getElementById(a.hash.substring(1)))")
    b.close()
print('140 entries, search, routes and display checks passed.')
