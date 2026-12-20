"""Build HTML, PDF and six-page reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Last-Transition'
def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['opening','proof','energy','end']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js').replace('@@DATA@@',read('bounds.json'))+'</script></body></html>'
html=html.replace('<section class="sheet" id="p22">',read('trigger.html')+'\n'+read('drive.html')+'\n<section class="sheet" id="p22">')
captions='最初的问题 下一次闪光 单次观察 随机结局 两种读法 认出最后一次 能垒算法 净流证明 逐条路径 概率证书 重尾等待 时间方向 一位记忆 平均预算 电池上限 通道与环境 服务期限 最后一条消息 内部触发 单向控制 驱动代价 热寂 时间的意义'.split()
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>最后一次跳动　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　23</span></footer>'+html[j:]
assert '@@' not in html
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'One-Last-Jump.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert '52.7476%' in page.locator('#branchinfo').inner_text()
 assert '31.11%' in page.locator('#countsinfo').inner_text()
 assert abs(page.evaluate("poisson(10000)")-0.03191)<0.00005
 assert page.evaluate("Array.from(document.querySelectorAll('table')).every(t=>Array.from(t.rows).every(r=>r.cells.length==t.rows[0].cells.length))")
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-6",tagged=True)
 page.pdf(path=str(dest/'Finite-Fuel.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="12-21",tagged=True)

 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('alpha',151),('age',7),('end',11),('reader',2),('power',18),('flips',5),('expo',18),('arrive',51),('position',9)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '3.19%' in page.locator('#countsinfo').inner_text()
    assert '两个低位' not in page.locator('#readoutinfo').inner_text()
    assert '都能求和' in page.locator('#bufferinfo').inner_text()
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p4 .viz').screenshot(path='phone.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+23\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+6\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+10\b',sp.check_output(['pdfinfo',str(dest/'Finite-Fuel.pdf')]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,24)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*6),"#dfe9e6")
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
print('A4 proof, PDF links and web interaction checks passed.')
