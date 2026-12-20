"""Build HTML, PDF and four-page reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Hundredth-Step'
def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['opening','counter','price']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js')+'</script></body></html>'
captions='两种评分 平衡路径 百步代价 方向能否持久 占据条件 接力窗口 最小装置 两条子列 固定截止 最快增长率 全对边界 自治成本 记忆与预言 最少状态数 闭路的倒放 第一份报告 内部时长 回到宇宙'.split()
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>第一百步　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　18</span></footer>'+html[j:]
assert '@@' not in html
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'First-Hundred.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert '一百步' in page.locator('#cardsinfo').inner_text()
 assert '10 的' in page.locator('#chaininfo').inner_text()
 assert '1.75778' in page.locator('#rateinfo').inner_text()
 assert '325.67' in page.locator('#costinfo').inner_text()
 assert '81 个' in page.locator('#capacityinfo').inner_text()
 assert abs(page.evaluate('price(100)')-325.67059620302)<1e-7
 assert page.evaluate("Array.from(document.querySelectorAll('table')).every(t=>Array.from(t.rows).every(r=>r.cells.length==t.rows[0].cells.length))")
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-4",tagged=True)
 page.pdf(path=str(dest/'Direction-Proof.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="5-18",tagged=True)

 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('rule',2),('cell',101),('ratio',6),('stage',6),('direction',2),('right',49),('size',99),('errors',49)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '5 个' in page.locator('#capacityinfo').inner_text()
    assert '后退' in page.locator('#chaininfo').inner_text()
    assert '99%' in page.locator('#rateinfo').inner_text()
    assert '325.67' in page.locator('#costinfo').inner_text()
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p7 .viz').screenshot(path='phone.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+18\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+4\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+14\b',sp.check_output(['pdfinfo',str(dest/'Direction-Proof.pdf')]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,19)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*5),"#dfe9e6")
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
print('A4 proof, PDF links and web interaction checks passed.')
