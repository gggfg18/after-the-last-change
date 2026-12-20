"""Build HTML, PDF and short reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Who-Can-Tell'
def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['opening','signals','record']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js')+'</script></body></html>'
captions='一盏灯 开口的时机 四个状态 不会首次归零 三种终局 外来的日期 一个可算的例子 回到猜想 历史可加 加测的影响 第四眼 记录的代价 一次翻转 读出哪一格 归还参照 保存一位 有限的证据 时间与变化'.split()
html=re.sub(r'<a href="([a-z]+)\.md">(.*?)</a>',r'\2',html)
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>末次报告　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　18</span></footer>'+html[j:]
assert '@@' not in html
def route(m):
    return '<p class="cite">'+re.sub(r'\b[VUTSKNRCL]\d\d\b|(?<![A-Za-z0-9])[VUTSKNRCL]\d\d(?![A-Za-z0-9])',lambda v:'<a target="_blank" href="Proof-Register-v6.html#'+v[0]+'">'+v[0]+'</a>',m[1])+'</p>'
screen=re.sub(r'<p class="cite">(.*?)</p>',route,html)
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'The-Last-Report.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert not errors,errors
 assert '12.51%' in page.locator('#chanceinfo').inner_text()
 assert '59.06%' in page.locator('#rangeinfo').inner_text()
 assert '3.173%' in page.locator('#cauchyinfo').inner_text()
 assert '4.14%' in page.locator('#waitinfo').inner_text(),page.locator('#waitinfo').inner_text()
 assert '5.40' in page.locator('#waitinfo').inner_text(),page.locator('#waitinfo').inner_text()
 assert page.evaluate("Array.from(document.querySelectorAll('table')).every(t=>Array.from(t.rows).every(r=>r.cells.length==t.rows[0].cells.length))")
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach(e=>e.textContent=e.textContent.replace('/　18','/　08'))""")
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-8",tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach(e=>e.textContent=e.textContent.replace('/　08','/　18'))""")
 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('threshold',24),('target',9),('ratio',29),('cut',21),('slices',7),('startcell',12),('readbudget',17)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '92.45%' in page.locator('#ringreadinfo').inner_text()
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p2 .viz').screenshot(path='phone.png')
        page.locator('#p16').screenshot(path='phone16.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+18\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+8\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))



links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,19)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*5),"#dfe9e6")
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
stem.with_suffix('.html').write_text(screen,'utf8')
print('A4 proof, PDF links and web interaction checks passed.')
