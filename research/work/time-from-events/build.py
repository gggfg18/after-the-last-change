"""Build HTML, PDF and short reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Time-from-Events-v9'
def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['guide','cases']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js')+'</script></body></html>'
captions='一次与两次 逻辑边界 最后一盏灯 有限与无限 第一把尺 第二种变化 四格钟 没有时间戳的路 相反的方向 互相校时 一条历史 结论'.split()
html=re.sub(r'<a href="([a-z]+)\.md">(.*?)</a>',r'\2',html)
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>计时的条件　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　12</span></footer>'+html[j:]
assert '@@' not in html
def route(m):
    return '<p class="cite">'+re.sub(r'\b[ZYXWVUTSKNRCL]\d\d\b|(?<![A-Za-z0-9])[ZYXWVUTSKNRCL]\d\d(?![A-Za-z0-9])',lambda v:'<a target="_blank" href="Proof-Register-v9.html#'+v[0]+'">'+v[0]+'</a>',m[1])+'</p>'
ids={item['id'] for item in json.loads(read(dest/'Proof-Register-v9.json'))}
screen=re.sub(r'<p class="cite">(.*?)</p>',route,html)
assert set(re.findall('Proof-Register-v9.html#([A-Z][0-9]{2})',screen))<=ids
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'Last-Change-Argument-v9.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert not errors,errors
 assert '0.400' in page.locator('#arcinfo').inner_text()
 assert '4 倍' in page.locator('#raceinfo').inner_text()
 assert '9 秒' in page.locator('#dialinfo').inner_text()
 assert page.evaluate("Array.from(document.querySelectorAll('table')).every(t=>Array.from(t.rows).every(r=>r.cells.length==t.rows[0].cells.length))")
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach(e=>e.textContent=e.textContent.replace('/　12','/　02'))""")
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-2",tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach(e=>e.textContent=e.textContent.replace('/　02','/　12'))""")
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach((e,i)=>e.textContent=String(i-8).padStart(2,'0')+'　/　02')""")
 page.pdf(path=str(dest/'Two-Processes-v9.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="10-11",tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach((e,i)=>e.textContent=String(i+1).padStart(2,'0')+'　/　12')""")
 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('checked',11),('pieces',50),('mix',8),('stage',21),('factor',15),('height',40),('portion',25),('odds',11)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    page.evaluate("e=>{e.value=12;e.dispatchEvent(new Event('input'))}",page.locator('#portion').element_handle())
    assert '50.00%' in page.locator('#ringinfo').inner_text()
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p7 .viz').screenshot(path='phone.png')
        page.locator('#p9').screenshot(path='phone16.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+12\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+2\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))



assert re.search(r'Pages:\s+2\b',sp.check_output(['pdfinfo',str(dest/'Two-Processes-v9.pdf')]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,13)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*3),"#dfe9e6")
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
stem.with_suffix('.html').write_text(screen,'utf8')
print('A4 proof, PDF links and web interaction checks passed.')
