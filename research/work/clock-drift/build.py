"""Build HTML, PDF and short reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'No-Timestamps'
def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['opening','signals','record']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js')+'</script></body></html>'
captions='同一时刻 无限衰减 时长积分 少了一路 相同前史 相对误差 终局判据 两种未来 五次读数 共同漂移 同一只钟 采样次数 触发误差 联合精度 记录年龄 方向信息 精度代价 量词的次序 两个间隔 整个未来 只读一次 最后的等待'.split()
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>删掉时间戳　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　22</span></footer>'+html[j:]
assert '@@' not in html
def route(m):
    return '<p class="cite">'+re.sub(r'\b[TSKNRCL]\d\d\b|(?<![A-Za-z0-9])[TSKNRCL]\d\d(?![A-Za-z0-9])',lambda v:'<a target="_blank" href="Proof-Register-v4.html#'+v[0]+'">'+v[0]+'</a>',m[1])+'</p>'
screen=re.sub(r'<p class="cite">(.*?)</p>',route,html)
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'Time-Without-Clocks.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert not errors,errors
 assert '0.06250' in page.locator('#arcinfo').inner_text()
 assert page.evaluate("Math.abs(ratio(remain(12))/ratio(.1)-1/4096)")<1e-12
 assert '3.259' in page.locator('#jitterinfo').inner_text()
 assert '12 个单位' in page.locator('#ringinfo').inner_text()
 assert all(page.evaluate("n=>variation(sols[0],n)>1&&variation(sols[1],n)<1",n) for n in range(6,30))
 assert abs(page.evaluate("Math.exp(logbound(8))")-2.45*(1+1/11)/8.55*math.exp(-8))<1e-15
 assert page.evaluate("Array.from(document.querySelectorAll('table')).every(t=>Array.from(t.rows).every(r=>r.cells.length==t.rows[0].cells.length))")
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-7",tagged=True)
 page.pdf(path=str(dest/'Age-and-Direction.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="15-18",tagged=True)

 page.pdf(path=str(dest/'Clock-Precision.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="8-14",tagged=True)
 page.pdf(path=str(dest/'After-Any-Wait.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="18-22",tagged=True)
 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('halves',20),('paircount',12),('past',24),('middle',24),('prior',3),('trial',3),('slot',19),('order',10),('accuracy',20),('widths',8)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '84.123%' in page.locator('#counterinfo').inner_text()
    assert abs(page.evaluate("precise(.03)[0]")-.1780339887498949)<1e-9
    assert '0.312%' in page.locator('#guessinfo').inner_text()
    assert '7 次' in page.locator('#samplesinfo').inner_text()
    assert '3.903' in page.locator('#jitterinfo').inner_text()
    assert '18 个单位' in page.locator('#ringinfo').inner_text()
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p2 .viz').screenshot(path='phone.png')
        page.locator('#p19').screenshot(path='phone19.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+22\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+7\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+4\b',sp.check_output(['pdfinfo',str(dest/'Age-and-Direction.pdf')]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+7\b',sp.check_output(['pdfinfo',str(dest/'Clock-Precision.pdf')]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+5\b',sp.check_output(['pdfinfo',str(dest/'After-Any-Wait.pdf')]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,23)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*6),"#dfe9e6")
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
stem.with_suffix('.html').write_text(screen,'utf8')
print('A4 proof, PDF links and web interaction checks passed.')
