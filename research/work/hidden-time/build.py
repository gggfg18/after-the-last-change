"""Build HTML, PDF and short reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Hidden-Time-v26'
def read(f):return Path(f).read_text('utf8')
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 from internal_response import smooth
 gaps=smooth(3,[0.,0.,0.],[i/100 for i in range(301)])[0].tolist()
html='\n'.join(read(p+'.html') for p in ['guide']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js').replace('@@DATA@@',json.dumps(gaps))+'</script></body></html>'
captions='电磁场 证据 体应力 能谱 碰撞 分支 响应 时间'.split()
html=re.sub(r'<a href="([a-z]+)\.md">(.*?)</a>',r'\2',html)
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>隐藏的变化　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　08</span></footer>'+html[j:]
assert '@@' not in html
def route(m):
    return '<p class="cite">'+re.sub(r'\b(?:HT|NR|LC|EQ|[BAOIHGFEDQJMPZYXWVUTSKNRCL])\d\d\b|(?<![A-Za-z0-9])(?:HT|NR|LC|EQ|[BAOIHGFEDQJMPZYXWVUTSKNRCL])\d\d(?![A-Za-z0-9])',lambda v:'<a target="_blank" href="Proof-Register-v26.html#'+v[0]+'">'+v[0]+'</a>',m[1])+'</p>'
ids={item['id'] for item in json.loads(read(dest/'Proof-Register-v26.json'))}
screen=re.sub(r'<p class="cite">(.*?)</p>',route,html)
assert set(re.findall('Proof-Register-v26.html#([A-Z]{1,2}[0-9]{2})',screen))<=ids
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'Hidden-Time-Results-v26.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert not errors,errors
 for chart,word in [('waves','50.0%'),('bulk','0.36788'),('same','0.45'),('tail','4.979%'),('branch','0.8825'),('answer','8.535%')]:
    assert word in page.locator('#'+chart+'info').inner_text(), page.locator('#'+chart+'info').inner_text()
 assert page.evaluate('motion(1,1)==0 && motion(2,1)>0 && Math.abs(electric(.5))<1e-12 && rel(0,0)>1 && Math.abs(stress(1)-1/Math.E)<1e-12 && Math.abs(loss(2)-.0187715188)<1e-9 && deficit(0)==1')
 assert page.evaluate("Array.from(document.querySelectorAll('table')).every(t=>Array.from(t.rows).every(r=>r.cells.length==t.rows[0].cells.length))")
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach(e=>e.textContent=e.textContent.replace('/　08','/　02'))""")
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-2",tagged=True)
 page.evaluate("""document.querySelectorAll('.sheet footer span').forEach(e=>e.textContent=e.textContent.replace('/　02','/　08'))""")
 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('phase',181),('L',81),('shift',121),('late',19),('wait',11),('age',61)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.getElementById(key).closest('.viz').textContent)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p6 .viz').screenshot(path='phone.png')
        page.locator('#p4').screenshot(path='phone128.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+8\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+2\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))



links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i}.png') for i in range(1,9)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*2),"#dfe9e6")
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
stem.with_suffix('.html').write_text(screen,'utf8')
print('A4 proof, PDF links and web interaction checks passed.')
from paper import paper
paper()
