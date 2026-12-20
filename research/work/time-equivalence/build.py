"""Make an offline interactive reader and portable PDF for the duration supplement."""
from pathlib import Path
import os,re,subprocess as sp,json
from playwright.sync_api import sync_playwright
base=Path(__file__).resolve().parent
os.chdir(base)
out=base.parents[1]/'outputs'
stem=out/'Time-Equivalence'
def read(f):return Path(f).read_text('utf8')
html=read('reader.html').replace('@@CSS@@',read('style.css'))+'<script>'+read('demo.js')+'</script></body></html>'
for i,c in enumerate(['后来的证据','三个结局','误差会积累','时间的条件'],1):
 tag=f'<section class="sheet" id="p{i}">'
 assert html.count(tag)==1
 html=html.replace(tag,tag+f'<header>最后一次变化之后<span>时间需要变化吗　/　{c}</span></header><article>')
 pos=html.index('</section>',html.index(tag))
 html=html[:pos]+f'</article><footer>第八版补论　·　时间与变化<span>0{i}　/　04</span></footer>'+html[pos:]
def link(m):
 return '<p class="cite">'+re.sub(r'[CXYL]\d\d',lambda v:'<a target="_blank" href="Proof-Register-v8-plus.html#'+v[0]+'">'+v[0]+'</a>',m[1])+'</p>'
screen=re.sub(r'<p class="cite">(.*?)</p>',link,html)
identifiers={t['id'] for t in json.loads(read(out/'Proof-Register-v8-plus.json'))}
assert set(re.findall('Proof-Register-v8-plus.html#([A-Z][0-9]{2})',screen))<=identifiers
path=stem.with_suffix('.html')
pdf=stem.with_suffix('.pdf')
path.write_text(html,'utf8')
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(path.as_uri());page.evaluate('document.fonts.ready')
 assert not errors,errors
 assert '一边仍然黑着' in page.locator('#lampinfo').inner_text()
 assert '54.28125%' in page.locator('#boundinfo').inner_text()
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.emulate_media(media='screen')
 path.write_text(screen,'utf8');page.reload();page.evaluate('document.fonts.ready')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':850})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    assert page.locator('svg').count()==3
    if w==390:page.locator('#p1').screenshot(path='mobile.png')
 vals=page.evaluate("""()=>{
 let a=[];for(let k=0;k<=100;k++){
  for(let id of ['epsilon','delay']){let el=document.getElementById(id);el.value=k;el.oninput()}
  a.push([document.querySelector('#boundinfo').textContent,document.querySelector('#lampinfo').textContent])
 }return a}""")
 for k,(v,u) in enumerate(vals):
    p=min([k*.001*j+2**(1-j) for j in range(40)]) if k else 0
    if k:assert abs(float(re.search(r'正确率上限 ([\d.]+)%',v)[1])-(1+p)*50)<6e-6,v
    else:assert '50%' in v
    assert ('一边仍然黑着' in u)==(80<=k<90)
 assert not errors,errors
 b.close()
assert re.search(r'Pages:\s+4\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert len(set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore'))))==2
sp.run(['pdftoppm','-png','-scale-to','480',str(pdf),'check'],check=True)
from PIL import Image
im=[Image.open(f'check-{i}.png') for i in range(1,5)]
pic=Image.new('RGB',(im[0].width*2,im[0].height*2))
for i,v in enumerate(im):pic.paste(v,(i%2*v.width,i//2*v.height))
pic.save('preview.jpg',quality=92)
assert min(blank)>9 and min(heights)>32
print('4 pages, 202 slider states, 4 viewport sizes, 2 external links and register IDs checked.')
