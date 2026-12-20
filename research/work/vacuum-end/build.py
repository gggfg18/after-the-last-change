"""Build HTML, PDF and six-page reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Vacuum-End'
def read(f):return Path(f).read_text('utf8')
rows=json.loads(read('windows.json'))['rows']
extra=json.loads(read('extra.json'))[:3]
table=''
for r in rows:
    top=math.ceil((.5+r['bound'])*1e8)/1e6
    e=math.floor(math.log10(r['n']))
    table+=f'<tr><td>{r["T"]:g}</td><td>{r["delta"]:.3g}</td><td>{100*r["PC"]:.6f}%</td><td>{top:.6f}%</td><td>{r["n"]/10**e:.2f} × 10<sup>{e}</sup></td></tr>'
script=read('charts.js').replace('@@DATA@@',json.dumps(dict(rows=rows,noise=extra),separators=(',',':')))
html='\n'.join(read(p+'.html') for p in ['begin','matter','field','readout','return','extra','age']).replace('@@CSS@@',read('style.css')).replace('@@ROWS@@',table)+'\n<script>'+script+'</script></body></html>'
captions='三种宇宙 读数的限度 允许衰变 真空守恒 条件与反例 共动观测 平稳判据 量子应力 共同方程 空间梯度 曲率反演 联合读取 独立制备 量子控制 写入与保存 时间的意义 读出精度 复二点型 纯化估计 重建日期 精度极限'.split()
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>从真空到记录　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　21</span></footer>'+html[j:]
assert '@@' not in html
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'Vacuum-Core.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert '65.655' in page.locator('#comparison').inner_text()
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-2,11,16,20-21",tagged=True)
 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('time',101),('row',9),('error',33)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '50.000004' in page.locator('#expense').inner_text()
    assert page.locator('.nums tr.hi td').first.inner_text()=='6'
    if w==390:page.locator('#p1 .viz').screenshot(path='phone.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+21\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+6\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,22)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*6))
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
print('A4 proof, PDF links and web interaction checks passed.')
