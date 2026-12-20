"""Build HTML, PDF and six-page reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Passage'
def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['opening','present','bias','clock','history']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js')+'</script></body></html>'
captions='现在是什么 六个事件 反证 坐标时间 局部过去 原始问题 部分排序 最小偏向 取等与极限 有限观察者 离散事件 起点与年龄 选一张切片 另一种场 变化的代价 试验波 生成顺序 写入实验 完整历史 回到最后一刻'.split()
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>时间的流逝　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　20</span></footer>'+html[j:]
assert '@@' not in html
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'Six-Events.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert '0.5000' in page.locator('#biasinfo').inner_text()
 assert '82.0%' in page.locator('#meminfo').inner_text()
 assert 'A₁ 可以影响 B₂ 和 B₃' in page.locator('#hexinfo').inner_text()
 assert '中蓝点更早' in page.locator('#speedinfo').inner_text()
 js=page.evaluate("Array.from({length:100},(_,i)=>beta(i/100))")
 assert max(abs(b-math.tanh(math.atanh(i/100)/2)) for i,b in enumerate(js))<3e-15
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights,flush=True)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.pdf(path=str(core),print_background=True,prefer_css_page_size=True,page_ranges="1-6",tagged=True)
 page.pdf(path=str(dest/'Common-Now.pdf'),print_background=True,prefer_css_page_size=True,page_ranges="7-13",tagged=True)

 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('selected',5),('speed',191),('gap',9),('velocity',100),('people',100),('when',61),('reset',101),('noise',51)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '50.0%' in page.locator('#meminfo').inner_text()
    assert '0.8676' in page.locator('#biasinfo').inner_text()
    assert '100 人' in page.locator('#sampleinfo').inner_text()
    for i in [1,2,3,0]:
        page.locator(f'[data-edge="{i}"]').click()
        assert page.locator('#p2 button[aria-pressed="true"]').count()==1
        assert ('看全部' if i==3 else '看 A'+'₁₂₃'[i])==page.locator('#p2 button[aria-pressed="true"]').inner_text()
    page.evaluate("get('speed').value=60;frame()")
    assert '同时' in page.locator('#speedinfo').inner_text()
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p2 .viz').screenshot(path='phone.png')
        page.locator('#p1').screenshot(path='mobile.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+20\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+6\b',sp.check_output(['pdfinfo',str(core)]).decode('utf8','ignore'))
assert re.search(r'Pages:\s+7\b',sp.check_output(['pdfinfo',str(dest/'Common-Now.pdf')]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,21)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*5))
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>9 and min(heights)>32
print('A4 proof, PDF links and web interaction checks passed.')
