import os,sys,json,re,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from single import verify_single
from PIL import Image
from math import ceil,floor
os.chdir(Path(__file__).resolve().parent)
out=Path('../../outputs/Only-One-Universe')
def read(f):return Path(f).read_text('utf8')
data=verify_single()
Path('single-checks.json').write_text(json.dumps(data,indent=2),'utf8')
rows=''
def border(pair):return f'{floor(pair[1]*10000)/10000:.4f}–{ceil(pair[2]*10000)/10000:.4f}'
for k,cap in [('arc','均匀半圈'),('cos','1+cos(2πx)'),('mixed_spectrum','p = 0.4')]:
 r=data[k]
 rows+=f"<tr><td>{cap}</td><td>{border(r['lower_upper'][1])}</td><td>{border(r['lower_upper'][-1])}</td><td>{r['limit']:.4f}</td></tr>"
css=read('style.css')+read('print.css')+read('single.css')
doc=(read('single.html')+'\n'+read('relational.html')).replace('@@CSS@@',css).replace('@@ROWS@@',rows)+'\n<script>'+read('single.js')+'</script></body></html>'
for i,c in enumerate('一次读数 证明 读数比较 能量预算 相对延迟 定态边界'.split(),1):
 tag=f'<section class="sheet" id="s{i}">'
 doc=doc.replace(tag,tag+f'<header>最后一次变化之后<span>单次读数　 /　{c}</span></header><article>')
 pos=doc.index('</section>',doc.index(tag))
 doc=doc[:pos]+f'</article><footer>时间、变化与可观测性　 ·　 本地补论<span>0{i}　/　06</span></footer>'+doc[pos:]
out.with_suffix('.html').write_text(doc,'utf8')
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(out.with_suffix('.html').resolve().as_uri())
 page.evaluate('document.fonts.ready')
 assert '80.47%' in page.locator('#note').inner_text()
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margin",blank,heights)
 pdf=out.with_suffix('.pdf')
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.emulate_media(media='screen')
 for width in (360,390,840,1240):
    page.set_viewport_size({'width':width,'height':780})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0
    points=page.evaluate("""()=>{let a=[];for(let i=0;i<=120;i++){get('value').value=String(i/100);plot();a.push(free(i/100));if(get('budget').innerHTML.includes('NaN'))throw Error('plot failed');}return a}""")
    assert points==sorted(points)
    for ratio,p in data['energy_ratio_pi_and_correct']:
        if ratio in [.02,.1,.5,.9]:assert abs(p-points[round(50*ratio)])<1e-10
 assert not errors,errors
 b.close()
assert re.search(r'Pages:\s+6\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
urls=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
assert len(urls)==len(set(re.findall('href="(https://.*?)"',doc)))
sp.run(['pdftoppm','-png','-scale-to','470',str(pdf),'single-preview'],check=True)
ims=[Image.open(f'single-preview-{i}.png') for i in range(1,7)]
a=Image.new('RGB',(ims[0].width*3,ims[0].height*2))
for i,im in enumerate(ims):a.paste(im,(i%3*im.width,i//3*im.height))
a.save('single.jpg',quality=93)
assert min(blank)>10 and min(heights)>34
print(len(urls),'sources. Supplement tests passed.')
