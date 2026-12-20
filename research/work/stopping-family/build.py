import json,os,sys,math,re,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
here=Path(__file__).resolve().parent;os.chdir(here)
out=here.parents[1]/'outputs'
stem=out/'Stopping-Family'
out.mkdir(parents=True,exist_ok=True)
def read(s):return Path(s).read_text('utf8')
doc=(read('theorem.html')+'\n'+read('upper.html')).replace('@@CSS@@',read('style.css')+read('print.css')).replace('@@JS@@',read('demo.js'))
captions=['研究命题','线性独立','近似下界','乘子估计','量子编码','固定环境','达到上界','关联反例']
for i,c in enumerate(captions,1):
 a=f'<section class="sheet" id="p{i}">'
 doc=doc.replace(a,a+f'<header>一台装置能复制多少种停止时刻？<span>证明附录　 /　{c}</span></header><article>')
 suffix='</article><footer>停止时刻与量子维数　 ·　 本地研究稿<span>0'+str(i)+'　/　08</span></footer>'
 pos=doc.index('</section>',doc.index(a));doc=doc[:pos]+suffix+doc[pos:]
stem.with_suffix('.html').write_text(doc,'utf8')
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errs=[];page.on('pageerror',lambda exc:errs.append(str(exc)))
 page.emulate_media(media='print')
 page.set_content(doc);page.evaluate('document.fonts.ready')

 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margin",blank,heights)
 pdf=stem.with_suffix('.pdf')
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.emulate_media(media='screen')
 for w in [360,390,840,1240]:
    page.set_viewport_size({'width':w,'height':840})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0
    for name,count in [('size',25)]:
        assert page.evaluate("""k=>{let e=document.getElementById(k), n=0;for(let s=+e.min; s<=+e.max+.001 && n<500; s+=(+e.step||1)){e.value=String(s);e.dispatchEvent(new Event('input'));n++}return n}""",name)==count
    assert '至少 5' in page.locator('#result').text_content()
    assert page.locator('svg rect').count()==325
    assert page.evaluate("Array.from(document.querySelectorAll('svg')).every(e=>e.children.length>2 && !e.innerHTML.includes('NaN'))")
 b.close()
 assert not errs,errs
assert re.search(r'Pages:\s+8',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('url count',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',doc))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',doc)))
from PIL import Image
sp.run(['pdftoppm','-png','-scale-to','535',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i}.png') for i in range(1,9)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*2),(219,225,222))
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=92)
print('Tests complete.')
assert min(blank)>10 and min(heights)>34




