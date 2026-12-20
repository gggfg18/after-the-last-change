import json,os,sys,math,re,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
here=Path(__file__).resolve().parent;os.chdir(here)
out=here.parents[1]/'outputs'
stem=out/'Time-and-Absence'
out.mkdir(parents=True,exist_ok=True)
def read(s):return Path(s).read_text('utf8')
doc='\n'.join(read(f+'.html') for f in ('start','fluid','stability','quantum','past','microscopic')).replace('@@CSS@@',read('style.css')+read('print.css'))+'\n<script>'+read('demo.js')+'</script></body></html>'
captions=['问题与结论','本构检验','精确静止','热力学','传播与唯一性','稳定性','可观测性','完整自由度','局部量子场','时距定理','几何边界','变化的定义','量子读出','能谱上界','达到上界','干预与记忆']
for i,c in enumerate(captions,1):
 a=f'<section class="sheet" id="p{i}">'
 doc=doc.replace(a,a+f'<header>最后一次变化之后<span>研究续篇　 /　{c}</span></header><article>')
 suffix='</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>'+str(i).zfill(2)+'　/　16</span></footer>'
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
    for name,count in [('power',28),('shift',31),('flip',56)]:
        assert page.evaluate("""k=>{let e=document.getElementById(k), n=0;for(let s=+e.min; s<=+e.max+.001 && n<500; s+=(+e.step||1)){e.value=String(s);e.dispatchEvent(new Event('input'));n++}return n}""",name)==count
    assert '1.628' in page.locator('#when').text_content()
    assert '7.00' in page.locator('#revival').text_content()
    assert page.locator('#echo path').count()==2
    assert '4.0' in page.locator('#sout').text_content()
    assert page.evaluate("Array.from(document.querySelectorAll('svg')).every(e=>e.children.length>2 && !e.innerHTML.includes('NaN'))")
 b.close()
 assert not errs,errs
assert re.search(r'Pages:\s+16',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('url count',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',doc))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',doc)))
from PIL import Image
sp.run(['pdftoppm','-png','-scale-to','462',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,17)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*4),(219,225,222))
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=92)
assert min(blank)>10 and min(heights)>34




print('Layout tests passed.')
