import json,os,sys,math,re,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
here=Path(__file__).resolve().parent;os.chdir(here)
out=here.parents[1]/'outputs'
stem=out/'One-Record'
out.mkdir(parents=True,exist_ok=True)
def read(s):return Path(s).read_text('utf8')
from frequency import make_slep
doc='\n'.join(read(f+'.html') for f in ('record','direction','resources','gravity','local','meaning','appendix','precision')).replace('@@CSS@@',read('style.css')+read('print.css'))+'\n<script>'+read('demo.js').replace('@@DATA@@',make_slep())+'\n'+read('second.js')+'</script></body></html>'
captions='总览 记录判据 精确界 有限能谱 集中率 自治触发 时间方向 重读 有限资源 相位数 关系时间 内部读者 引力源 能量账 量子场 解释边界 局部效应 读取时窗 相邻存储格 连续读取 实验判据 纯粹顺序 光锥与时长 结论 误差与能量 速度与精度 连续报时 样本与精度'.split()
for i,c in enumerate(captions,1):
 a=f'<section class="sheet" id="p{i}">'
 doc=doc.replace(a,a+f'<header>最后一次变化之后<span>研究续篇　 /　{c}</span></header><article>')
 suffix='</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>'+str(i).zfill(2)+'　/　28</span></footer>'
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
 short=out/'What-Remains.pdf'
 page.pdf(path=str(short),print_background=True,prefer_css_page_size=True,page_ranges="21-24,27-28",tagged=True)
 assert re.search(r'Pages:\s+6\b',sp.check_output(['pdfinfo',str(short)]).decode('utf8','ignore'))
 page.emulate_media(media='screen')
 for w in [360,390,840,1240]:
    page.set_viewport_size({'width':w,'height':840})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0
    for name,count in [('levels',13),('alpha',91),('pos',13),('phase',81),('duration',20),('pieces',6)]:
        assert page.evaluate("""k=>{let e=document.getElementById(k), n=0;for(let s=+e.min; s<=+e.max+.001 && n<500; s+=(+e.step||1)){e.value=String(s);e.dispatchEvent(new Event('input'));n++}return n}""",name)==count
    def go(k,v):
        page.evaluate("([k,v])=>{let e=document.getElementById(k);e.value=v;e.dispatchEvent(new Event('input'))}",[k,v])
    assert '复位' in page.locator('#clocktext').text_content()
    assert page.locator('#slot').text_content()=='0'
    go('pos',7)
    for i in [0,1]:
        page.locator('#bit button').nth(i).evaluate("b=>b.click()")
        assert f'复制了 {i}' in page.locator('#clocktext').text_content()
    go('phase',1)
    for i in [1,0]:
        page.locator('#link button').nth(i).evaluate("b=>b.click()")
        assert ('有 0.00%' if i else '有 100.00%') in page.locator('#chaintext').text_content()
    assert '恢复了全长' in page.locator('#conetext').text_content()
    go('pieces',2)
    assert '仍然太长' in page.locator('#conetext').text_content()
    assert '0.5000' not in page.locator('#windowtext').text_content()
    if w==390:
        page.locator('#p19 .viz').screenshot(path='mobile.png')
    assert page.evaluate("Array.from(document.querySelectorAll('svg')).every(e=>e.children.length>2 && !e.innerHTML.includes('NaN'))")
 b.close()
 assert not errs,errs
assert re.search(r'Pages:\s+28',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('url count',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',doc))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',doc)))
from PIL import Image
sp.run(['pdftoppm','-png','-scale-to','378',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,29)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*7),(219,225,222))
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=92)
assert min(blank)>10 and min(heights)>34




print('Layout tests passed.')


