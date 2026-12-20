"""Build HTML, PDF and short reading copy, validate interactions, margins and URLs."""
import json,os,re,math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Inner-Observer-v22'
def signal_data():
    # C2--C5 radial calculation. Source y(r)=sqrt(4*pi)*sinh(r)*v(r).
    import numpy as np
    from scipy.fft import dst
    def sample(R,N):
        dx=R/N
        x=dx*np.arange(1,N)
        mask=np.abs(x-2)<1
        u=np.zeros_like(x)
        u[mask]=np.exp(-1/(1-(x[mask]-2)**2))
        k=np.arange(1,N)*np.pi/R
        dk=np.pi/R
        U=dx*dst(u,type=1)/np.sqrt(2*np.pi)
        k,U=k[k<=180],U[k<=180]
        a=2/np.pi*(dx*(x@u))**2
        f=k**2*U
        F=dk/2*np.sum((f/k)**2)
        sc=math.sqrt(F/(dk/2*(np.sum((U/k)**2)+a/2)))
        def one(g,z):
            q=[]
            for t in np.linspace(0,40,401):
                h=.5*g*g/k**3
                D=dk*(np.sum(h*(2*np.sin(k*t/2)**2)/np.tanh(np.pi*k))+z*t*t/(8*np.pi))
                S=dk*(np.sum(h*np.sin(k*t))+z*t/4)
                q.append((D,S))
            return np.array(q)
        return np.array([one(f,0),one(sc*U,sc*sc*a)]),sc*sc*a,F,sc
    raw,a,F,sc=sample(168,32768)
    other,a2,F2,sc2=sample(140,16384)
    assert np.max(abs(raw-other))<2e-6
    assert abs(F-F2)+abs(a-a2)+abs(sc-sc2)<2e-6
    lam=np.sqrt(.40/a)
    vals=.5+.5*np.exp(-lam**2*raw[:,:,0])*np.cos(np.linspace(0,10*np.pi,401)+lam**2*raw[:,:,1])
    assert np.all((vals>=0)&(vals<=1))
    print("radial samples; lambda, shared F, normalization, last probabilities",lam,F,sc,vals[:,-1])
    return json.dumps(vals.round(9).tolist(),separators=(',',':'))

def read(f):return Path(f).read_text('utf8')
html='\n'.join(read(p+'.html') for p in ['guide']).replace('@@CSS@@',read('style.css'))+'\n<script>'+read('charts.js').replace('@@SIGNALS@@',signal_data())+'</script></body></html>'
captions='信号 判据 日期 核验 程序 代价 范围 时长'.split()
html=re.sub(r'<a href="([a-z]+)\.md">(.*?)</a>',r'\2',html)
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    assert html.count(tag)==1
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>宇宙里的读者　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　08</span></footer>'+html[j:]
assert '@@' not in html
def route(m):
    return '<p class="cite">'+re.sub(r'\b[BAOIHGFEDQJMPZYXWVUTSKNRCL]\d\d\b|(?<![A-Za-z0-9])[BAOIHGFEDQJMPZYXWVUTSKNRCL]\d\d(?![A-Za-z0-9])',lambda v:'<a target="_blank" href="Proof-Register-v22.html#'+v[0]+'">'+v[0]+'</a>',m[1])+'</p>'
ids={item['id'] for item in json.loads(read(dest/'Proof-Register-v22.json'))}
screen=re.sub(r'<p class="cite">(.*?)</p>',route,html)
assert set(re.findall('Proof-Register-v22.html#([A-Z][0-9]{2})',screen))<=ids
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
core=dest/'Observer-Results-v22.pdf'
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert not errors,errors
 for chart,word in [('age','96.94%'),('dates','332'),('record','100.0%'),('device','0.002077'),('price','0.50000'),('range','相差 6')]:
    assert word in page.locator('#'+chart+'info').inner_text(), page.locator('#'+chart+'info').inner_text()
 assert page.evaluate('Math.abs(slope(2)-.5)<1e-12 && dimension(3)==38 && opposite(1)==1 && response(0)(0)==1 && response(1)(0)==1 && response(1)(20)>.43 && response(0)(20)<.04')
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
    for ctrl,k in [('horizon',41),('days',10),('phase',21),('size',4),('windowLength',20),('radius',12)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.getElementById(key).closest('.viz').textContent)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert page.evaluate("Array.from(document.querySelectorAll('nav a')).every(a=>!a.hash||!!document.querySelector(a.hash))")
    if w==390:
        page.locator('#p6 .viz').screenshot(path='phone.png')
        page.locator('#p4').screenshot(path='phone16.png')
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
