"""Generate a self-contained Chinese web note and its printable copy."""
import csv, json, os, re, math,subprocess as sp
from pathlib import Path
from playwright.sync_api import sync_playwright
from PIL import Image
from scipy.special import ndtri
os.chdir(Path(__file__).resolve().parent)
dest=Path('../../outputs').resolve()
dest.mkdir(parents=True,exist_ok=True)
stem=dest/'Cosmic-Futures'
def read(f):return Path(f).read_text('utf8')
fits=json.loads(read('fits.json'));data=json.loads(read('results.json'))
pulse=json.loads(read('pulse_check.json'))
table='';obs=[]
with open('predictions.csv',encoding='utf8') as fp:
 for row in csv.DictReader(fp):
    z,d,e,c,v=map(float,(row[k] for k in ['z','data','sigma','LCDM','positive']))
    assert row['positive']==row['zero']==row['negative']
    table+=f'<tr><td>{z:g}</td><td>{row["observable"][1]}</td><td>{d:.4f} ± {e:.4f}</td><td>{c:.4f}</td><td>{v:.4f}</td></tr>'
    obs.append([(c-d)/e,(v-d)/e])
slopes=''
for r in data['speed']:
    t0,t1=r['bracket']
    slopes+=f'<tr><td>{r["S"]:g}</td><td>{r["min"]:.3f}</td><td>{r["turn"]:.4f}</td><td>{math.floor(t0*1e3)*.001:.3f} – {math.ceil(t1*1e3)*.001:.3f}</td></tr>'
pairs=[dict(d=q['delta'],p=q['success'],turn=q['plus']['turn'],samples=math.ceil((2*ndtri(.9)/q['D'])**2)) for q in fits['pairs'] if q['D'] is not None]
script=read('charts.js').replace('@@DATA@@',json.dumps(dict(observed=obs,stats=data['stats'],past=data['past'],pairs=pairs,b=pulse['amplitude']),separators=(',',':')))
growth=json.loads(read('growth.json'))['rows'][:4]
grows=''.join(f'<tr><td>{a["s"]*100:.0f}%</td><td>{a["today_rate"]:.4f}</td><td>{a["amp"]:.4f}</td><td>{a["chi2"]:.4f}</td></tr>' for a in growth)
html='\n'.join(read(p+'.html') for p in ['history','measure','bounds','growth']).replace('@@GROWTH@@',grows).replace('@@TABLE@@',table).replace('@@CSS@@',read('style.css')).replace('@@SLOPE@@',slopes)+'\n<script>'+script+'</script></body></html>'
captions='三种未来 结局分类 光滑延拓 距离检验 观测对照 同一势函数 微小差别 预测代价 时间下界 因果过去 等能量检验 结论 物质组成 增长率'.split()
for i,c in enumerate(captions,1):
    tag=f'<section class="sheet" id="p{i}">'
    html=html.replace(tag,tag+f'<header>最后一次变化之后<span>宇宙的未来　 /　{c}</span></header><article>')
    j=html.index('</section>',html.index(tag))
    html=html[:j]+f'</article><footer>时间、变化与可观测性　 ·　 本地研究稿<span>{i:02d}　/　14</span></footer>'+html[j:]
assert '@@' not in html
stem.with_suffix('.html').write_text(html,'utf8')
pdf=stem.with_suffix('.pdf')
with sync_playwright() as pw:
 b=pw.chromium.launch(headless=True)
 page=b.new_page(locale='zh-CN')
 errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
 page.emulate_media(media='print')
 page.goto(stem.with_suffix('.html').as_uri());page.evaluate('document.fonts.ready')
 assert '50.005227' in page.locator('#costnote').inner_text()
 blank=page.evaluate("Array.from(document.querySelectorAll('section.sheet')).map(e=>Math.round(e.querySelector('footer').getBoundingClientRect().top-e.querySelector('article').getBoundingClientRect().bottom))")
 heights=page.evaluate("Array.from(document.querySelectorAll('.sheet')).map(e=>Math.round(e.getBoundingClientRect().bottom-e.querySelector('footer').getBoundingClientRect().bottom))")
 print("Print margins",blank,heights)
 page.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
 page.emulate_media(media='screen')
 for w in (360,390,768,1300):
    page.set_viewport_size({'width':w,'height':860})
    assert page.evaluate('document.documentElement.scrollWidth-window.innerWidth')==0,w
    for ctrl,k in [('now',219),('which',13),('offset',6)]:
        assert page.evaluate("""key=>{let e=document.getElementById(key),k=0;for(let v=+e.min;v<=+e.max+.00001;v+=+e.step){
        e.value=v;e.dispatchEvent(new Event('input'));k++;
        if(/NaN|undefined|Infinity/.test(document.querySelector('body').innerText)||
           Array.from(document.querySelectorAll('svg')).some(s=>s.innerHTML.includes('NaN')||!s.children.length))throw Error('bad chart '+key);
        }return k;}""",ctrl)==k
    assert '结束' in page.locator('#readout').inner_text()
    assert page.locator('.obs tr.hi td').first.inner_text()=='2.33'
    page.evaluate("lookup('now').value=-.15;branch();")
    assert '重叠' in page.locator('#readout').inner_text()
    if w==390:page.locator('#p1 .viz').screenshot(path='phone.png')
 b.close()
 assert not errors,errors
assert re.search(r'Pages:\s+14\b',sp.check_output(['pdfinfo',str(pdf)]).decode('utf8','ignore'))
links=set(re.findall(r'https?://\S+',sp.check_output(['pdfinfo','-url',str(pdf)]).decode('utf8','ignore')))
print('Links',len(links),'expected',len(set(re.findall(r'href="(https://.*?)"',html))))
assert len(links)==len(set(re.findall(r'href="(https://.*?)"',html)))
sp.run(['pdftoppm','-png','-scale-to','435',str(pdf),'proof'],check=True)
ims=[Image.open(f'proof-{i:02d}.png') for i in range(1,15)]
a=Image.new('RGB',(ims[0].width*4,ims[0].height*4))
for i,im in enumerate(ims):a.paste(im,(i%4*im.width,i//4*im.height))
a.save('proof.jpg',quality=93)
assert min(blank)>10 and min(heights)>34
print('A4 proof, PDF links and web interaction checks passed.')
