"""Render a standalone guide, inspect both charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import paper,front_test,json
import numpy as np
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='Field-Memory-v42'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
t=np.linspace(0.,1.,201)
a=front_test.harmonic(t)[:,1:]
assert np.max(np.abs(a[t<=.2]))<1e-10 and np.max(a[:,1])<.0046
a[t<=.2]=0
src=src.replace("/*SIGNAL*/",json.dumps(a.round(12).tolist()))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v42.html').read_text('utf8')
assert all(('id="'+code+'"') in reg for code in re.findall(r'href="[^"]*#([A-Z]{2}\d+)',src))
with sync_playwright() as pw:
    b=pw.chromium.launch()
    tab=b.new_page()
    errors=[]
    tab.on('pageerror',lambda e:errors.append(str(e)))
    tab.goto(html.as_uri())
    tab.evaluate('document.fonts.ready')
    for width in (320,360,390,740,1200):
        tab.set_viewport_size({'width':width,'height':800})
        assert tab.evaluate('document.body.scrollWidth<=innerWidth')
        if width==390:tab.screenshot(path=str(p/'mobile.png'),full_page=True)
    for t0 in ('0','2.5','6','3'):
        tab.locator('#age').fill(t0)
        x=10**float(t0)
        for s0 in ('0.001','0.15','1','0.5'):
            tab.locator('#size').fill(s0)
            s=math.pi*float(s0)
            for k,h in [('fixed',1.),('twice',x)]:
                y=float(tab.locator('#'+k).inner_text().split()[-1])
                assert math.isclose(y,min(1.,h/(1/s+x*(math.pi-s))),rel_tol=.0051)
        tab.locator('#near').click()
        assert tab.locator('#frac').inner_text()=='1−1/(πt)'
        tab.locator('#full').click()
        assert float(tab.locator('#fixed').inner_text().split()[-1])==1.
        tab.locator('#half').click()
    for j in [0,40,110,200,160]:
        tab.locator('#when').fill(str(j))
        assert abs(float(tab.locator('#z').inner_text().split()[-1])-a[j,1])<6e-8
        assert tab.locator('.plot svg circle[stroke="white"]').count()==4
    tab.emulate_media(media='print')
    gaps=tab.locator('article').evaluate_all("""es=>es.map(e=>{let f=e.querySelector('footer');return Math.round(f.getBoundingClientRect().top-f.previousElementSibling.getBoundingClientRect().bottom)})""")
    over=tab.locator('article').evaluate_all("""es=>es.map(e=>e.scrollHeight-e.clientHeight)""")
    print('Print gaps',gaps,'overflow',over)
    assert min(gaps)>=6 and max(over)<2
    assert not errors,errors
    tab.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
    assert int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])==4
    print('Guide routes, charts, viewport and four print pages verified')
    b.close()
paper.paper()
