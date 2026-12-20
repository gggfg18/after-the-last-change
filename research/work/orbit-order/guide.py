"""Render a standalone guide, inspect both charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import json
import numpy as np
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='Orbit-Order-v43'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v43.html').read_text('utf8')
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
    for f in (1.1,3.,4.,2.):
        tab.locator('#factor').fill(format(f,"g"))
        assert abs(float(tab.locator('#down').inner_text().split()[-1])-1/f)<.00006
        assert abs(float(tab.locator('#up').inner_text().split()[-1])-f)<.00006
        assert tab.locator('#intervals circle').count()==6
    for u in [-.4,-.2,.005,.3,.4,0]:
        tab.locator('#moment').fill(str(u))
        p=1+4*u*u
        v=math.sqrt(1-16*u**4)
        assert abs(float(tab.locator('#vol').inner_text().split()[-1])-v)<6e-8
        assert abs(float(tab.locator('#curv').inner_text().split()[-1])+32*u**3/(v*p))<6e-7
        assert tab.locator('#volume circle').count()==1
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
