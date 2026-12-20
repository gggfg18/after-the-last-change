"""Render a standalone guide, inspect all three charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import json
import numpy as np
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='State-Constraint-v44'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v44.html').read_text('utf8')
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
    for val in [0,.5,3,12,6]:
        tab.locator('#q').fill(str(val))
        assert abs(float(tab.locator('#l1').inner_text().split()[-1])-val)<1.e-5
        assert abs(float(tab.locator('#l2').inner_text().split()[-1])-math.atan(val))<.000051
        assert tab.locator('#length circle').count()==2
    for val in [0,35,82,89,78]:
        tab.locator('#latitude').fill(str(val))
        assert abs(float(tab.locator('#kb').inner_text().split()[-1])-(1+.5625/math.cos(math.radians(val))**2))<.000501
        assert tab.locator('#poles circle').count()==2
    for mode in ('bounded','linear'):
        tab.locator('#'+mode).click()
        for N in (8,47,80,24):
            tab.locator('#n').fill(str(N))
            vals=[(j+.5)/(k-j-.5 if mode=='bounded' else k) for k in range(1,N+1) for j in range(k if mode=='bounded' else k*k)]
            assert int(tab.locator('#left').inner_text().split()[-1])==sum(v<1 for v in vals)
            assert int(tab.locator('#right').inner_text().split()[-1])==sum(1<=v<2 for v in vals)
    tab.emulate_media(media='print')
    gaps=tab.locator('article').evaluate_all("""es=>es.map(e=>{let f=e.querySelector('footer');return Math.round(f.getBoundingClientRect().top-f.previousElementSibling.getBoundingClientRect().bottom)})""")
    over=tab.locator('article').evaluate_all("""es=>es.map(e=>e.scrollHeight-e.clientHeight)""")
    print('Print gaps',gaps,'overflow',over)
    assert min(gaps)>=6 and max(over)<2
    assert not errors,errors
    tab.pdf(path=str(pdf),print_background=True,prefer_css_page_size=True,outline=True,tagged=True)
    assert int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(pdf)]))[1])==5
    print('Guide routes, charts, viewport and five print pages verified')
    b.close()
