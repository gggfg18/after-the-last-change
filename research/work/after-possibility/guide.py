"""Render a standalone guide, inspect all three charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import json
import numpy as np
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='After-Possibility-v45'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v45.html').read_text('utf8')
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
    for g,m in [(50,24),(100,20),(101,3),(120,10),(120,11)]:
        tab.locator('#gain').fill(str(g))
        tab.locator('#size').fill(str(m))
        assert abs(float(tab.locator('#cost').inner_text().split()[-1])-(2+(1-g/100)*m))<1.e-8
        if g>100:assert int(tab.locator('#first').inner_text().split()[-1])==200//(g-100)+1
    for x in (0,100,101,200,201,300,150):
        tab.locator('#force').fill(str(x))
        for s,y in (('A',200),('B',100)):
            assert ('可有' in tab.locator('#res'+s).inner_text())==(x<=y)
    for v in (0,9,74,75,5):
        tab.locator('#radius').fill(str(v))
        assert abs(float(tab.locator('#forever').inner_text().split()[-1][:-1])-90*(150-2*v)/150)<.051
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
