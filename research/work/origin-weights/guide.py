"""Render a standalone guide, inspect all three charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import json
import numpy as np
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='Origin-Weights-v46'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v46.html').read_text('utf8')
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
    for i in range(2,10):
        tab.locator('#ways').fill(str(i))
        assert abs(float(tab.locator('#rep').inner_text().split()[-1][:-1])-100/(i+1))<=.051
    for i in [0,17,55,100,25]:
        tab.locator('#mix').fill(str(i))
        assert abs(float(tab.locator('#worst').inner_text().split()[-1])-max(i/100,(1-i/100)/3))<=.00051
    for i in [0,1,5,68,100,60]:
        tab.locator('#corr').fill(str(i))
        assert abs(float(tab.locator('#bound').inner_text().split()[-1])-i*.01*math.sqrt(2/3))<=.00051
    tab.locator('#ways').fill("2")
    assert tab.locator('svg').count()==4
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
