"""Render a standalone guide, inspect all three charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import json
import numpy as np
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='Kept-Past-v47'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
from fluid_test import qs,values,a
def state(day):
    if day>=0:return [0,1,1]
    x=qs(-day*.01)
    y,r=values(-math.log1p(-x)/2)
    return [round(math.sqrt(x),10),round(y/a,10),round(r/a,10)]
data=[state(d) for d in range(-150,46)]
assert max(max(t) for t in data)<2.5
src=src.replace('/*SIGNALS*/',json.dumps(data))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v47.html').read_text('utf8')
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
    for v in (-150,-98,-1,0,45,-47):
        tab.locator('#date').fill(str(v))
        for i,name0 in enumerate(['signal','stored','copy']):
            assert abs(float(tab.locator('#'+name0).inner_text().split()[-1])-data[150+v][i])<=.00051
    for n,u in [(1,0),(1,8),(6,9),(5,10),(7,40),(10,99),(4,21)]:
        tab.locator('#count').fill(str(n));tab.locator('#prior').fill(str(u))
        k=0 if not u else 1+u//10
        assert int(tab.locator('#lower').inner_text().split()[1])==k
        assert int(tab.locator('#candidates').inner_text().split()[1])==sum(math.comb(n,h) for h in range(k,n+1))
    for n,v in [(0,51),(4,99),(2,65),(3,85)]:
        tab.locator('#copies').fill(str(n));tab.locator('#reliability').fill(str(v))
        factor=-math.log1p(-(v/50-1)**2)/(4*math.pi)
        for j,key in [(1,'linear'),(2,'square')]:
            assert abs(float(tab.locator('#'+key).inner_text().split()[-1])-factor*sum(1/i**j for i in range(1,10**n+1)))<=.000051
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
