"""Render a standalone guide, inspect both charts, verify links and ink."""
from pathlib import Path
import math,re,subprocess as sp
from playwright.sync_api import sync_playwright
import paper
p=Path(__file__).resolve().parent
out=p.parents[1]/'outputs'
name='Local-Response-v41'
def read(q):return (p/q).read_text('utf8')
src=read('guide.html').replace('/*STYLE*/',read('style.css')).replace('/*SCRIPT*/',read('charts.js'))
html=out/(name+'.html')
html.write_text(src,'utf8')
pdf=out/(name+'.pdf')
reg=(out/'Proof-Register-v41.html').read_text('utf8')
assert all(('id="'+code+'"') in reg for code in re.findall(r'href="[^"]*#(LR\d+)',src))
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
    for key,values in [('H',[0,1,.05,.45]),('T',[5,0,2,3.5])]:
        for value in values:
            tab.locator('#'+key).fill(str(value))
            assert float(tab.locator('#'+key.lower()+'read').inner_text())==value
            assert tab.locator('.plot svg circle[stroke="white"]').count()==4
    assert '5.000' in tab.evaluate("()=>lengthAt(5,0).toFixed(3)")
    for t in (0.25,2.,3.5,5.):
        s=sum(math.exp(-(r:=(i+.5)*t/20000)**2*math.exp(-1/r)) for i in range(20000))*t/20000
        assert abs(s-tab.evaluate('integral('+str(t)+')'))<1e-8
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
