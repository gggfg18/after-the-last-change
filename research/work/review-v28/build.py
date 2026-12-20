from pathlib import Path
import os,json,re,subprocess,sys
from playwright.sync_api import sync_playwright
os.chdir(Path(__file__).resolve().parents[2])
base=Path('work/review-v28')
out=Path('outputs/Last-Change-Audit-v28')
html=out.with_suffix('.html')
pdf=out.with_suffix('.pdf')
read=lambda p:p.read_text('utf8')
reg=json.loads(read(Path('outputs/Proof-Register-v28.json')))
ids={r['id'] for r in reg}
src=read(base/'audit.html')
links=set()
def inject(m):
    i=m.group()
    if i not in ids:return i
    links.add(i)
    return '<a href="Proof-Register-v28.html#'+i+'">'+i+'</a>'
src=re.sub(r'(?<![a-zA-Z0-9])(?:EQ|HT|NR|LC|JE|QM|[RZBA])\d\d(?![a-zA-Z0-9])',inject,src)
assert len(links)>=20
html.write_text(src,'utf8')
with sync_playwright() as pw:
 b=pw.chromium.launch()
 p=b.new_page(locale='zh-CN')
 p.goto(html.resolve().as_uri())
 p.evaluate('document.fonts.ready')
 for w in [360,390,1090]:
    p.set_viewport_size({'width':w,'height':860})
    assert p.evaluate("document.body.scrollWidth<=innerWidth")
    print(w,p.evaluate('document.body.scrollHeight'))
 p.emulate_media(media="print")
 def room():
    return p.locator('section').evaluate_all('ss=>ss.map(s=>Math.round(s.getBoundingClientRect().bottom-s.querySelector("main").getBoundingClientRect().bottom-77))')
 print("Room",room())
 assert min(room())>0
 # Keep references inside the webpage; in print the reference codes work as text in the original register.
 p.evaluate("""()=>{for(let a of document.querySelectorAll("a"))if(!a.href.startsWith("https://"))a.removeAttribute("href")}""")
 p.pdf(path=pdf,print_background=True,prefer_css_page_size=True,display_header_footer=False)
 print("PDF external links",read(base/'audit.html').count('https://'))
 p.emulate_media(media="screen")
 p.goto(Path('outputs/Proof-Register-v28.html').resolve().as_uri()+'#QM76')
 p.wait_for_function('document.fonts.status==="loaded"')
 for id in sorted(links):
    assert p.locator('#'+id).count()==1,id
 assert p.locator('#QM76').is_visible()
 p.locator('#QM76 a[href="#proof-two-events"]').click()
 p.wait_for_function('document.getElementById("proof-two-events").open')
 assert p.locator('#proof-two-events .katex-error').count()==0
 print('Valid registry anchors:',sorted(links))
 b.close()
print(re.search(rb"Pages:\s+([0-9]+)",subprocess.check_output(["pdfinfo",str(pdf)])).group(0))
subprocess.run(['pdftoppm','-scale-to','670','-png',str(pdf),str(base/'page')],check=True)
