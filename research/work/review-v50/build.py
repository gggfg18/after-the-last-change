from pathlib import Path
import re,html,json,subprocess,tempfile
from hashlib import sha256
from PIL import Image
from playwright.sync_api import sync_playwright
base=Path(__file__).resolve().parent
root=base.parents[1]
out=root/'outputs'
dest=out/'Last-Change-Audit-v51.html'
pdf=dest.with_suffix('.pdf')
reg='Proof-Register-v51.html'
alltags=set(re.findall(r'id="([^"]+)"',(out/reg).read_text('utf8')))
D={k['id']:k for k in json.loads((out/'Proof-Register-v51.json').read_text('utf8'))}
raw=(base/'pages.html').read_text('utf8')
raw=raw.replace('<section id="loops">',(base/'extra.html').read_text('utf8')+'\n<section id="loops">')
raw=raw.replace('核对 v50 完整包中 1,647 份研究材料与本地哈希。其中文件有 1,630 份与 v49 相同。按压缩后字节计约 97.8% 为继承材料。','核对 v50、v51 完整包的文件哈希。v51 的 1,674 份研究材料里，1,647 份与 v50 相同。按压缩后字节计，继承部分约占全包的 97.8%。')
raw=raw.replace('若 f 的均值为正，独立性和真实和假设的下一位分布都允许两种结果，故两边对每个起点的期望均为正。','若 f 均值为正，由于下一位独立且两种分布都允许 0 和 1，双方在每个起点的期望均为正。')
raw=raw.replace('脚本，均通过。','脚本，均通过。').replace('暂时','暂时')
raw=raw.replace('在同一分支任意晚近似重现','在同一条历史中任意晚地近似重现')
raw=raw.replace('第 51 版清单</a>','第 51 版清单</a>　·　<a href="Causal-End-v51.html">第 51 版正文</a>')
raw=raw.replace('</section>\n<section id="decision">','''<div class="note"><b>循环论证要另判</b>　若从内部无法分辨出发，先规定凡不可分辨者都算同一个时刻，再宣称物理学已证明时间消失，决定答案的就是中间那条规定。抽查的主证明把这条原则单列。没有充分依据把整组证明判为循环。</div>
</section>
<section id="decision">''')
raw=raw.replace('–','-').replace('⟹','→')
def link(m):
    k=m[1]
    assert k in alltags and k in D,k
    return '<a data-id="'+k+'" title="'+html.escape(D[k]['title'],quote=True)+'" href="'+reg+'#'+k+'">'+k+'</a>'
raw=re.sub(r'\[\[([A-Z]+\d+)\]\]',link,raw)
assert '[[' not in raw
nav='<nav>'+''.join('<a href="#'+k+'">'+v+'</a>' for k,v in zip(('start','work','audit','draft','stop','loops','decision'),('总览','已有成果','计数反例','因果网','重启','重复投入','下一步')))+'</nav>'
text='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>最后一次变化之后 | 第 51 版复审</title><style>'+(base/'style.css').read_text('utf8')+'</style><body>'+nav+raw+'</body></html>'
refs=set(re.findall(r'href="([^"]+)"',text))
evidence=set()
for ref in refs:
    if ref.startswith('https:'): continue
    if ref.startswith('#'):
        assert 'id="'+ref[1:]+'"' in raw
        continue
    src=(out/ref.split('#')[0]).resolve()
    assert src.is_file(),src
    evidence.add(src)
evidence.update([root/D[k]['source'] for k in re.findall('data-id="([^"]+)"',text)])
(base/'sources.txt').write_text(''.join(sha256(f.read_bytes()).hexdigest()+'  '+f.relative_to(root).as_posix()+'\n' for f in sorted(evidence)),encoding='utf8')
print('Links checked',len(refs),'sources',len(evidence))
dest.write_text(text,'utf8')
with sync_playwright() as w:
    b=w.chromium.launch(headless=True)
    pg=b.new_page(viewport={'width':375,'height':812})
    pg.goto(dest.as_uri())
    pg.evaluate('document.fonts.ready')
    assert pg.evaluate('document.documentElement.scrollWidth<=innerWidth')
    pg.set_viewport_size({'width':661,'height':1100})
    pg.emulate_media(media='print')
    print(pg.locator('section').evaluate_all('els=>els.map(e=>[e.id,e.offsetHeight])'))
    pg.pdf(path=pdf,print_background=True,prefer_css_page_size=True,outline=True,display_header_footer=True,header_template='<span></span>',footer_template='<div style="font:10px sans-serif;width:100%;margin:0 17.5mm;color:#195257;text-align:right">最后一次变化之后　·　复审　　 <span class=pageNumber></span>　/　<span class=totalPages></span></div>')
    b.close()
info=subprocess.check_output(['pdfinfo',str(pdf)]).decode('utf8',errors='replace')
print(re.search('Pages:.*',info)[0])
folder=base/'tmp'/'pdfs'
folder.mkdir(parents=True,exist_ok=True)
subprocess.run(['pdftoppm','-scale-to','1080','-png',str(pdf),str(folder/'page')],check=True)
files=sorted(folder.glob('page-*.png'))
sheet=Image.new('RGB',(4*349,((len(files)+3)//4)*489),'#d7e0db')
for i,f in enumerate(files):
    im=Image.open(f).convert('RGB')
    im.thumbnail((339,479))
    sheet.paste(im,(5+349*(i%4),5+489*(i//4)))
sheet.save(folder/'sheet.png')
assert int(re.search(r'Pages:\s*(\d+)',info)[1])==7
