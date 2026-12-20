"""Compare all 64 UI states with a recursion generating the 223 poset-compatible weak orders."""
from pathlib import Path
import itertools,os
from playwright.sync_api import sync_playwright
os.chdir(Path(__file__).resolve().parent)
out=Path('../../outputs').resolve()
out.mkdir(exist_ok=True,parents=True)
pagefile=out/'Six-Events-Lab.html'
pagefile.write_bytes(Path('lab.html').read_bytes())
pred={x:({i for i in range(3) if i!=x-3} if x>=3 else set()) for x in range(6)}
def all_layers(done=frozenset(),layers=()):
    if len(done)==6:
        yield layers
        return
    minimal=[i for i in pred if i not in done and pred[i]<=done]
    for length in range(1,len(minimal)+1):
        for picks in itertools.combinations(minimal,length):
            yield from all_layers(done.union(picks),layers+(picks,))
def cmp(layers):
    rank={x:i for i,picks in enumerate(layers) for x in picks}
    return [2 if rank[i]==rank[i+3] else int(rank[i]>rank[i+3]) for i in range(3)]
answer=[(cmp(r),len(r)==6) for r in all_layers()]
assert len(answer)==223
choices=list(itertools.product((-1,0,1,2),repeat=3))
counts=[]
for row in choices:
    eligible=[strict for r,strict in answer if all(a==b or a==-1 for a,b in zip(row,r))]
    counts.append([len(eligible),sum(eligible)])
with sync_playwright() as pw:
    b=pw.chromium.launch(headless=True)
    page=b.new_page(locale='zh-CN')
    errors=[];page.on('pageerror',lambda exc:errors.append(str(exc)))
    page.goto(pagefile.as_uri());page.evaluate('document.fonts.ready')
    assert not errors,errors
    values=page.evaluate("""rows=>rows.map(row=>{
      row.forEach((val,i)=>document.querySelector('[data-row="'+i+'"][data-value="'+val+'"]').click());
      if(document.querySelectorAll('[aria-pressed="true"]').length!=3)throw Error('pressed');
      return [Number(el('n').innerText),Number(el('strict').innerText.match(/[0-9]+/)[0])];
    })""",choices)
    assert values==counts
    prog=page.evaluate("""()=>Array.from({length:101},(_,i)=>{
        el('allow').value=i;el('allow').dispatchEvent(new Event('input'));
        return ['cost','bias','rev'].map(k=>parseFloat(el(k).innerText)/100);
    })""")
    for i,p in enumerate(prog):
        assert abs(p[1]+4*p[0]-1/3)<.00026
        assert abs(p[2]-(1-p[1])/2)<.00008
    page.reload()
    for w in (1280,800,390,360,320):
        page.set_viewport_size({'width':w,'height':940})
        for id,n in [('one',9),('reverse',0),('clear',223)]:
            page.locator('#'+id).click()
            assert page.evaluate('document.documentElement.scrollWidth')==w,w
            if id=='reverse':
                assert 'B₁ < A₁ < B₂ < A₂ < B₁'==page.locator('#witness').inner_text()
                assert page.locator('#scene line[stroke="#b63222"]').count()==4
                if w==1280:
                    page.evaluate('window.scrollTo(0,0)')
                    page.screenshot(path='lab-desktop.png')
                if w==390:page.locator('.grid').screenshot(path='lab-mobile.png')
            assert int(page.locator('#n').inner_text())==n
        assert page.evaluate("Array.from(document.links,a=>a.getAttribute('href'))")==['Six-Events.pdf','Passage.html']
    assert not errors,errors
    b.close()
print("Lab passed. 64 order combinations, 101 probability choices, 5 widths, 223 weak orders.")
print("One blue first leaves",values[choices.index((1,-1,-1))])

