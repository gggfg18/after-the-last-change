"""Print nine chapters as one PDF with linked contents."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=["near-change","measure-order","field-metric","single-spread","event-chart","variable-gain","smooth-echo","binary-law","lasting-limit"]
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v41.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 没有钟，场的关系能确定多久 · 第四十一版'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 41</p><h1>没有钟，场的关系能确定多久</h1><p class="lead">如果所有钟都停了，物理规律还会规定前后两次之间隔了多久吗？</p><p>先看 A、B 和 I。关心宇宙终局可直接读 F 和 H。仪器能否做到，另读 G。</p><h2>九篇推导</h2>'
        const ids=["LR01–06","LR07–12","LR13–18","LR19–24","LR25–30","LR31–36","LR37–42","LR43–48","LR49–54"]
        const key=["无须宇宙整体有统一的时间平移。每个态都留下短时差异。","从有序分割构成可加标尺。无限的未来能装进有限读数。","允许两次比较不同形状，第三阶就能恢复全部路径时长。","只重复同一形状，第五阶恢复固定标签线的时长。","解的比值可作坐标。周期世界里，两次出现能有完全一致的点值。","同一过去、漂移标尺和两个不同终局，何时成立，何时被排除。","光滑双窗控制及相位代价。再给一次同样的等待会改变结论。","从全部零关系恢复长短比，有限的全否报告仍可能漏掉变化。","从物理条件到事件身份，还要加哪一条原则。"]
        sections.slice(0,10).forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">本地研究稿，尚未经过独立同行评审。编号见 Proof-Register-v41。更新范围为 LR01–54，包含定义、反例和限制。所有判据均依赖模型、可用资料与精度。</p>'
        document.body.prepend(d)
        }""",names)
        tab.add_style_tag(content="""
          @page{size:A4;margin:18mm 18mm 19mm}
          *{print-color-adjust:exact;-webkit-print-color-adjust:exact}
          body{width:173mm;background:#fff;color:#16333e;font:14.4px/1.75 "Microsoft YaHei",sans-serif;line-break:strict;overflow-wrap:anywhere}
          h1,h2,h3{font-family:"Noto Serif SC",SimSun,serif;break-after:avoid;line-height:1.49;color:#0c4a51}
          h1{font-size:24px;padding:0 0 11px;border-bottom:2px solid #266260;margin:0 0 14px}
          h2{font-size:18px;margin:19px 0 8px;border-left:3px solid #bd602f;padding-left:10px}
          b,strong{color:#075c58}section+section{break-before:page}
          p{margin:7px 0 9px;orphans:2;widows:2}
          p:has(>strong:only-child){break-after:avoid}
          div.math,span.math,.katex-display,table,li{break-inside:avoid;overflow:visible}
          span.math{vertical-align:baseline}
          .katex-display{margin:.65em auto}
          .katex-display>.katex>.katex-html>.tag{position:static;margin-left:1.3em;display:inline-block}
          .katex{font-size:1.04em;color:#122f50}
          #intro .cap{margin:8px 0 16px;letter-spacing:2px;color:#995423;font-weight:bold}
          #intro .row2{padding:6px 0;margin:0}#intro h1{font-size:31px}#intro .lead{font-size:18px;color:#365b67}
          #intro .row2{border-bottom:1px solid #d4e0df;padding:3px 0}
          #intro .row2 a{font-weight:600;font-size:15.5px;text-decoration:none}
          #intro .row2 p{margin:1px 0;color:#445c6b}
          section:not(#intro){line-height:1.66;font-size:14.4px}
          section:not(#intro) p{margin:6.5px 0 7.5px}
          section:not(#intro) h2{margin:17px 0 7px}
          section:not(#intro) .katex-display{margin:.59em auto}
          #intro{font-size:13.8px;line-height:1.52}
          #intro .row2{padding:3.7px 0}
          #intro .row2{padding:4px 0} #intro h2{margin:13px 0 7px}
          section:not(#intro){font-size:15px;line-height:1.72}
          #intro .row2{padding:6px 0}
          h2:is(#B4,#C3,#D4,#F4,#H4,#I4){break-before:page}
          section:is(#proof-measure-order,#proof-field-metric,#proof-single-spread,#proof-binary-law,#proof-lasting-limit){font-size:16px;line-height:1.79}
          section:is(#proof-variable-gain){font-size:14.8px;line-height:1.70}
          .foot{margin:18px 0;padding:16px 20px;background:#e7f1ef;color:#364f58;font-size:13px}
        """)
        tab.evaluate("document.fonts.ready")
        assert tab.locator('.katex-error').count()==0,tab.locator('.katex-error').evaluate_all('es=>es.map(e=>[e.innerText,e.title])')
        stats=tab.evaluate("""()=>{
        const max=document.body.clientWidth;
        let scales=[];
        for(let m of document.querySelectorAll('.math')){
         const box=m.querySelector('.katex-html');
         let w=Math.max(box.getBoundingClientRect().width,box.scrollWidth,m.scrollWidth);
         if(w>max+1){let r=(max-10)/w;m.style.fontSize=(parseFloat(getComputedStyle(m).fontSize)*r)+'px';scales.push(r)}
        }
        return [Math.min(1,...scales),Array.from(document.querySelectorAll('.math')).filter(m=>m.scrollWidth>max+3).length]
        }""")
        print('Proof layout, minimum scale, overflows:',stats)
        assert stats[1]==0 and stats[0]>.51
        for file,title in [('Local-Response-v41-Proofs','最后一次变化之后　 ·　没有钟，场的关系能确定多久')]:
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>41　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=15
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
