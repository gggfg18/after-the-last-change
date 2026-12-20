"""Print eight chapters as one PDF with linked contents."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=["lapse","half-sphere","two-dials","positive-volume","transport-edge","one-energy","missing-segment","bare-order"]
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v29.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 只剩先后的宇宙 · 第二十九版'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 29</p><h1>只剩先后的宇宙</h1><p class="lead">撤去外部时标，能否从宇宙内部重新得到一段时长？</p><p>主线先读 A4、A10、H3–6 和 H10。量子化的适用范围见 B1、D12 和 G1。</p><h2>八篇推导</h2>'
        const ids=["RT01–10","RT11–18","RT19–27","RT28–39","RT40–47","RT48–54","RT55–64","RT65–77"]
        const key=['奇异经典约束、最大延拓与重参数。','由量子几何门槛的关系问题恢复角距。','无理双频标签与联合读数的歧义。','正宇宙常数下的体积、边界与频率支。','一阶量子约束及内部记忆。','谱匹配、边界选择与物理投影。','预解式的极限及最小自伴实现。','保序对称性、顺时测量及反例。']
        sections.slice(0,8).forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">本地研究稿，尚未经过独立同行评审。编号见 Proof-Register-v29。各章分别说明固定哪些物质规律。A 至 H 未被合并成同一套宇宙定律。真实宇宙是否满足这些条件仍需物理证据。</p>'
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
          #intro h1{font-size:31px}#intro .lead{font-size:18px;color:#365b67}
          #intro .row2{border-bottom:1px solid #d4e0df;padding:3px 0}
          #intro .row2 a{font-weight:600;font-size:15.5px;text-decoration:none}
          #intro .row2 p{margin:1px 0;color:#445c6b}
          section:not(#intro){line-height:1.67;font-size:14.4px}
          section:not(#intro) p{margin:6.5px 0 7.5px}
          section:not(#intro) h2{margin:17px 0 7px}
          section:not(#intro) .katex-display{margin:.59em auto}
          #proof-transport-edge{line-height:1.62!important;font-size:13.85px!important}
          #proof-transport-edge p{margin:5px 0!important}
          #proof-transport-edge h2{margin-top:13px!important}
          #proof-positive-volume{line-height:1.62!important;font-size:14.05px!important}
          #proof-positive-volume p{margin:5px 0!important}
          #proof-positive-volume h2{margin-top:13px!important}
          #proof-positive-volume .katex-display{margin:.45em auto!important}
          #proof-bare-order{line-height:1.73!important}
          #proof-bare-order h2{margin-top:22px!important}
          
          section#proof-internal-response p,section#proof-collisions p{margin:5px 0 6px}
          section#proof-collisions .katex-display{margin:.49em auto}
          #proof-trace-gravity{line-height:1.62!important;font-size:14.1px!important}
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
        for file,title in [('Bare-Order-v29-Proofs','最后一次变化之后　 ·　只剩先后的宇宙')]:
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>29　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=18
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
