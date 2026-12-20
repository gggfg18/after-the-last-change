"""Print eight chapters as one PDF with linked contents."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=["joule","damping","absorption","inertia","phase-selection","stored","late-split","when-over"]
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v27.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 最后的电流 · 第二十七版'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 27</p><h1>最后的电流</h1><p class="lead">当物质能够吸收电磁场，最后一次变化能否真正发生？</p><p>先读 C7、D8、G5 和 H1–H7。E4 给出精确的停止判据。</p><h2>八篇推导</h2>'
        const ids=["JE01–07","JE08–15","JE16–23","JE24–31","JE32–39","JE40–47","JE48–55","JE56–63"]
        const key=['以场能和净吸收率判定能否有限归零。','在静态几何上排除最后一次耗散。','让最后的能量变成热，得到完整的停止历史。','检查电流储能能否使电磁场重新出现。','求出在有限时间停下所需要的初始相位。','保留静止电荷，构造能停在非零值的场。','在同一物质律里比较两条真正不同的最大历史。','判断何时再无变化的可能与此后的几何时长。']
        sections.slice(0,8).forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">本地研究稿，尚未经过独立同行评审。编号见 Proof-Register-v27。各章分别说明固定哪些物质规律。物质律为检验逻辑关系而构造。真实宇宙是否满足这些条件仍需物理证据。</p>'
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
          section#proof-internal-response,section#proof-collisions{line-height:1.60}
          section#proof-internal-response p,section#proof-collisions p{margin:5px 0 6px}
          section#proof-collisions .katex-display{margin:.49em auto}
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
        for file,title in [('Last-Current-v27-Proofs','最后一次变化之后　 ·　最后的电流')]:
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>27　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=23
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
