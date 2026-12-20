"""Print the six local chapters as a navigable PDF, plus the future observation argument."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=["one-start","energy-reader","cosmic-lab","window-price","moving-reader","future-cone"]
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v22.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 如果读者也在宇宙里 · 第二十二版研究稿'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 22</p><h1>如果读者也在宇宙里</h1><p class="lead">从今天起一直调查，最远能追回哪一段过去？</p><p>先读 F7 的一般判据和 F14 的时间解释。C 篇给出具体物理模型，F 篇将它扩展到没有统一时长限制的调查。要核查内部装置，读 A、B、E 篇。D 篇单独解决上一版的有限窗口问题。</p><h2>六篇证明</h2>'
        const ids=['B01–11','B12–22','B23–36','B37–48','B49–59','B60–73']
        const key=['日期、答案、记忆与控制一起计算的最低空间。','为什么只统计翻转会高估仪器能力。','在相同的宇宙温度下，哪种耦合可以保住阶段。','调和比较、正系数构造和复查表的能量首项。','连续时间内固定耦合的两次询问与精度代价。','过去留存的消息、能区别的起点与可累加的时长。']
        sections.forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">编号对应配套的 Proof-Register-v22。各篇字母和符号在本篇内使用。文中有定义、反例、依赖标准定理的论证和待审推导。C、D、F 篇中的长推导尤其需要外部独立复核。脚本检验有限实例。全文不假定实际宇宙必有最后一次变化。</p>'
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
          #intro .row2{border-bottom:1px solid #d4e0df;padding:6px 0}
          #intro .row2 a{font-weight:600;font-size:15.5px;text-decoration:none}
          #intro .row2 p{margin:3px 0;color:#445c6b}
          section:not(#intro){line-height:1.67;font-size:14.4px}
          section:not(#intro) p{margin:6.5px 0 7.5px}
          section:not(#intro) h2{margin:17px 0 7px}
          section:not(#intro) .katex-display{margin:.59em auto}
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
        tab.evaluate("window.extra=['cosmic-lab','future-cone'].map(n=>document.getElementById('proof-'+n))")
        for file,title in [('Inner-Observer-v22-Proofs','时间、变化与可观测性　 ·　如果读者也在宇宙里'),('Finite-Window-v22','数学附篇　 ·　有限窗口的能量'),('Surviving-Time-v22','时间与变化　 ·　德西特实验室和整个未来')]:
            if file.startswith('Finite'):
                tab.evaluate("""()=>{document.body.replaceChildren(document.querySelector('#proof-window-price'));document.title='有限窗口的能量 · D 篇'}""")
            if file.startswith('Surviving'):
                tab.evaluate("""()=>{document.body.replaceChildren(...window.extra);document.title='调查到无限未来 · C 与 F 篇'}""")
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>22　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=(29 if file.startswith("Inner") else 4)
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
