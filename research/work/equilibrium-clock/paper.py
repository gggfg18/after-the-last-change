"""Print the nine local chapters as a navigable PDF, plus the future observation argument."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=["grid-past","thermal-branch","label-speed","start-cost","kept-label","late-entropy","boundary-clock","fold","readout-energy"]
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v23.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 热平衡之后，什么还会变 · 第二十三版研究稿'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 23</p><h1>热平衡之后，什么还会变</h1><p class="lead">如果整台机器都在热平衡里，它还能记住出发时的样子吗？</p><p>先看 A2、B2、D8、E1 和 F6。A 篇给出变化关联，B 篇检验无误读出的起点。E 篇要求起点和终点使用同一个读头。F、G、I 篇再问，调查者只能接触未来时怎么办。</p><h2>九篇证明</h2>'
        const ids=['EQ01–10','EQ11–24','EQ25–34','EQ35–42','EQ43–52','EQ53–60','EQ61–70','EQ71–73','EQ74–79']
        const key=['平衡中的一段过去、测量反作用和能量。','正温量子平衡里的标签、读错和静止条件。','分支改变的速度能做到多大。','把起点交给验收者，求最低资源。','若要自己保留原始标签，哪些能力会消失。','德西特模型里剩余的相对熵和可分辨时刻。','只有未来的信号，高频怎样改变结论。','从有限次关联推断观测的能量增量。','从有限读头得到实际可检验的频率限制。']
        sections.forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">编号对应配套的 Proof-Register-v23。各篇字母和符号在本篇内使用。文中有定义、反例、依赖标准定理的论证和待审推导。B、C、E、G、H 篇中的长推导尤其需要外部独立复核。脚本检验有限实例。全文不假定实际宇宙必有最后一次变化。</p>'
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
        tab.evaluate("window.kept=['start-cost','kept-label'].map(n=>document.getElementById('proof-'+n));window.extra=['thermal-branch','late-entropy','boundary-clock','readout-energy'].map(n=>document.getElementById('proof-'+n))")
        for file,title in [('Equilibrium-v23-Proofs','时间、变化与可观测性　 ·　热平衡之后，什么还会变'),('Remembering-Start-v23','起点记录　 ·　初始自由能与时距'),('Future-Equilibrium-v23','时间与变化　 ·　热平衡与未来区域')]:
            if file.startswith('Remembering'):
                tab.evaluate("""()=>{document.body.replaceChildren(...window.kept);document.title='起点与旧记录 · D 与 E 篇'}""")
            if file.startswith('Future'):
                tab.evaluate("""()=>{document.body.replaceChildren(...window.extra);document.title='热态与未来 · B、F、G、I 篇'}""")
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>23　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=(28 if file.startswith("Equilibrium") else 4)
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
