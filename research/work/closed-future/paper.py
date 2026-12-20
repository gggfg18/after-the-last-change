"""Print the six local chapters as a navigable PDF, plus the stand-alone asymptotic argument."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=['two-ledgers','smooth-flow','record-front','branch-stream','no-advance','hilbert-edge']
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v20.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 一次启动以后 · 第二十版研究稿'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 20</p><h1>如果宇宙只能启动一次</h1><p class="lead">当外界不再送来新消息，封闭系统还能形成多长的可核对记录？</p><p>原问题关心一切变化是否真会终止。这里检验几种可能的物理理由。若只想读一条论证，先看 B10 的减速例子、B12 的零测限制，再读 C2、C3 和 C6。前者给出无限事件，后者要求留下副本。</p><h2>六篇证明</h2>'
        const ids=['O01–08','O09–20','O21–33','O34–47','O48–59','O60–68']
        const key=['先检查两位读者能否独立读出一致的公平记录。','把初态精度、指针运动和永久存档分开看。','近邻写入器允许复查。单头模型另有零错等待下界。','让检查本身参与演化，测试读数所需的能量。','禁止提前交付，计算可容许的迟到和失败率。','矩阵渐近的候选证明，可脱离物理部分独立阅读。']
        sections.forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">编号对应配套的 Proof-Register-v20。各篇字母和符号在本篇内使用。文中有定义、反例、依赖标准定理的论证和待审推导。尤其 C11、D14 与 F 篇尚待独立同行审查。脚本只验证有限实例。未假设实际宇宙具有无限可用空间。</p>'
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
          #intro .row2{border-bottom:1px solid #d4e0df;padding:9px 0}
          #intro .row2 a{font-weight:600;font-size:15.5px;text-decoration:none}
          #intro .row2 p{margin:3px 0;color:#445c6b}
          #proof-two-ledgers,#proof-smooth-flow,#proof-branch-stream,#proof-no-advance{line-height:1.65;font-size:14.4px}
          #proof-two-ledgers p,#proof-smooth-flow p,#proof-branch-stream p,#proof-no-advance p{margin:6px 0 7px}
          #proof-branch-stream .katex-display,#proof-no-advance .katex-display{margin:.56em auto}
          #proof-smooth-flow .katex-display{margin:.5em auto}#proof-smooth-flow h2{margin:14px 0 7px}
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
         if(w>max+1){let r=(max-10)/w;m.style.fontSize=(14.4*r)+'px';scales.push(r)}
        }
        return [Math.min(1,...scales),Array.from(document.querySelectorAll('.math')).filter(m=>m.scrollWidth>max+3).length]
        }""")
        print('Proof layout, minimum scale, overflows:',stats)
        assert stats[1]==0 and stats[0]>.51
        for file,title in [('Closed-Future-v20-Proofs','时间、变化与可观测性　 ·　一次启动以后'),('Hilbert-Edge-v20','分析附篇　 ·　有限离散 Hilbert 变换')]:
            if file.startswith('Hilbert'):
                tab.evaluate("""()=>{document.body.replaceChildren(document.querySelector('#proof-hilbert-edge'));document.title='有限离散 Hilbert 变换的范数间隙与写入期限'}""")
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>20　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=(29 if file.startswith("Closed") else 4)
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
