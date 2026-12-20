"""Print the seven local chapters as a navigable PDF, plus the last record argument."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=['paired-energy','joint-window','exact-edge','critical-front','charged-record','recheck-cost','repeat-test']
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v21.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 最后一条记录 · 第二十一版研究稿'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 21</p><h1>变化的可能性会消失吗？</h1><p class="lead">把同一个问题问两遍。立刻重问肯定答得一样，等一会儿呢？</p><p>核心证明在 G1–G5，G8–G9 给出只允许一次提问时的反例。若关心最后一条记录能保留多久，可先读 E2 和 F2。G12 回到原问题，G13–G20 检查有限的选时能力。</p><h2>七篇证明</h2>'
        const ids=['A01–12','A13–26','A27–39','A40–53','A54–66','A67–79','A80–99']
        const key=['两名读者各自查阅同一消息，最低能量怎样计算。','什么样的期限表能让单次保证延伸到多次核对。','在近邻单头模型里计算精确开放时间的第二项。','临界速度下，反复查看的代价为何严格上升。','从确定空白到确定写好，整机状态如何变化。','逐日复核与任意抽查，所需维数的差距。','从原样复查出发，判断是否可能首次失去一切等待效果。']
        sections.forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">编号对应配套的 Proof-Register-v21。各篇字母和符号在本篇内使用。文中有定义、反例、依赖标准定理的论证和待审推导。C 篇和 D 篇尤其需要外部独立复核。脚本检验有限实例。全文不假定实际宇宙必有最后一次变化。</p>'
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
          #proof-paired-energy,#proof-joint-window,#proof-critical-front,#proof-charged-record{line-height:1.65;font-size:14.4px}
          #proof-paired-energy p,#proof-joint-window p,#proof-critical-front p,#proof-charged-record p{margin:6px 0 7px}
          #proof-critical-front .katex-display,#proof-charged-record .katex-display{margin:.56em auto}
          #proof-joint-window .katex-display{margin:.5em auto}#proof-joint-window h2{margin:14px 0 7px}
          #proof-paired-energy,#proof-joint-window,#proof-critical-front{line-height:1.59;font-size:14.2px}
          #proof-paired-energy .katex-display,#proof-critical-front .katex-display{margin:.48em auto}
          #proof-paired-energy h2,#proof-critical-front h2{margin:15px 0 6px}
          #proof-repeat-test h2[id='G12'],#proof-repeat-test h2[id='G13']{break-before:page}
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
        tab.evaluate("window.finalPart=document.getElementById(\'proof-repeat-test\')")
        for file,title in [('Last-Distinction-v21-Proofs','时间、变化与可观测性　 ·　最后一条记录'),('Flag-Cost-v21','最后一条记录　 ·　能量与空间'),('Can-Change-End-v21','时间与变化　 ·　复查和等待')]:
            if file.startswith('Flag'):
                tab.evaluate("""()=>{document.body.replaceChildren(document.querySelector('#proof-charged-record'),document.querySelector('#proof-recheck-cost'));document.title='一条记录能保存多久 · E 与 F'}""")
            if file.startswith('Can'):
                tab.evaluate("()=>{document.body.replaceChildren(window.finalPart);document.title='变化的可能性会消失吗 · G 篇'}")
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>21　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=(29 if file.startswith("Last") else 4)
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
