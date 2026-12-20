"""Print ten chapters as one PDF with linked contents."""
from pathlib import Path
from playwright.sync_api import sync_playwright
import subprocess as sp,re
def paper():
    out=Path(__file__).resolve().parents[2]/'outputs'
    names=["spatial-time","spatial-only","pair-compass","correlation-scale","frozen-colors","harmonic-map","quiet-quantum","tube-threshold","zero-diamonds","order-from-pairs"]
    with sync_playwright() as pw:
        b=pw.chromium.launch()
        tab=b.new_page()
        tab.goto((out/'Proof-Register-v39.html').as_uri())
        tab.emulate_media(media='print')
        tab.evaluate("""names=>{
        let sections=names.map(name=>{
            let e=document.getElementById('proof-'+name);typeset(e);
            let d=document.createElement('section');d.id=e.id;d.innerHTML=e.innerHTML;d.querySelector('summary').remove();return d
        })
        document.body.replaceChildren(...sections)
        document.querySelectorAll('a:not([href^="https"])').forEach(a=>a.replaceWith(a.innerText))
        document.title='最后一次变化之后 · 静止的宇宙能靠关联定时吗 · 第三十九版'
        document.querySelectorAll('h2').forEach(h=>h.id=h.textContent.trim().split('　')[0])
        const d=document.createElement('section');d.id='intro'
        d.innerHTML='<p class="cap">时间、变化与可观测性　 /　研究稿 39</p><h1>静止的宇宙能靠关联定时吗</h1><p class="lead">逐个时刻看都一样，只知道两处有没有关联，还能排出先后吗？</p><p>主线读 A、B2、G6、I、J。经典物质如何停住见 E。看多大区域才够，见 F、H。</p><h2>十篇推导</h2>'
        const ids=["HL01–05","HL06–11","HL12–18","HL19–24","HL25–32","HL33–38","HL39–46","HL47–53","HL54–61","HL62–67"]
        const key=["三种物理要求，两条正反结论。","单点、非局部关联、开机条件与时间重标。","连续核、各向同性与参考系的确定。","有限误差、精确最坏界与难以辨认的核。","带引力的经典写入、唯一性与失稳。","同一套定律、同一引力源与不同整幅图。","两场的正态性、引力校验与精确传播。","给定实例、高斯类与一般态的三个门槛。","从关联为零的区域重建空间与日期。","拓扑和误差的代价，回到最强题设。"]
        sections.slice(0,10).forEach((e,i)=>d.innerHTML+='<div class="row2"><a href="#'+e.id+'">'+e.querySelector('h1').innerText+'</a><p>'+ids[i]+'　'+key[i]+'</p></div>')
        d.innerHTML+='<p class="foot">本地研究稿，尚未经过独立同行评审。编号见 Proof-Register-v39。更新范围为 HL01–67，包含定义、反例和限制。所有判据均依赖模型、可用资料与精度。</p>'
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
          section:is(#proof-spatial-time,#proof-spatial-only){font-size:16px;line-height:1.8}
          section:is(#proof-order-from-pairs){font-size:13.9px;line-height:1.565}
          section#proof-order-from-pairs h2{margin:12px 0 6px}
          section:is(#proof-pair-compass,#proof-zero-diamonds,#proof-harmonic-map){font-size:15.05px;line-height:1.72}
          section:is(#proof-correlation-scale,#proof-quiet-quantum){font-size:14.8px;line-height:1.68}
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
        for file,title in [('Hidden-Links-v39-Proofs','最后一次变化之后　 ·　静止的宇宙能靠关联定时吗')]:
            header='<div style="font:10px sans-serif;width:100%;padding:0 18mm;display:flex;justify-content:space-between;color:#285b5f"><span>'+title+'</span><span>39　 /　 研究稿</span></div>'
            footer='<div style="font:10px sans-serif;width:100%;padding:0 18mm;color:#415866;text-align:right"><span class="pageNumber"></span>　/　<span class="totalPages"></span></div>'
            path=out/(file+'.pdf')
            tab.pdf(path=str(path),print_background=True,prefer_css_page_size=True,display_header_footer=True,header_template=header,footer_template=footer,outline=True,tagged=True)
            pg=int(re.search(rb'Pages:\s+(\d+)',sp.check_output(['pdfinfo',str(path)]))[1])
            assert pg>=18
            print(file,pg,'pages')
        b.close()
if __name__=='__main__':paper()
