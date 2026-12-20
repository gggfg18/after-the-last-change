'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');





const box=(x,y,w,h,c)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="4" fill="'+c+'"/>'
const cosp=t=>Math.cos(t*2*pi)
show('phase','spin',v=>{
 let t=v/100, a=t*2*pi, y=83-56*Math.sin(a), x=83+56*Math.cos(a), u=203+164*t,p=83-56*cosp(t);
 let graph=dot(83,83,56,gray,'none')+line(19,83,147,83)+line(83,20,83,145)+line(83,83,x,y,teal,3)+line(x,y,x,83,red,1.3,'3,4')+dot(83,83,3)+dot(x,y,5)+dot(x,83,4,red)+label(83,165,'两个场的值')
 graph+=line(203,83,535,83)+line(203,20,203,145)+line(367,20,367,145,gray,1,'4,4')+curve(0,2,f=>203+164*f,f=>83-56*cosp(f),teal)+line(u,18,u,144,red,1.8,'4,2')+dot(u,p,5,red)+label(188,32,'1')+label(185,145,'−1')+label(285,165,'第一圈')+label(449,165,'第二圈')
 return [fix(t)+' 圈',graph,'横向读数约为 '+fix(cosp(t))+'。再过半圈，横向读数将变成相反数。横轴没有画成均匀的时间。']
})
show('angle','cone',v=>{
 let r=v/100, m=Math.min(r,1-r), x=159, y=18+r*132,h=134*m
 let g='<polygon fill="#c5e3d9" points="159,18 226,84 159,150 92,84"/>'+line(25,18,293,18,gray,1,'4,4')+line(x,18,x,150,gray,1,'3,4')
 for(let s of [-1,1])g+=line(x,150,x+s*134,18,teal,2)+line(x,18,x+s*134,150,red,2,'5,4')
 g+=line(x-h,y,x+h,y,dark,4)+dot(x-h,y,4,dark)+dot(x+h,y,4,dark)+label(159,166,'出发处')+label(159,14,'无限晚')+label(323,28,'单向可达',teal,'start')+label(323,80,'可再回信',red,'start')+label(323,132,'两项都满足',dark,'start')
 for(let [i,d,c] of [[0,1-r,teal],[1,r,red],[2,m,dark]])g+=box(323,39+i*52,210,9,'#dbe6e3')+box(323,39+i*52,210*d,9,c)+label(540,29+i*52,fix(d),c,'end')
 return [v+'%',g,'把出发时的剩余光程算作 1。此处往返角半径的上界是 '+fix(m)+'，最多能达到单程总范围的一半。']
})
const vals=[[-9.594031,-7.168643,-2.384743,-.018672,2.335003,7.019268,9.356792],[-9.377631,-7.021173,-2.335821,0,2.335821,7.021173,9.377631],[-9.356792,-7.019268,-2.335003,.018672,2.384743,7.168643,9.594031]];
show('bias','memory',v=>{
 let g=line(45,82,536,82)+line(286,9,286,148),a=vals[v]
 for(let d of [1,-1])g+=line(46,82-28*d,534,82-28*d,red,1.7,'5,4')+label(540,87-28*d,d>0?'＋':'−',red)
 for(let [i,t] of [-.6,-.45,-.15,0,.15,.45,.6].entries()){
 let x=286+t*373,y=82-6*a[i];g+=dot(x,y,4.5,teal)+label(x,165,t===0?'0':fix(t))+label(x,y+(i<2? -11 : i===2?28:i===3?-10:i===4?-24:-11),fix(a[i]),teal)}
 return [fix(.3*(v-1),1),g,'当输入斜率为零，记录约为 '+fix(a[3],4)+'（已放大）。这 7 个样本里，三类记录都落在各自的界限内。']
})
const area=(x,a)=>a===1?Math.log(x):(x**(1-a)-1)/(1-a)
show('power','budget',v=>{
 let a=v/4,n=area(40,a),c=a>1?teal:red
 let g=line(48,140,530,140)+line(48,18,48,140)+label(40,28,fix(n,1),dark,'end')+label(46,163,'1')+label(282,163,'20')+label(525,163,'40')+curve(1,40,x=>48+(x-1)*12.25,x=>140-117*area(x,a)/n,c)+dot(525.75,23,4,c)+label(86,27,'上限 x 增大',dark,'start')+label(86,53,a>1?'积分趋于 '+fix(1/(a-1)):'积分无界',c,'start')
 return ['α = '+fix(a),g,(a>1?'指数超过 1，保证场值收敛。':a===1?'临界值 1 仍允许一直转动。':'指数小于 1，仍允许反例。')+'纵轴按当前曲线调整，只比较是否有界。']
})
show('step','trace',v=>{
 let t=v/120,h=cosp(t),g='',x=42+t*487
 for(let [y,c,txt] of [[43,teal,'信号'],[121,red,'接收']]){
  g+=line(42,y,529,y)+curve(0,1,f=>42+487*f,f=>y-29*cosp(f),c)+dot(x,y-29*h,5,c)+label(5,y+5,txt,c,'start')
 }
 g+=line(x,7,x,156,dark,1,'3,3')+label(66,169,'原位')+label(286,169,'半圈')+label(508,169,'原位')
 let brief=h>=.75?'正值区':h<=-.75?'负值区':'过渡区'
 return [Math.round(t*360)+'°',g,brief+'。在足够晚的正值区和负值区，接收场分别高于 0.5 和低于 −0.5。越往后，每次保持得越久。']
})
show('caseId','pasts',v=>{
 let g=box(20,17,250,139,'#e1eae8')+line(270,16,270,155,gray,1.5,'4,3')+label(145,43,v===1?'过去极接近':'过去完全相同')+label(405,43,v===0?'未来唯一':'未来结果不同')
 g+=line(35,92,270,92,teal,3)+line(270,92,505,v?62:92,teal,3)+dot(505,v?62:92,5)
 if(v)g+=line(270,v===1?99:92,505,129,red,3)+dot(505,129,5,red)+label(370,67,'继续转动',teal)+label(373,153,'最终收敛',red)
 if(v===1)g+=line(35,99,270,99,red,2,'4,3')
 g+=dot(270,92,5,dark)+label(145,138,'已知的时间段')
 return [['同律同初值','同律改初值','同过去改规律'][v],g,['同一完整规律和初值只允许一个正规未来。','初值稍有不同，固定精度的观察可给出同一报告。','过去完全相同，但完整规律已经更换。两条线不表示同一方程的两个解。'][v]]
})
show('keep','meaning',v=>{
 let desc=['有端点、次序和度规','只保留端点与先后','连端点也撤去','已证不可延拓'][v]
 let g=label(285,28,desc,teal)
 if(v<=1){
 g+=line(71,91,500,91,teal,3)+dot(71,91,6)+dot(500,91,6)+label(71,126,'事件甲')+label(500,126,'事件乙')
 if(v===0)for(let j=1;j<10;j++)g+=line(71+42.9*j,83,71+42.9*j,99,teal,2)
 g+=label(285,68,v?'先于':'沿类时路径积分')+label(285,157,v?'没有天然的刻度':'可计算固有时',red)
 }else if(v===2)g+=box(83,55,404,73,'#dfeae6')+label(285,98,'没有一对可供比较的事件',dark)+label(285,158,'间隔未定义',red)
 else g+=line(86,93,286,93,teal,3)+dot(286,93,7,red,bg)+label(185,66,'已有路径')+label(413,99,'无合规延拓',red)+label(285,157,'须另给几何或动力学证明')
 return [(v+1)+' / 4',g,['保留度规和类时段，即使没有一只钟在走，仍能给出几何间隔。','能说谁在前。单靠次序无法规定彼此相隔多少秒。','缺少端点与关系，不能把无定义直接写成零秒。','若的确没有未来延拓，就没有延拓后的实际时段。读数不变本身给不出这个证明。'][v]]
})
