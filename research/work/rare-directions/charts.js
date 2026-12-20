'use strict';

const get=id=>document.getElementById(id), blue='#155475',gold='#a92f16',green='#017563',gray='#445b67',grid='#bdd0d5';
function line(x,y,a,b,c=grid,w=1,d=''){return '<line x1="'+x+'" y1="'+y+'" x2="'+a+'" y2="'+b+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';}
function dot(x,y,c,r=4){return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="#fffefa" stroke-width="1.7" fill="'+c+'"/>';}
function txt(x,y,label,c=gray,a='middle',fs=15){return '<text x="'+x+'" y="'+y+'" text-anchor="'+a+'" font-size="'+fs+'" font-weight="500" fill="'+c+'">'+label+'</text>';}
function path(arr,c){return '<polyline points="'+arr.map(a=>a.join(',')).join(' ')+'" stroke="'+c+'" stroke-width="2.8" fill="none" stroke-linejoin="round"/>';}
function axis(xs,ys,x,y,min,max,lo,hi,format=String){
 let s='';
 ys.forEach(k=>s+=line(x(min),y(k),x(max),y(k))+txt(x(min)-12,y(k)+5,format(k),gray,'end'));
 xs.forEach(t=>s+=txt(x(t),y(lo)+21,t));
 return s;
}


function pct(p,d=1){return (p*100).toFixed(d)+'%'}


function bind(key,fn){
 const ctrl=get(key);function display(){fn(+ctrl.value,get(key+'out'))}
 ctrl.oninput=display;display()
}

const pow=z=>'10 的 '+z.toFixed(2)+' 次方';
function label(s,o){o.textContent=s}
function fig(s,id,info){get(id).innerHTML=s;get(id+'info').textContent=info}
bind('rule',(v,o)=>{
 let s=txt(18,23,'同一段示意录像，前 100 步均向右',blue,'start',17)
 for(let i=0;i<15;i++){
   let x=32+i*39, col=i<10?green:(v?'#97b3b2':gold), d=i<10||i==11||i==14?1:-1;
   s+=line(x-13*d,66,x+13*d,66,col,4)+line(x+5*d,59,x+13*d,66,col,4)+line(x+5*d,73,x+13*d,66,col,4)
 }
 s+=line(402,36,402,94,gray,1.8,'4 3')+txt(207,107,'最初 100 步（压缩表示）',green,'middle',17)+txt(502,107,'后续步骤',v?gray:gold,'middle',17)
 s+=txt(310,153,v?'第二张通过　只记前一百步':'第一张未通过　后面退过步',v?green:gold,'middle',22)
 label(v?'按前一百步':'按全部步骤',o);fig(s,'cards',v?'只给前一百步打分。灰色部分仍在发生，不影响这张实验单的分数。':'在规定的截止时刻，把所有步数纳入。只要曾经后退过，这张实验单就不通过。')
})
const p0=.9999,base=Math.log10(1940),logpi=i=>i?(-4-Math.log10(1940/1939)+(i-100)*base):Math.log10(p0);
bind('cell',(i,o)=>{
 const x=k=>85+4.92*k,y=v=>22-.36*v;
 let s=axis([0,20,40,60,80,100],[0,-100,-200,-300],x,y,0,100,-333,0)
 s+=path(Array.from({length:101},(_,k)=>[x(k),y(logpi(k))]),blue)+dot(x(i),y(logpi(i)),gold,7)
 s+=txt(292,52,'log₁₀（格子概率）',gray,'middle',17)
 label('第 '+i+' 格',o)
 fig(s,'chain','第 '+i+' 格占据概率'+(i?'约为 '+pow(logpi(i)):'为 99.99%')+'。'+(i===0?'从这里离开时只能往右。':i===100?'到了这里就必须后退。':'下一跳往右的概率约为 99.948%。'))
})
bind('ratio',(i,o)=>{
 let R=10**i,L=Math.log(R),P=(Math.exp(-L/R)-1/R)/(1-1/R)
 let s=dot(110,70,blue,32)+dot(506,70,green,32)
 s+=txt(110,77,'1', 'white','middle',19)+txt(506,77,'R','white','middle',19)
 for(let d of [-1,1]){
   let x=d===1?449:168,y=d===1?56:84
   s+=line(168,y,449,y,gray,2.6)+line(x-10*d,y-6,x,y,gray,2.6)+line(x-10*d,y+6,x,y,gray,2.6)
 }
 s+=txt(308,37,'左到右　速率 1',blue,'middle',18)+txt(308,118,'右到左　速率 1/R',green,'middle',18)
 s+=txt(109,138,'低占据',blue,'middle',16)+txt(509,138,'高占据',green,'middle',16)
 label('R = '+R.toLocaleString('en-US'),o);fig(s,'merge','占据概率相差 '+R.toLocaleString('en-US')+' 倍。左端出发，在此窗口只向右走一次的概率约为 '+pct(P,3)+'。正反两向的总体流量相等。')
})
bind('stage',(j,o)=>{
 let s=''
 for(let k=0;k<=6;k++){
   let x=57+84*k,c=k===j?gold:k===j-1?green:blue
   s+=line(x,118,x,118-(k+1)*13,c,34)+txt(x,142,['0','1','2'][k%3],c,'middle',17)
   s+=txt(x,110-(k+1)*13,'10'+'⁰¹²³⁴⁵⁶'[k],c,'middle',16)
 }
 s+=txt(14,19,'相对占据量　·　对数刻度',gray,'start',16)
 label('第 '+j+' 次',o);fig(s,'steps','绿色是当前点，橙色是接收点。第 '+j+' 次从相位 '+(j-1)%3+' 走到相位 '+j%3+'。横轴下方标的是相位，柱顶是相对第一批的倍数。')
})
function arrow(x,y,a,b,c){
 let t=Math.atan2(b-y,a-x),u=a-37*Math.cos(t),v=b-37*Math.sin(t),s=line(x+37*Math.cos(t),y+37*Math.sin(t),u,v,c,3);
 for(let z of [-.56,.56])s+=line(u-12*Math.cos(t+z),v-12*Math.sin(t+z),u,v,c,3)
 return s
}
bind('direction',(d,o)=>{
 let u=[[240,87],[459,39],[459,137]],s=arrow(66,80,240,80,gray)+arrow(240,95,66,95,gray)
 s+=dot(66,87,gray,29)+txt(66,94,'U','white','middle',20)+txt(67,146,'等待 · 0',gray,'middle',16)
 for(let i=0;i<3;i++){
  let [x,y]=u[i];s+=dot(x,y,i===0?blue:green,29)+txt(x,y+7,'W'+'₀₁₂'[i],'white','middle',19)
  s+=arrow(x,y,...u[(i+1+d)%3],d?gold:blue)
 }
 s+=txt(241,146,'工作 · 0',blue,'middle',16)+txt(546,45,'相位 1',green,'middle',16)+txt(546,143,'相位 2',green,'middle',16)
 label(d?'逆向':'顺向',o);fig(s,'machine','图中箭头标出本轮希望新批次行走的方向。实际每扇打开的门都允许双向通过，正向评分始终固定为 0 → 1 → 2 → 0。')
})
function curve(id,fn,a,b,X,Y,u,caption){
 let x=k=>74+(k-a)*494/(b-a),y=z=>124-102*z/Y.at(-1)
 return axis(X,Y,x,y,a,b,0,Y.at(-1))+path(Array.from({length:301},(_,i)=>{let v=a+i*(b-a)/300;return [x(v),y(fn(v))]}),blue)+dot(x(u),y(fn(u)),gold,6)+txt(101,29,caption,gray,'start',16)
}
const J=r=>{let v=2*r/100-1;return v*Math.log((1+v)/(1-v))}
bind('right',(r,o)=>{
 label(r+'%',o);fig(curve('rate',J,50,99,[50,60,70,80,90,99],[0,1,2,3,4,5],r,'每步对数成本　J'),'rate','横轴为目标正向比例（%）。'+r+'% 对应的指数为 '+J(r).toFixed(5)+'。在渐近主项上，每多一步，所需活动量约乘 '+Math.exp(J(r)).toFixed(2)+'。')
})
function price(n,p=.95){
 let K=-Math.log(p),z=n/K
 return (Math.log(p)+(n-1)*Math.log(z)+(z-1)*(n*Math.log1p(1/z)-K))/Math.LN10;
}
bind('size',(n,o)=>{
 label(n+' 步',o);fig(curve('cost',price,2,100,[2,20,40,60,80,100],[0,100,200,300,350],n,'下界的常用对数'),'cost','横轴为要求的步数。'+n+' 步时，下界约为 '+pow(price(n))+' 次期望计数。按第 n 次停止评分，运行到截止时刻的全部计数都算成本。')
});
bind('errors',(m,o)=>{
 const k=100-2*m;
 let s=txt(13,22,'最低净分 '+k,gray,'start',18);
 for(let j=0;j<2;j++){
   let d=k+1-j,y=52+74*j,c=j?gold:green;
   s+=txt(13,y,j?'直接看见本次通道':'只凭跳后状态',c,'start',18);
   s+=txt(600,y,d+' 个状态',c,'end',19);
   for(let i=0;i<101;i++)s+=line(16+5.8*i,y+11,16+5.8*i,y+33,i<d?c:grid,4.1)
 }
 label(m+' 步',o);fig(s,'capacity','要求一百步里至少 '+(100-m)+' 步向前。只凭当前状态最少需 '+(k+1)+' 个，能直接读到本次通道最少需 '+k+' 个。每一小格代表一个物理状态。')
});
