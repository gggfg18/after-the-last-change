'use strict';

const get=id=>document.getElementById(id), blue='#125575',gold='#b34325',green='#017563',gray='#445b67',grid='#bdd0d5';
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
function mark(){
 let s='',i=+get('selected').value;
 for(let [y,c] of [[45,blue],[113,green]]){
  s+=line(147,y,589,y,c,1.8)+line(578,y-6,589,y,c,2)+line(578,y+6,589,y,c,2);
  for(let j=1;j<=5;j++){
    let x=86+89*j,b=j==i&&y==113;
    if(b)s+=txt(x,y-18,'现在',gold,'middle',16);
    s+=dot(x,y,b?gold:c,b?10:6)+txt(x,y+28,j,c)
  }
 }
 s+=txt(10,50,'事件次序',blue,'start',17)+txt(10,118,'另加标记',green,'start',17);
 get('mark').innerHTML=s;get('markout').textContent='第 '+i+' 个事件';
 get('markinfo').textContent='第 '+i+' 个事件被标记。所有事件的次序和间距都没变。这里的标记由读者控制，图外已经有了另一种变化。';
}
function hex(i){
 const p=(j,rev=false,d=86)=>{let angle=j*2*Math.PI/3-Math.PI/2+(rev?Math.PI:0);return [150+d*Math.cos(angle),122+d*Math.sin(angle)]};
 let s='<circle cx="150" cy="122" r="86" fill="#fffdf5" stroke="#9dbbc2" stroke-width="1.4"/>';
 for(let j=0;j<3;j++)for(let b=0;b<3;b++){
   let [x,y]=p(j),[u,v]=p(b,true),show=j==i||i==3;
   if(j==b){if(show)s+=line(x,y,u,v,gold,1.65,'4 5');}
   else{
     s+=line(x,y,u,v,show?green:grid,show?3:1.5);
     if(show){let m=(x+u)/2,n=(y+v)/2,ax=(x-u)/86,ay=(y-v)/86;
     s+=path([[m+5*ax-5*ay,n+5*ay+5*ax],[m-4*ax,n-4*ay],[m+5*ax+5*ay,n+5*ay-5*ax]],green)}
   }
 }
 for(let j=0;j<3;j++)for(let b of [false,true]){
   let [x,y]=p(j,b),[u,v]=p(j,b,111),color=b?blue:gold;
   s+=dot(x,y,color,j==i&&!b?10:7)+txt(u,v+6,(b?'B':'A')+'₁₂₃'[j],color,'middle',17);
 }
 s+=line(297,22,297,220,grid)+txt(330,41,'两次发生　相隔 1.2',gray,'start',17);
 s+=line(331,75,380,75,green,3)+txt(396,81,'距离 1',green,'start',17)+txt(330,111,'能有因果联系',green,'start',18);
 s+=line(331,153,380,153,gold,2,'4 5')+txt(396,159,'距离 2',gold,'start',17)+txt(330,189,'光也来不及赶到',gold,'start',18);
 get('hex').innerHTML=s;let ids='₁₂₃';
 get('hexinfo').textContent=i==3?'六条实线代表必须尊重的先后。三条虚线各是一道待判的题。':'A'+ids[i]+' 可以影响 B'+ids[(i+1)%3]+' 和 B'+ids[(i+2)%3]+'。它和 B'+ids[i]+' 之间无法互相传递因果信号。';
 for(let el of document.querySelectorAll('[data-edge]'))el.setAttribute('aria-pressed',String(+el.dataset.edge==i))
}
function frame(){
 let u=+get('speed').value/100,g=1/Math.sqrt(1-u*u),t=(1.2-2*u)*g,q=(1.2-.5*u)*g;
 let x=a=>260+30*a,s=line(x(0),12,x(0),137,gray,1.3,'4 3')+txt(260,154,'红点时刻 0');
 for(let [idx,v,name] of [[0,t,'同号'],[1,q,'邻近']]){
   let y=38+idx*67;
   s+=txt(15,y+6,name,gray,'start',17)+line(173,y,575,y)+line(260,y,x(v),y,blue,3);
   s+=dot(260,y,gold,8)+dot(x(v),y,blue,Math.abs(v)<.15?4:7);
   s+=txt(x(v),y-15,v.toFixed(2),blue,'middle',16);
 }
 get('frame').innerHTML=s;get('speedout').textContent=pct(u,0);
 get('speedinfo').textContent='同号的两点'+(u==.6?'同时发生':u>.6?'中蓝点更早':'中红点更早')+'，时间差为 '+t.toFixed(3)+'。邻近的红点仍先发生，时间差为 '+q.toFixed(3)+'。'
}
function cones(){
 let n=+get('gap').value,d=n*9,a=97,b=97-d,x=300;
 let tri=(t,c)=>'<polygon points="300,'+t+' '+(300-175+t)+',175 '+(300+175-t)+',175" fill="'+c+'"/>';
 get('cones').innerHTML=tri(b,'#bddbd1')+tri(a,'#92bcd4')+line(300,5,300,175,gray,1.6)+line(110,175,491,175,gray)+dot(x,b,green,6)+dot(x,a,blue,6)+txt(319,b+6,'q',green,'start',18)+txt(319,a+6,'p',blue,'start',18)+txt(10,118,'q 新增的过去',green,'start',17)+txt(300,157,'p 的过去',blue,'middle',15)+line(120,113,300-(115-b)+5,115,green)+line(535,154,535,36,gray,2)+line(530,44,535,36,gray,2)+line(540,44,535,36,gray,2)+txt(552,100,'未来',gray,'start',16)+txt(300,196,'空间方向');
 get('gapout').textContent=n;get('coneinfo').textContent='沿同一条路径，q 比 p 晚 '+n+' 个单位。下方只画出因果过去的一部分。两块阴影可以同时画在一张静止的图上。'
}
function plot(svg,fn,last,h,cap,n,hues,xs,ys){
 let x=v=>57+516*v/last,y=v=>h-31-(h-51)*v/cap;
 let s=axis(xs,ys,x,y,0,last,0,cap)+path(Array.from({length:501},(_,i)=>[x(i*last/500),y(fn(i*last/500))]),hues);
 s+=line(x(n),y(0),x(n),y(fn(n)),gray,1.3,'4 4')+dot(x(n),y(fn(n)),gold,6.5);
 get(svg).innerHTML=s;
}
const beta=u=>u/(1+Math.sqrt(1-u*u));
function bias(){
 let u=+get('velocity').value/100;
 plot('bias',beta,1,158,1,u,blue,[0,.2,.4,.6,.8,1],[0,.5,1]);
 get('velout').textContent=pct(u,0);get('biasinfo').textContent='当速度为光速的 '+pct(u,0)+'，最坏方向上的总变差至少为 '+beta(u).toFixed(4)+'。横轴为速度占比，纵轴为总变差下界。';
}
function sample(){
 let n=+get('people').value,p=x=>(17/18)**x;
 plot('sample',p,100,149,1,n,green,[0,20,40,60,80,100],[0,.5,1]);
 get('peopleout').textContent=n;get('sampleinfo').textContent='抽取 '+n+' 人，没人给出反向排序的概率为 '+pct(p(n),2)+'。横轴为人数，纵轴为漏掉反向排序的概率。';
}
function response(){
 let n=+get('when').value/10,p=x=>1/(2-Math.exp(-x));
 plot('response',p,6,150,1,n,blue,[0,1,2,3,4,5,6],[0,.5,1]);
 get('whenout').textContent=n.toFixed(1);get('responseinfo').textContent='t = '+n.toFixed(1)+' 时，面积比 D = '+p(n).toFixed(5)+'。这个比值有变化，即使原来的背景曲率处处为零。';
}
function memory(){
 let r=+get('reset').value/100,q=+get('noise').value/100,a=q+(1-2*q)*(1-r),b=1-q,s='';
 for(let [k,p,c,n] of [[0,a,blue,'先 A 后 B'],[1,b,green,'先 B 后 A']]){
  let y=31+k*52,x=130+390*p;
  s+=txt(10,y+6,n,c,'start',16)+line(130,y,520,y,grid,9)+line(130,y,x,y,c,9)+dot(x,y,c,6)+txt(548,y+6,pct(p,1),c,'start',16);
 }
 for(let j=0;j<5;j++)s+=txt(130+j*97.5,128,pct(j/4,0))
 get('memory').innerHTML=s;get('resetout').textContent=pct(r,0);get('noiseout').textContent=pct(q,0);
 get('meminfo').textContent='最终读数的总变差为 '+(b-a).toFixed(2)+'。只看这一次读数，猜中写入顺序的最高成功率为 '+pct(.5*(1+b-a),1)+'。';
}
for(let [id,fn] of [['selected',mark],['speed',frame],['gap',cones],['velocity',bias],['people',sample],['when',response],['reset',memory],['noise',memory]]){get(id).addEventListener('input',fn);fn()}
for(let el of document.querySelectorAll('[data-edge]'))el.addEventListener('click',()=>hex(+el.dataset.edge));hex(0);

