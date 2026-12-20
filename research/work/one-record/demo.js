'use strict';
const slep=@@DATA@@;
const $=id=>document.getElementById(id);
const blue='#125785',red='#b7441f',ink='#203750',grey='#9dafbd',ice='#fcfbf6', gold='#ffda93';
function line(x,y,X,Y,col=grey,w=1,d=''){return '<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+col+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>'}
function text(x,y,t,c=ink,sz=16,anchor='middle'){return '<text x="'+x+'" y="'+y+'" fill="'+c+'" font-size="'+sz+'" text-anchor="'+anchor+'">'+t+'</text>'}
function box(x,y,w,h,fill){return '<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+fill+'" rx="3"/>'}
function path(fn,col,weight=2.6){
 let d='';
 for(let i=0;i<=640;i++){const [x,y]=fn(i/640);d+=(i?'L':'M')+x.toFixed(3)+' '+y.toFixed(3)+' ';}
 return '<path d="'+d+'" fill="none" stroke="'+col+'" stroke-width="'+weight+'" stroke-linejoin="round"/>';
}
function pulse(t,a){let q=a*a*(1-t*t);return ((q<0?Math.cos(Math.sqrt(-q)):Math.cosh(Math.sqrt(q)))/Math.cosh(a))**2}
function frame(s,w=610){
 for(let u of [0,.5,1])s+=line(49,135-104*u,w-26,135-104*u,grey,1,'3 4')+text(37,140-104*u,String(u),ink,15,'end');
 return s;
}
function compare(){
 const N=+$('levels').value,a=2,P=Math.PI*N/a,lambda=1/Math.cos(a/N),den=Math.cosh(N*Math.acosh(lambda));
 const X=t=>49+535*t/P, Y=p=>135-104*p;
 const f=t=>{let x=Math.abs(lambda*Math.cos(t*a/N));return (x<=1?Math.cos(N*Math.acos(x)):Math.cosh(N*Math.acosh(x)))/den;};
 let s=frame(box(X(1),31,X(P-1)-X(1),104,'#dbe9df'));
 s+=path(k=>[X(P*k),Y(f(P*k)**2)],red)+path(k=>[X(P*k),Y(pulse(P*k,a))],blue,1.8);
 s+=text(110,18,'留白概率',ink)+text(305,18,'有限能级',red)+text(469,18,'连续谱',blue);
 s+=text(X(0),157,'0')+text(X(P/2),157,'保证区间以浅绿标出',ink,15)+text(X(P),157,'P');
 $('cheb').innerHTML=s;$('levelsout').textContent=N;
 $('levelnote').textContent='固定 α = 2。红线在 P = '+P.toFixed(2)+'τ 回到空白，在 [τ, P−τ] 内最坏留白率为 '+(100/den**2).toFixed(2)+'%。蓝线没有此次复现。';
}
function curves(){
 const idx=Math.round(10*+$('alpha').value)-10, data=slep[idx],a=(idx+10)/10,err=data[0],X=t=>49+(t+1.2)*545/3.4,Y=p=>135-104*p;
 let s=frame(box(X(0),31,X(1)-X(0),104,'#ffebc9'),620);
 s+=path(k=>[X(k*3.4-1.2),Y(1-pulse(k*3.4-1.2,a))],red,2);
 s+=path(k=>{const u=k*320,j=Math.min(319,Math.floor(u)),r=u-j;return [X(k*3.4-1.2),Y(data[j+1]*(1-r)+data[j+2]*r)];},blue,2.8);
 s+=text(105,18,'写对概率')+text(279,18,'一次空白',red)+text(486,18,'双侧单调',blue);
 for(let u of [-1,0,1,2])s+=text(X(u),157,String(u)+'τ');
 $('window').innerHTML=s;$('aout').textContent=a.toFixed(1);
 const percent=e=>(100*e).toPrecision(4)+'%';
 $('windowtext').textContent='红线从起点算，写完后最坏失败率为 '+percent(1/Math.cosh(a)**2)+'。蓝线还要保证写之前长期空白，最坏误差为 '+percent(err)+'。浅黄为写入时间窗。';
}
let source=1;
function drawHistory(){
 const j=+$('pos').value%12,b=source;let s='';
 const row=(i,title,f)=>{let y=5+i*38,svg=text(108,y+22,title,ink,16,'end');
 for(let k=0;k<12;k++){const val=f(k);let x=120+k*40,is=k===j;
 svg+=box(x,y,36,31,is?gold:val==='·'?ice:i===0?'#c7d8e4':blue)+text(x+18,y+22,val,is||val==='·'||!i?ink:ice,17);}
 return svg;};
 s+=row(0,'内部钟',k=>k);s+=row(1,'来源',k=>b);s+=row(2,'记忆',k=>k>=6?b:'·');s+=row(3,'读者',k=>k>=7?b:'·');
 $('history').innerHTML=s;$('slot').textContent=j;
 $('clocktext').textContent='圆点表示空白。'+(+$('pos').value===12?'回到第 0 格，先前的两个副本都已复位。':j<6?'这一格只保留来源，记忆和读者都还没有值。':j===6?'记忆已写入 '+b+'，读者仍是空白。':'读者已从记忆格复制了 '+b+'。程序到下一圈会回退。');
 document.querySelectorAll('#bit button').forEach((el,i)=>el.setAttribute('aria-pressed',String(i===b)));
}
document.querySelectorAll('#bit button').forEach((b,i)=>b.onclick=()=>{source=i;drawHistory()});
$('levels').oninput=compare;$('alpha').oninput=curves;$('pos').oninput=drawHistory;
compare();curves();drawHistory();
