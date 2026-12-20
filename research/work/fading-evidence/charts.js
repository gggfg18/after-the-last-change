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


const seq=(n,f)=>Array.from({length:n+1},(_,i)=>f(i/n));
const plot=(id,X,Y,mx,my,func,t,info,fx=n=>+n.toPrecision(3),rest='')=>{
 const x=k=>57+535*k/mx,y=k=>139-121*k/my;
 let s=axis(X,Y,x,y,0,mx,0,my,fx)+line(57,18,57,139);
 for(const [f,c] of func)s+=path(seq(390,u=>[x(mx*u),y(f(mx*u))]),c);
 s+=line(x(t),y(0),x(t),y(my),gray,1,'3 4');
 for(const [f,c] of func)s+=dot(x(t),y(f(t)),c,5)
 fig(s+rest,id,info)
}





function graph(id,xmax,xs,min,max,ys,func,v,info,extra='',fx=String){
 const X=u=>58+532*u/xmax,Y=z=>133-107*(z-min)/(max-min)
 let body=axis(xs,ys,X,Y,0,xmax,min,max,fx)+line(58,26,58,133)
 for(let [fn,c] of func)body+=path(seq(200,t=>[X(t*xmax),Y(fn(t*xmax))]),c)
 body+=line(X(v),Y(min),X(v),Y(max),gray,1.2,'3 3')
 for(let [fn,c] of func)body+=dot(X(v),Y(fn(v)),c,5)
 fig(body+extra,id,info)
}





const percent=n=>pct(n,0),ticks=[0,.25,.5,.75,1], mid=[0,.2,.4,.6,.8,1];
function discrete(id,lo,hi,mx,ys,func,v,info,fmt=String){
 const X=n=>60+524*(n-lo)/(hi-lo),Y=z=>133-111*z/mx;
 let body=axis(Array.from({length:hi-lo+1},(_,i)=>i+lo),ys,X,Y,lo,hi,0,mx,fmt)+line(60,22,60,133)
 body+=line(X(v),Y(0),X(v),Y(mx),gray,1.2,'3 3')
 for(let [fn,c,offset] of func){
  for(let i=lo;i<=hi;i++)body+=dot(X(i)+offset,Y(fn(i)),c,i==v?6.2:4.5);
 }
 fig(body,id,info);
}
function slider(key,min,step,max,v,fn){
 const e=get(key);e.min=min;e.max=max;e.step=step;e.value=v;bind(key,fn)
}


const harmonic=(n,p=1)=>{let v=0;for(let i=1;i<=n;i++)v+=1/i**p;return v}
const fold=(n,f)=>{let v=0;for(let i=1;i<=n;i++)v+=f(i);return v}
const count=v=>Math.round(2**v), num=n=>n.toLocaleString("en-US"), hvals=[0,2,4,6,8,10,12,14,16];
function sumGraph(id,arr,xmax,k,ys,info){
 const X=i=>53+(i/xmax)*539,Y=t=>135-116*t/ys.at(-1)
 let s=axis(hvals.filter(x=>x<=xmax),ys,X,Y,0,xmax,0,ys.at(-1))
 s+=line(53,19,53,135)+line(X(k),19,X(k),135,gray,1,'4 3')
 for(const [f,c] of arr){
  const pts=Array.from({length:xmax+1},(_,i)=>[X(i),Y(f(count(i)))])
  s+=path(pts,c)
  for(let i=0;i<=xmax;i++)s+=dot(...pts[i],c,i===k?5.7:2.6)
 }
 fig(s,id,info)
}
bind('power',(k,o)=>{
 let n=count(k);label(num(n)+' 题',o)
 sumGraph('seeds',[[n=>harmonic(n,2),blue],[n=>harmonic(n),gold]],16,k,[0,3,6,9,12],
 '到第 '+num(n)+' 题，蓝线的平方和为 '+harmonic(n,2).toFixed(4)+'，橙线为 '+harmonic(n).toFixed(4)+'。蓝线有有限上限，橙线会继续增长。')
})
const accum=n=>Math.exp(-.5*fold(n,i=>Math.log1p(1/(i*i))));
bind('length',(k,o)=>{
 let n=count(k);label(num(n)+' 步',o)
 sumGraph('phase',[[accum,blue],[n=>2**(-n/2),gold]],12,k,[0,.2,.4,.6,.8,1],
 '隔到第 '+num(n)+' 步再问第一题，变角方案正确率为 '+pct((1+accum(n))/2,3)+'，固定角方案为 '+pct(.5+.5*2**(-n/2),3)+'。数值保留三位小数。')
})
const latch=n=>n===1?1:(1-1/n)**(n-1)/n
const quanta=n=>{let p=1/n,th=1/Math.sqrt(n),z=(1-p)*Math.cos(th);return p*Math.sin(th)*z**(n-1)/(1-z)};
bind('target',(k,o)=>{
 let n=count(k);label(num(n)+' 题',o)
 sumGraph('four',[[x=>latch(x)*Math.sqrt(x),blue],[x=>quanta(x)*Math.sqrt(x),gold]],14,k,[0,.25,.5,.75,1],
 '第 '+num(n)+' 题的永久优势，三态例为 '+pct(latch(n),4)+'，四维例为 '+pct(quanta(n),4)+'。图上乘了题数的平方根，下方给的是实际优势。')
})
const charge=n=>harmonic(n+1)-1
const infoCost=r=>((1+r)*Math.log1p(r)+(1-r)*Math.log1p(-r))/2
const workCost=n=>fold(n,i=>infoCost(1/(1+i)))
bind('pages',(k,o)=>{
 let n=count(k);label(num(n)+' 格',o)
 sumGraph('tape',[[charge,gold],[workCost,blue]],16,k,[0,3,6,9,12],
 '写 '+num(n)+' 格，按平均功计至少 '+workCost(n).toFixed(4)+' kBT。若不再供功，任何固定维数的工作体至少需要 '+Math.ceil(charge(n)+1)+' 维。两项适用不同条件。')
})
bind('spread',(k,o)=>{
 let n=count(k);label(num(n)+' 轮',o)
 sumGraph('light',[[n=>harmonic(n,1.5),blue],[n=>harmonic(n),gold]],16,k,[0,3,6,9,12],
 '到第 '+num(n)+' 轮，费用比较级数为 '+harmonic(n,1.5).toFixed(4)+'，信息比较级数为 '+harmonic(n).toFixed(4)+'。图示增长率，不把两条线直接换算成焦耳或比特。')
})
bind('era',(k,o)=>{
 let t=k+1;label('t = '+t,o)
 graph('sky',20,[0,4,8,12,16,20],0,20,[0,5,10,15,20],[[s=>1,blue],[s=>s,gold]],t,
 '在 t = '+t+'，指数膨胀的视界半径为 1，平方膨胀的为 '+t+'。这里光速取 1，两个模型采用同一套时间和长度单位。')
})
