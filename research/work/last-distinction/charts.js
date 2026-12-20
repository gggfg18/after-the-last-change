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

const flip=u=>Math.sin(Math.PI*u/2)**2;
bind('delay',(u,o)=>{
  label(u.toFixed(1)+' 单位',o)
  plot('ask',[0,1,2,3,4],ticks,4,1,[[flip,green]],u,'等待 '+u.toFixed(1)+' 个单位，两次读数不同的概率为 '+pct(flip(u))+'。这条曲线代表一台具体的两态机器。',percent)
})
const sinc=u=>u===0?1:Math.sin(Math.PI*u)/(Math.PI*u);
const answer=(x,n)=>Math.abs(sinc(1+x))**(2*n)
bind('count',(n,o)=>{
 label(n+' 项',o)
 let X=k=>68+526*k/3,Y=p=>16-Math.max(-40,Math.log10(Math.max(p,1e-40)))*2.95;
 let s=[0,-10,-20,-30,-40].map(k=>line(68,Y(10**k),594,Y(10**k))+txt(54,Y(10**k)+5,k===0?'1':'10⁻'+['','¹⁰','²⁰','³⁰','⁴⁰'][-k/10],gray,'end')).join('');
 s+=[0,1,2,3].map(k=>txt(X(k),156,k)).join('')
 let bound=Math.PI**(-2*n)
 s+=path(seq(780,u=>[X(3*u),Y(answer(3*u,n))]),blue)+line(68,Y(bound),594,Y(bound),gold,2,'5 3')
 fig(s,'small','叠加 '+n+' 项，今后任何时刻改口的概率都不超过 '+bound.toExponential(3).replace('e-',' × 10⁻').replace(/⁻(\d+)/,(_,q)=>'⁻'+[...q].map(k=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[+k]).join(''))+'。低于底线的数值压在底线上。')
})
bind('keep',(n,o)=>{
 label(n+' 步',o)
 let s=txt(12,48,'读数',gray,'start',17)+txt(12,120,'整机',gray,'start',17);
 for(let i=0;i<=n;i++){
   const x=95+i*482/n
   s+=txt(x,19,'第'+i+'步',gray,'middle',15)+dot(x,55,i?green:gold,19)+txt(x,61,i?'成':'空','#fff','middle',17)+line(x,77,x,93)
   s+='<rect width="35" height="34" x="'+(x-17.5)+'" y="99" rx="4" fill="'+blue+'"/>'+txt(x,122,i,'white','middle',17)
   if(i>0)s+=line(95+(i-1)*482/n+19,116,x-19,116,grid,2)
 }
 fig(s,'inside','有 '+n+' 次相同的“写好”读数，加上最初的空白，整机至少需要 '+(n+1)+' 个两两正交的状态。')
})
const single=(n,p)=>Math.floor(4*Math.log(4*n)/(1-p))+1;
const num=n=>n.toLocaleString('en-US')
function bars(id,rows,info){
 let s='',max=Math.max(...rows.map(r=>r[1]))
 for(let i=0;i<rows.length;i++){
  let [name,k,c]=rows[i],y=31+51*i,x=150+335*k/max;
  s+=txt(7,y+5,name,gray,'start',17)+line(150,y,485,y,'#dae7e5',19)+line(150,y,x,y,c,19)+txt(x+10,y+6,num(k),c,'start',17)
 }
 fig(s,id,info)
}
bind('dates',(x,o)=>{
 let n=x*1000,k=single(n,.9),l=1+n*9/10
 label(num(n)+' 步',o)
 bars('daily',[['一次 · 足够',k,blue],['复查 · 至少',l,gold],['全对 · 精确',n+1,green]],'任选一天单独查，'+num(k)+' 维已足够。逐日查、全程都对的概率达九成，至少要 '+num(l)+' 维。')
})
const once=d=>(d+Math.hypot(d,Math.PI))/2
const forever=d=>d<=2*Math.PI?Math.PI+d/2+d*d/(12*Math.PI):d+2*Math.PI**2/(3*d)
bind('price',(x,o)=>{
 label(x.toFixed(2)+' π',o)
 plot('energy',[0,1,2,3,4],[0,4,8,12],4,14,[[u=>once(u*Math.PI),blue],[u=>forever(u*Math.PI),gold]],x,'标志价格为 '+x.toFixed(2)+' π。第一步写好只验一次，最低均能 '+once(x*Math.PI).toFixed(5)+'。以后每一步都要准确，最低均能 '+forever(x*Math.PI).toFixed(5)+'。')
})
bind('late',(x,o)=>{
 let a=x/100
 label(pct(a,0),o)
 let X=v=>63+520*v,Y=v=>138-119*v
 let s='<rect x="63" width="260" y="'+Y(.9)+'" height="'+(.9*119)+'" fill="#c0ded5"/><rect x="323" width="260" y="'+Y(a)+'" height="'+(119*a)+'" fill="#e8c9ab"/>'
 s+=axis([0,.5,1],[0,.3,.6,.9],X,Y,0,1,0,1,percent)
 s+=line(63,Y(.9),323,Y(.9),green,3)+line(323,Y(.9),323,Y(a),gray,1.5,'3 3')+line(323,Y(a),583,Y(a),gold,3)
 s+=txt(193,86,'前半程　90%',blue,'middle',18)+txt(453,Math.max(19,Y(a)-8),'后半程　'+pct(a,0),gold,'middle',18)
 fig(s,'area','总步数很大时，所需维数除以步数趋近 '+pct((a+.9)/2)+'。图中两块面积分别计入两个阶段的保证。')
})
