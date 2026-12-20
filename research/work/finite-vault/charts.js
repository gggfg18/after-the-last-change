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
const bits=x=>Math.ceil(Math.log2(Math.max(1,x))),Nd=n=>n+n*(n+1)/2;
slider("days",1,1,100,100,(n,o)=>{
 label(n+" 步",o)
 graph('space',100,[0,20,40,60,80,100],0,14,[0,3,6,9,12,14],[[v=>bits(2*Math.round(v)),blue],[v=>bits(Nd(Math.round(v))),gold]],n,
 "只记结束要 "+2*n+" 维，合 "+bits(2*n)+" 个二能级系统。还记步号要 "+Nd(n).toLocaleString('en-US')+" 维，合 "+bits(Nd(n))+" 个。")
})
slider("age",1,1,8,4,(k,o)=>{
 label("第 "+k+" 步",o)
 let n=j=>j+j*(201-j)/2
 discrete("read",1,8,800,[0,200,400,600,800],[[n,blue,0]],k,
 "这台装置用 "+n(k)+" 维。仅有 "+pct(.25**k,4)+" 的停止记录会被截断，"+(k>=4?"满足":"超过")+" 1% 的总误差预算。")
})
slider("rounds",2,1,100,100,(n,o)=>{
 label(n+" 步",o)
 const p=x=>(1-1/10000)**(2*(Math.max(x,1)-1))
 graph("inspect",100,[2,20,40,60,80,100],0,1,ticks,[[p,blue],[x=>0,gold]],n,
 "从第 1 步查到第 "+n+" 步，不改口的概率为 "+pct(p(n),2)+"。漏查第一步，第二步才打开，看见字母的概率为 0%。","",percent)
})
const cumulative=[1];let state=[[1,0],[1,0],[1,0]]
for(let n=1;n<=6;n++){
 let z=state.map(([x,y],i)=>{let t=[0,1,3][i]*2*Math.PI/7;return [x*Math.cos(t)-y*Math.sin(t),x*Math.sin(t)+y*Math.cos(t)]})
 let x=z.reduce((a,b)=>a+b[0]/3,0),y=z.reduce((a,b)=>a+b[1]/3,0)
 state=z.map(a=>[a[0]-x,a[1]-y])
 cumulative.push(state.reduce((a,b)=>a+(b[0]**2+b[1]**2)/3,0))
}
slider("times",1,1,6,2,(k,o)=>{
 label(k+" 次",o)
 discrete('visits',1,6,1,ticks,[[i=>cumulative[i],gold,0]],k,
 "同一台连查 "+k+" 次，全都通过的概率是 "+pct(cumulative[k],2)+"。如果每次用一份独立的新准备，概率是 "+pct((7/9)**k,2)+"。",percent)
})
const eps=h=>{let s=Math.sin(Math.PI*h/2);return s**6/(4-3*s*s)**2}
function curve(id,start,stop,xs,ymin,ymax,ys,f,v,desc,format=String){
 let X=x=>67+520*(x-start)/(stop-start),Y=y=>133-110*(y-ymin)/(ymax-ymin)
 let body=axis(xs,ys,X,Y,start,stop,ymin,ymax,format)+line(67,23,67,133)
 body+=path(seq(300,i=>start+i*(stop-start)).map(x=>[X(x),Y(f(x))]),blue)
 body+=line(X(v),Y(ymin),X(v),Y(ymax),gray,1.2,'3 3')+dot(X(v),Y(f(v)),gold,5.2)
 fig(body,id,desc)
}
slider("width",1,1,10,1,(w,o)=>{
 label(w+"%",o)
 let e=eps(w/100)
 curve('window',1,10,[1,2,4,6,8,10],-13,-5,[-13,-11,-9,-7,-5],x=>Math.log10(eps(x/100)),w,
 "最大错误概率约为 "+(e/10**Math.floor(Math.log10(e))).toFixed(3)+" × 10 的 "+Math.floor(Math.log10(e))+" 次方。窗口为 "+(1-w/100).toFixed(2)+"T 到 "+(1+w/100).toFixed(2)+"T。")
})
slider("cuts",10,5,90,50,(k,o)=>{
 label(k+" 段",o)
 let f=x=>1/(2*x)-Math.sqrt(eps(1/(2*x)))-eps(1/(2*x))/2
 curve('rest',10,90,[10,30,50,70,90],0,.05,[0,.01,.02,.03,.04,.05],f,k,
 "检查窗口前后各留 "+pct(1/(2*k),3)+"。其余部分与任何单一目标的最大迹距离至少为 "+(Math.floor(f(k)*1e8)/1e8).toFixed(8)+"。")
})
