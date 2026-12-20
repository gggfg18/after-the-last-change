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

const once=x=>1-Math.sqrt(x),many=x=>(1-x)/(1+x);
const loss=(k,t)=>t/(2-t)*(1-(1-t)**(2*k));
const cap=(e,m)=>e>=1-1/m?1:(Math.sqrt(1-e)+Math.sqrt((m-1)*e))**2/m;
const exact=n=>n/2,readMin=n=>(n-1)*(2*n+5)/12,readMade=n=>(n*n+n-1)/2;
const fixed=(x,d=2)=>x.toFixed(d).replace(/\.?0+$/,'')||'0';
bind('err',(v,o)=>{
 let e=v/100;label(pct(e,0),o);
 graph("budget",25,[0,5,10,15,20,25],.5,1,[.5,.6,.7,.8,.9,1],[[u=>once(u/100),blue],[u=>many(u/100),gold]],v,
 '整串最多错 '+pct(e,0)+'，只读一次需 '+pct(once(e),2)+'，可反复读需 '+pct(many(e),2)+'。两者相差 '+((many(e)-once(e))*100).toFixed(2)+' 个百分点。','',percent);
});
bind('times',(v,o)=>{
 const t=.1;let k=v+1;label(k+' 次',o);
 discrete('returns',1,15,.06,[0,.02,.04,.06],[[j=>loss(j,t),blue,0]],k,
 '第 '+k+' 次查完，整串出错的概率为 '+pct(loss(k,t),3)+'。一直查下去，极限为 '+pct(t/(2-t),3)+'。',percent);
});
bind('letters',(v,o)=>{
 let m=v+2;label(m+' 封',o);
 graph('mail',100,[0,20,40,60,80,100],0,1,ticks,[[p=>cap(p/100,m),blue],[p=>(1+(m-1)*p/100)/m,gold]],90,
 '每封预算为上层能量的 90%，可读相位时为 '+pct(cap(.9,m),2)+'，只读能量块内的信息为 '+pct((1+(m-1)*.9)/m,2)+'。同一状态猜日期最多 '+pct(2/m,2)+'。','',percent);
});
bind('days',(v,o)=>{
 let n=v+1;label(n+' 格',o);
 graph('archive',100,[0,20,40,60,80,100],0,5200,[0,1250,2500,3750,5000],[[exact,blue],[u=>Math.max(0,readMin(u)),gold],[u=>Math.max(0,readMade(u)),green]],n,
 '初态最低 '+fixed(exact(n))+'。末读后至少 '+fixed(readMin(n))+'，本文的构造实际为 '+fixed(readMade(n))+'。均以一个能级间隔为单位。');
});
bind('box',(v,o)=>{
 let t=v+1;label(t+' 个候选日期',o);
 graph('orbit',100,[0,20,40,60,80,100],0,1,ticks,[[x=>Math.min(1,2/Math.max(1,x)),gold],[x=>1,blue]],t,
 '若要猜 '+t+' 个等先验日期，均匀连续能带例可全对。只有两个能量的系统平均最多答对 '+pct(Math.min(1,2/t),2)+'。','',percent);
});
bind('reads',(v,o)=>{
 let e=v+1;label(e+' 个间隔',o);
 graph('ladder',100,[0,20,40,60,80,100],0,210,[0,50,100,150,200],[[x=>Math.floor(1+2*x),blue],[x=>Math.floor(x)+1,gold]],e,
 '预算为 '+e+' 个间隔，逐封限制平均能量最多 '+(2*e+1)+' 种。禁止任何高于预算的分量最多 '+(e+1)+' 种。');
});
