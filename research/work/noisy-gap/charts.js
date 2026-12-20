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




const X=t=>58+532*t/4,Y=z=>133-107*(z-.5)/.4
bind('budget',(v,o)=>{
 let t=v/4,s=axis([0,1,2,3,4],[.5,.6,.7,.8,.9],X,Y,0,4,.5,.9,z=>pct(z,0))+line(58,26,58,133);
 const b=x=>1-1/(2*Math.min(4,1+Math.floor(x)))
 for(let j=0;j<4;j++)s+=line(X(j),Y(b(j)),X(j+1),Y(b(j)),gold,3)+dot(X(j),Y(b(j)),gold,4);
 s+=line(58,Y(.5)+2,590,Y(.5)+2,blue,2.6,'6 3')+line(X(t),Y(.5),X(t),Y(.9),gray,1,'3 4')+dot(X(t),Y(.5),blue,5)+dot(X(t),Y(b(t)),gold,5);
 label('L / t = '+t,o)
 fig(s,'echo','归来后最多再等 '+t+' 倍短候选。甲的最佳正确率为 50%，乙为 '+pct(b(t),2)+'。只比较 t 和 5t，先固定比例，再取足够长的 t。')
})
const N=160,w=Array.from({length:N},(_,i)=>{let x=(i+.5)/N;return Math.exp(-1/(x*(1-x)))})
const norm=w.reduce((s,a)=>s+a*a,0)*N*Math.PI
const C=Array.from({length:2*N-1},(_,j)=>w.reduce((s,a,i)=>s+a*(w[i+j-N+1]||0),0)/norm)
function sq(s){return C.reduce((a,c,j)=>a+c/(s+(j-N+1)/N),0)**2}
const delta=s=>sq(s)-sq(s+1)
bind('age',(v,o)=>{
 let t=v/4,a=x=>.5+delta(1+x)/4,b=x=>.5+3*delta(1+x)/8;
 label('s / T = '+(1+t),o)
 graph('read',8,[0,1,2,3,4,5,6,7,8],.5,.509,[.5,.503,.506,.509],[[a,blue],[b,gold]],t,'只记第一次答案，最佳为 '+pct(a(t),4)+'。存一个量子比特，最佳为 '+pct(b(t),4)+'。两次都单独看，正反各一半。','',z=>pct(z,1))
})
bind('longer',(v,o)=>{
 const f=x=>6*x,g=x=>4*x
 label('时长 × '+(2**v).toLocaleString('en-US'),o)
 graph('samples',12,[0,2,4,6,8,10,12],0,72,[0,18,36,54,72],[[f,blue],[g,gold]],v,'等待加倍时，蓝线所示的样本尺度乘 64，橙线乘 16。当前两种尺度分别放大到原先的 2 的 '+f(v)+' 次方与 2 的 '+g(v)+' 次方。')
})
function majority(n,p){
 const j=Math.floor((n+1)*p), accum=Array(n+1).fill(1)
 for(let k=j;k>0;k--)accum[k-1]=accum[k]*k/(n-k+1)*(1-p)/p
 for(let k=j;k<n;k++)accum[k+1]=accum[k]*(n-k)/(k+1)*p/(1-p)
 const total=x=>x.reduce((a,v)=>a+v,0)
 return total(accum.slice((n+1)/2))/total(accum)
}
const prob=n=>.5+.5*(majority(n,.55)-majority(n,.495));
const same=.5+(.1+.01+.0001/(1-.00001)+1e-8/(1-1e-10))/Math.PI
const P=Array.from({length:501},(_,i)=>prob(2*i+1))
bind('more',(v,o)=>{
 let n=1+20*v
 label(n+' 只钟',o)
 graph('array',1000,[0,200,400,600,800,1000],.5,.9,[.5,.6,.7,.8,.9],[[x=>P[Math.round(x/2)],blue],[x=>same,gold]],n-1,'独立噪声下，多数票方案达到 '+pct(prob(n),2)+'。共用噪声时，即使任意联合读出也低于 53.51%。','',z=>pct(z,0))
})
bind('late',(v,o)=>{
 let t=5*v,a=x=>.5+.25*(1/Math.hypot(1,x)+1/Math.hypot(1,x+Math.PI))
 label('t = '+t,o)
 graph('spin',200,[0,40,80,120,160,200],.5,1,[.5,.75,1],[[a,blue],[x=>1,gold]],t,'比较 '+t+' 与 '+t+' + π。单读自旋的最优值为 '+pct(a(t),2)+'，再读全部浴的粒子数奇偶性并与自旋合用，理想值为 100%。','',z=>pct(z,0))
})
bind('duration',(v,o)=>{
 let a=x=>.5+.25*(1+Math.exp(-.2*Math.PI))*Math.exp(-.2*x)
 label('t = '+v,o)
 graph('field',40,[0,10,20,30,40],.5,1,[.5,.75,1],[[a,blue],[x=>1,gold]],v,'两候选相差半周期。单钟有噪声时为 '+pct(a(v),3)+'，无噪声时为 100%。蓝线代表只读钟的最佳成绩。','',z=>pct(z,0))
})
