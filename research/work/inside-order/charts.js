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
bind('heard',(k,o)=>{
 const n=k+1,f=i=>1-.25**i;label('第 '+n+' 声',o)
 discrete('ring',1,6,1,ticks,[[f,blue,-4.5],[i=>.75,gold,4.5]],n,
  '从第一声之前看，最多响 '+n+' 声的概率是 '+pct(f(n),2)+'。已经听到第 '+n+' 声时，它是最后一声的概率仍是 75%。',percent)
})
get("age").min="1"
bind('age',(k,o)=>{
 const p=k/20,f=p=>p<=.5?1:.5/p;label(pct(p,0),o)
 graph('read',1,[.2,.4,.6,.8,1],.5,1,[.5,.6,.7,.8,.9,1],[[f,blue]],p,
  '交出 '+pct(p,0)+' 时，只靠筛选也能答对其中的 '+pct(f(p),2)+'。'+(p<=.5?'只给满分样本，证据仍不足。':'观察到的最优正确率更高，才足以排除这种解释。'),'',percent)
})
bind('gain',(k,o)=>{
 const u=k/20,f=t=>t-.5*t*t;label(pct(u,0),o)
 graph('loss',1,mid,0,.5,[0,.1,.2,.3,.4,.5],[[f,gold]],u,
  '增幅为 '+pct(u,0)+' 时，最大风险的下界是 '+pct(f(u),2)+'。风险计算的是一次读取对准备空间的影响。','',percent)
})
bind('tight',(k,o)=>{
 const u=k/10,f=x=>5*10**(x/2),d=.01*10**(-u),up=f(u)*(1+d)/Math.sqrt(1-d);label('+'+pct(d,3),o)
 graph('price',2,[0,.5,1,1.5,2],0,50,[0,10,20,30,40,50],[[f,gold]],u,
 '至少需要 '+(Math.floor(f(u)*1000+1e-9)/1000).toFixed(3)+' 个时间单位。有一种波形能做到 '+(Math.ceil(1000*up)/1000).toFixed(3)+' 个单位以内。')
})
bind('shift',(k,o)=>{
 const u=k/20;label(pct(u,0),o)
 graph('phase',1,mid,.5,1,[.5,.6,.7,.8,.9,1],[[x=>1,blue],[x=>1-x/2,gold]],u,
 '重合比例为 '+pct(1-u,0)+'。经典标记仍能全部读对。未知量子态的最高纠缠保真度是 '+pct(1-u/2,1)+'。','',percent)
})
const classical=b=>b<=3?b:b%3==1?4*3**((b-4)/3):b%3==2?2*3**((b-2)/3):3**(b/3)
bind('size',(k,o)=>{
 const b=k+1;label('b = '+b,o)
 discrete('memory',1,11,10,[0,2,4,6,8,10],[[n=>n-1,gold,-4.5],[n=>Math.log2(classical(n)),blue,4.5]],b,
 '活动维数为 '+b+' 时，最坏的量子源需要读者能区分 '+(2**(b-1))+' 种记忆状态。相同规模的经典源最多需要 '+classical(b)+' 种。')
})
