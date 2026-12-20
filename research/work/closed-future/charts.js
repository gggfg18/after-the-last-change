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



const sigma=t=>Math.log1p(t/10), tn=n=>10*Math.expm1(n);
bind('rounds',(k,o)=>{
 let t=tn(k),w=sigma(t+1)-sigma(t);label(k+' 圈',o)
 discrete('motion',0,10,.1,[0,.025,.05,.075,.1],[[j=>sigma(tn(j)+1)-j,blue,0]],k,'完成第 '+k+' 圈时，累计耗时约 '+t.toLocaleString('zh-CN',{maximumFractionDigits:2})+'。接下来一个时间单位只走 '+w.toFixed(7)+' 圈。',a=>a.toFixed(3))
});
bind('bits',(n,o)=>{
 label(n+' 位',o)
 let a=2**(-n);
 discrete('pair',1,12,1,ticks,[[j=>2**(-j),gold,-1],[j=>1,blue,1]],n,'检查 '+n+' 位时，两人一直填零只得 '+pct(a,3)+'。拿到相同、公平的记录可得 100%。',percent)
});
const cant=.7825880170202916;
bind('mix',(p,o)=>{
 label(p+'%',o)
 let f=q=>1-(1-cant)*q/100;
 plot('spectra',[0,20,40,60,80,100],ticks,100,1,[[x=>1,green],[f,blue],[x=>1-x/100,gold]],p,'择时读取 100%　｜　所有晚期单次 '+pct(f(p),2)+'　｜　保真重读 '+pct(1-p/100),percent)
});
const risk=v=>2*(Math.asin(v)-v*Math.sqrt(Math.max(0,1-v*v)))/Math.PI;
bind('speed',(k,o)=>{
 let v=k/100;label(v.toFixed(2)+' 格',o);
 plot('front',[0,.2,.4,.6,.8,1],ticks,1,1,[[risk,blue]],v,'每单位开放 '+v.toFixed(2)+' 格，充分推迟首次开放后，最坏误差的下确界是 '+pct(risk(v),3)+'。',percent)
});
const spin=d=>[1,.5,0,.5][d%4];
bind('step',(k,o)=>{
 label('隔 '+k+' 步',o)
 discrete('read',1,12,1,ticks,[[spin,blue,-3],[()=>.5,gold,3]],k,'间隔 '+k+' 步，两次读数相同的概率，跳过中间检查为 '+pct(spin(k),0)+'，逐步都读为 50%。',percent)
});
const gap=[Math.PI,Math.PI-1,Math.PI-1.5,1.3388170159,1.1346602238,.987135237,.8752478937,.7872992868,.7162381492,.6575534915];
bind('lag',(k,o)=>{
 label('宽限 '+k+' 步',o)
 discrete('cost',0,9,3.3,[0,1,2,3],[[n=>gap[n],blue,0]],k,'宽限 '+k+' 步，最低无量纲均能为 '+gap[k].toFixed(5)+'，比没有宽限时低 '+pct(1-gap[k]/Math.PI,2)+'。')
});
