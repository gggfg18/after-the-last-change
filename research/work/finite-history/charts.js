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

bind('day',(n,o)=>{
 label('第 '+n+' 天',o)
 let s='';
 for(let j=0;j<2;j++){
  let y=42+76*j,day=n+j*2;
  s+=txt(6,y+5,'第 '+day+' 天',blue,'start',17)
  for(let i=1;i<=day;i++){
   let X=584-(day-i)*36;
   if(i>1)s+=line(X-36,y,X,y,grid,2)
   s+=dot(X,y,i%2?'#de8826':'#203945',13)+txt(X,y+5,i,i%2?'#142c33':'white','middle',14)
  }
  s+='<circle cx="584" cy="'+y+'" r="19" stroke="'+green+'" stroke-width="2.2" fill="none"/>'
 }
 fig(s+txt(588,157,'今天',green),'lamp','亮为金色，灭为深蓝。两种今天都'+(n%2?'亮着':'灭着')+'，两个昨天也一样。图上的编号由我们添加，灯里没有这张表。')
})
bind('states',(d,o)=>{
 label(d+' 种',o)
 let s='';
 for(let t=1;t<=8;t++)s+=txt(97+66*(t-1),18,'第 '+t+' 天')
 for(let i=0;i<d;i++){
  let y=27+23*i;s+=txt(56,y+15,'状态 '+(i+1),gray,'end',14);
  for(let j=0;j<8;j++){
   let k=(j-i+8)%8, p=[.5,.3,.2][k]||0;
   s+='<rect x="'+(68+j*66)+'" y="'+y+'" width="59" height="20" rx="2" fill="'+(p===.5?blue:p===.3?'#7abbb5':p===.2?'#bbdcd7':'#f9fcfb')+'"/>'
   if(p)s+=txt(97+j*66,y+15,p.toFixed(1),p===.5?'white':'#142c33','middle',14)
  }
 }
 fig(s,'budget','这张读数表的每行加起来都是 1，全部加起来是 '+d+'。即便每一天都能选最有利的一行，八列最大值之和也只有 '+(.5*d+.5).toFixed(1)+'。')
})
function fib(n){let a=0,b=1;while(n-->0)[a,b]=[b,a+b];return a}
bind('steps',(n,o)=>{
 label(n+' 天',o)
 let single=x=>.75,multi=x=>fib(x+2)/2**x,X=x=>62+(x-2)*29,Y=p=>136-p*114,s=axis([2,5,10,15,20],[0,.25,.5,.75,1],X,Y,2,20,0,1,v=>pct(v,0))
 s+=line(X(n),Y(0),X(n),Y(1),gray,1.3,'3 3')
 for(let [f,c] of [[single,blue],[multi,gold]]){
  let points=Array.from({length:19},(_,i)=>[X(i+2),Y(f(i+2))])
  s+=path(points,c)+dot(X(n),Y(f(n)),c,5)
 }
 fig(s,'suffix','第 '+n+' 天单独抽查为 75%。从第二天起每次都过关的概率为 '+fib(n+2)+' / '+2**n+'，约 '+pct(multi(n),2)+'。')
})
// E3: exp(lambda) cancels. Expand the positive series, integrating powers of u exactly.
function chance(m){
 let l=9.995441133814,t=1,S=0;
 for(let i=0;i<=70;i++){S+=t/(i+m);t*=l/(i+1)}
 return S*l/Math.expm1(l)
}
const sizes=Array.from({length:28},(_,i)=>Math.round(2*500**(i/27)))
bind('power',(v,o)=>{
 let m=sizes[v];label(m+' 天',o)
 const X=x=>64+518*Math.log(x/2)/Math.log(500),Y=p=>135-p*116
 let s=axis([2,5,10,30,100,300,1000],[0,.25,.5,.75,1],X,Y,2,1000,0,1,v=>pct(v,0))
 s+=path(seq(320,t=>{let k=Math.round(2*500**t);return [X(k),Y(chance(k))]}),blue)
 s+=line(X(m),Y(0),X(m),Y(1),gray,1,'4 4')+dot(X(m),Y(chance(m)),gold,6)
 fig(s,'list','横轴按对数排列。从 '+m+' 天中找出今天，最优正确率为 '+pct(chance(m),2)+'。同一份记录对任意两天都有 90% 的正确率。')
})
bind('gap',(v,o)=>{
 label(v+' 天',o)
 let s='',miss=0
 for(let [j,n] of [5,7,11].entries()){
  const X=105+205*j,r=48;
  s+='<circle cx="'+X+'" cy="70" r="48" fill="none" stroke="#92b6b5" stroke-width="2"/>'
  for(let i=0;i<n;i++){
   let t=i*2*Math.PI/n,x=X+r*Math.sin(t),y=70-r*Math.cos(t)
   s+=dot(x,y,i===v%n?gold:'#afc5c5',i===v%n?9:6)
   if(!i)s+='<circle cx="'+x+'" cy="'+y+'" r="12" fill="none" stroke="'+blue+'" stroke-width="2"/>'
  }
  s+=txt(X,76,n+' 格',blue,'middle',18)+txt(X,154,v%n?'向前 '+(v%n)+' 格':'回到原点',v%n?green:gold,'middle',16)
  if(!(v%n))miss+=Math.log(n)/Math.log(385)
 }
 fig(s,'rings','两天等可能。读数重合的概率为 '+pct(miss,2)+'，重合时只能猜。综合正确率为 '+pct(1-.5*miss,2)+'。')
})
bind('bits',(v,o)=>{
 let b=v/10;label(b.toFixed(1)+' 比特',o)
 let rand=x=>x*Math.LN2,fixed=x=>x<=1?0:Math.log(Math.expm1(x*Math.LN2))
 graph('threshold',4,[0,1,2,3,4],0,3,[0,1,2,3],[[rand,blue],[fixed,gold]],b,'容量为 '+b.toFixed(1)+' 比特。允许随机开机时上确界为 '+rand(b).toFixed(3)+'，确定开机时为 '+fixed(b).toFixed(3)+'。纵轴是系数，并非百分比。')
})
