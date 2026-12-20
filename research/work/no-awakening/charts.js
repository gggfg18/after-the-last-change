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


const expansion=s=>s<0?2*Math.exp(-1/(s*s))/(-s)**3:0;
bind('day',(t,o)=>{
 label(t.toFixed(2),o);
 const x=s=>305+91*s,y=h=>138-131*h;
 let s=axis([-2,-1,0,1,2,3],[0,.4,.8],x,y,-2.8,3,0,.9)
 +line(x(0),14,x(0),138,gray,1,'3 3')+txt(176,19,'仍在膨胀',gold)+txt(445,48,'静态未来',green)
 +path(seq(380,u=>[x(2.8*u-2.8),y(expansion(2.8*u-2.8))]),gold)+line(x(0),y(0),x(3),y(0),green,3)
 +line(x(t),30,x(t),138,blue,1,'3 3')+dot(x(t),y(expansion(t)),blue,5)
 fig(s,'expan','日期 '+t.toFixed(2)+'。'+(t<0?'膨胀率仍为正，除以振幅约为 '+expansion(t).toPrecision(3)+'。':'膨胀率恰为零。再往后取任意日期，所有物质场与空间几何都保持原值。'))
})
function density(z,l=.1){
 let a=Math.sqrt(l),f=Math.cosh(a*z);
 return 3*f*f-6*z*f*a*Math.sinh(a*z)+l*(1-z*z)*(3-f*f)-1.5
}
const lapse=z=>Math.cosh(Math.sqrt(.2)*z)/Math.cosh(Math.sqrt(.1)*z)
bind('high',(z,o)=>{
 label('z = '+z.toFixed(2),o);
 let x=z=>57+535*z,y=d=>139-182*(d-1.1)
 let s=axis([0,.2,.4,.6,.8,1],[1.1,1.3,1.5,1.7],x,y,0,1,1.1,1.75)
 +path(seq(200,u=>[x(u),y(density(u))]),blue)
 +line(x(z),18,x(z),139,gray,1,'3 4')+dot(x(z),y(density(z)),gold,5)
 +txt(102,65,'赤道附近',blue)+txt(502,32,'靠近极点',blue)
 fig(s,'rho','密度 '+density(z).toFixed(4)+'。这里经过的固有时是赤道同一段的 '+lapse(z).toFixed(5)+' 倍。')
})
const fraction=d=>{let x=Math.PI*d/180;return (x-Math.sin(2*x)/2)/Math.PI}
bind('angle',(d,o)=>{
 label(d+'°',o);
 let x=113,y=80,r=67,b=d*Math.PI/180
 let a='<circle cx="113" cy="80" r="67" fill="#c7ddd7" stroke="#408178" stroke-width="1.8"/>';
 a+='<path d="M '+(x-r*Math.sin(b))+' '+(y-r*Math.cos(b))+' A67 67 0 '+(d>90?1:0)+' 1 '+(x+r*Math.sin(b))+' '+(y-r*Math.cos(b))+' Z" fill="#be4d28"/>';
 a+=line(x,y,x+r*Math.sin(b),y-r*Math.cos(b),blue,1.8)+line(x,y,x,y-r,blue,1.3,'3 3')+dot(x,y,blue);
 let f=fraction(d);
 a+=txt(248,33,'首发区域占整张初始面的体积',blue,'start',18)
 +'<rect x="248" y="57" width="327" height="18" fill="#c0d9d3"/><rect x="248" y="57" width="'+(327*f)+'" height="18" fill="#be4d28"/>'
 +txt(248,112,pct(f,2),gold,'start',25)+txt(248,144,'按三维球面体积计算',gray,'start',15)
 fig(a,'cap','角半径 '+d+'°，首发区域占 '+pct(f,2)+'。滑块比较不同解，宇宙里没有调节器。')
})
const shells=(p,j)=>2**((1-p)*j)
bind('power',(p,o)=>{
 label('p = '+p.toFixed(2),o)
 const ratio=shells(p,1)
 let x=j=>63+j*45,y=u=>132-104*u,s='';
 for(let k of [0,.5,1])s+=line(45,y(k),598,y(k))+txt(33,y(k)+5,k,gray,'end');
 for(let j=0;j<=11;j++){
  let h=shells(p,j);
  s+='<rect x="'+(x(j)-13)+'" y="'+y(h)+'" width="26" height="'+(104*h)+'" fill="'+(j===0?blue:green)+'"/>'+txt(x(j),155,j);
 }
 fig(s,'bars','指数 '+p.toFixed(2)+'。每段耗时为上一段的 '+ratio.toFixed(3)+' 倍。'+(p===1?'每段一样长，无穷段用时也无穷。':'全部加起来是首段的 '+(1/(1-ratio)).toFixed(3)+' 倍。'))
})
const z0=Math.SQRT1_2, grad=(Math.sqrt(.2)*Math.sinh(Math.sqrt(.2)*z0)-Math.cosh(Math.sqrt(.2)*z0)*Math.sqrt(.1)*Math.tanh(Math.sqrt(.1)*z0))*z0;
bind('age',(s,o)=>{
 label('s = '+s,o);
 plot('slope',[0,10,20,30,40],[0,.5,1,1.5,2],40,2.1,[[u=>u*grad,blue],[u=>1,gold]],s,'日期 '+s+'。蓝线为 '+(s*grad).toFixed(4)+'，'+(s*grad>1?'已经超过 1。存在沿未来类时方向年龄减小的路径。':'尚未超过 1。这里的固有年龄仍沿所有未来类时方向增加。'),String,txt(485,122,'临界日期约 19.995',blue))
})
const vol=s=>s<Math.PI?Math.PI*(s*s-Math.sin(s)**2):2*Math.PI**2*s-Math.PI**3;
bind('date',(s,o)=>{
 label('s = '+s.toFixed(1),o)
 plot('past',[0,1,2,3,4,5,6,7,8],[0,40,80,120],8,132,[[vol,green]],s,'日期 '+s.toFixed(1)+'。过去四体积为 '+vol(s).toFixed(3)+'。'+(s>Math.PI?'初始面已全部进入因果过去。':'光锥的底面还在扩展。'),String,line(57+535*Math.PI/8,24,57+535*Math.PI/8,139,gold,1.3,'4 4')+txt(278,19,'π',gold))
})
