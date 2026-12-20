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


bind('delay',(v,o)=>{
 const s=v*.05, f=x=>-.5*Math.expm1(-2*x);label(s.toFixed(2)+' 秒',o)
 graph('lamp',3,[0,.5,1,1.5,2,2.5,3],0,.5,[0,.1,.2,.3,.4,.5],[[f,blue]],s,'两帧不同的概率为 '+pct(f(s),2)+'。若隔天再做相同实验，概率不变。已知间隔能预测概率，一对亮灭不足以反推出准确秒数。','',t=>pct(t,0))
})
const lin=x=>-Math.expm1(-x*Math.LN10)/4,log=x=>x*Math.LN10/4
bind('decade',(v,o)=>{
 label('1+t = 10^'+v,o)
 graph('integral',12,[0,2,4,6,8,10,12],0,7,[0,2,4,6],[[lin,blue],[log,gold]],v,'横轴是 1+t 的十进制对数。累计平方积分，蓝线 '+lin(v).toFixed(5)+'，逐渐接近 0.25。橙线 '+log(v).toFixed(5)+'，每十倍再增加约 0.576。')
})
function eventHorizon(k,p){
 const n=1024,z=10**k,step=32/n;
 let sum=0
 for(let i=0;i<=n;i++){
  const x=i*step,integral=p===1?Math.log1p(x/z):2*x/(Math.sqrt(z+x)+Math.sqrt(z))
  sum+=(i===0||i===n?1:i%2===1?4:2)*Math.exp(-x-.5*integral)
 }
 return sum*step/3
}
const R1=seq(200,x=>eventHorizon(6*x,1)),R2=seq(200,x=>eventHorizon(6*x,.5))
function horizonPath(p){return t=>Number.isInteger(t)?eventHorizon(t,p===R1?1:.5):p[Math.round(200*t/6)]}
bind('age',(v,o)=>{
 label('t = '+(10**v-1).toLocaleString('zh-CN'),o)
 graph('radius',6,[0,1,2,3,4,5,6],.7,1,[.7,.8,.9,1],[[horizonPath(R1),blue],[horizonPath(R2),gold]],v,'蓝线半径 '+eventHorizon(v,1).toFixed(4)+'，橙线半径 '+eventHorizon(v,.5).toFixed(4)+'。半径的极限都是 1。纵轴从 0.7 开始。')
})
bind('gamma',(v,o)=>{
 const k=v/10;label(k.toFixed(1),o)
 const f=t=>Math.max(0,.5-t)
 let s=line(324,26,324,133,gold,1.3,'4 3')+dot(324,133,gold,5)+txt(334,43,'临界处按对数增长',gold,'start',15)
 graph('exponent',1,[0,.2,.4,.6,.8,1],0,.5,[0,.1,.2,.3,.4,.5],[[f,blue]],k,k<.5?'九成可靠的候选数与 T 的 '+f(k).toFixed(1)+' 次方同阶。曲线只表示幂次，取 γ > 0。':k===.5?'幂次降至零，候选数仍按 ln T 增长，互信息为 ln ln T 加一个有界项。':'候选数有上限。幂次为零的水平线不表示没有日期信息。',s)
})
bind('cost',(v,o)=>{
 label('B = 10^'+v,o)
 const f=x=>Math.min(8,x)
 graph('slower',12,[0,2,4,6,8,10,12],0,10,[0,2,4,6,8,10],[[f,blue]],v,'取 γ = 1/2，观测时长固定为 10 的 8 次方。纵轴为较小预算的十进制对数，当前为 '+f(v)+'。这是增长阶的示意，不能当成候选天数。',line(58,133-8*10.7,590,133-8*10.7,gold,1.2,'4 3')+txt(575,36,'时长限制',gold,'end',15))
})
bind('odds',(v,o)=>{
 label(v+'%',o)
 graph('calendar',20,[0,5,10,15,20],0,4,[0,1,2,3,4],[[x=>19*x/100,gold]],v,'从 524,288 个等可能的起点中选择，闪一次会给出 19 比特。横轴为闪光概率（%），纵轴为平均信息量，此时为 '+(19*v/100).toFixed(2)+' 比特。')
})
