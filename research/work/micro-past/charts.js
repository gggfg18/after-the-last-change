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




const pi=Math.PI,sin=Math.sin,cos=Math.cos;
const fmt=(v,k=3)=>(Math.abs(v)<.5*Math.pow(10,-k)?0:v).toFixed(k);
function waves(id,t,max,X,series,body){
 const x=a=>55+529*a/max,y=a=>78-60*a;
 let s=axis(X,[-1,0,1],x,y,0,max,-1,1)+line(55,18,55,138);
 for(let [f,c] of series)s+=path(seq(384,u=>[x(max*u),y(f(max*u))]),c);
 s+=line(x(t),12,x(t),138,gray,1.2,'3 4');
 for(let [f,c] of series)s+=dot(x(t),y(f(t)),c,5)
 fig(s,id,body)
}
bind('period',(v,o)=>{
 const t=v/100;label(t.toFixed(2)+' 圈',o);
 waves('clock',t,2,[0,.5,1,1.5,2],[[u=>cos(2*pi*u),blue],[u=>sin(2*pi*u),gold]],
 '蓝线 '+fmt(cos(2*pi*t))+'，橙线 '+fmt(sin(2*pi*t))+'。两条曲线一起看，读出的相位是 '+(v%100)+'% 圈。')
})
const bit=x=>x===0?0:x*Math.log2(x);
const gain=d=>1+bit((1-d)/2)+bit((1+d)/2);
bind('diff',(v,o)=>{
 const d=v/100;label(d.toFixed(2),o);
 plot('cost',[0,.25,.5,.75,1],[0,.5,1],1,1.05,[[gain,blue]],d,
 '两天的平均互信息至少为 '+fmt(gain(d),4)+' 比特。两比特算例能恰好达到。')
})
const bump=r=>r>1&&r<2?Math.exp(4-1/((r-1)*(2-r))):0;
const shell=(t,r)=>bump(r-t)-bump(10-r-t);
bind('echo',(v,o)=>{
 let t=v/20;label('t = '+t.toFixed(2),o);
 const x=r=>55+529*r/5,y=a=>78-60*a;
 let s='<rect x="55" width="'+(x(1)-55)+'" y="14" height="124" fill="#d3e7d7"/>';
 s+=axis([0,1,2,3,4,5],[-1,0,1],x,y,0,5,-1,1)+line(x(5),12,x(5),139,gray,2);
 s+=txt(108,39,'振子区',green)+path(seq(420,z=>[x(5*z),y(shell(t,5*z))]),blue);
 const status=v<60?'波向外走':v<80?'波正在反射':'反射波向内走';
 fig(s,'pulse',status+'。振子仍与真空的局部状态相同，距静止窗口结束还有 '+(7-t).toFixed(2)+'。')
})
bind('sweep',(v,o)=>{
 const t=v/100;label(t.toFixed(2)+' 圈',o);
 const P=t=>[152+66*cos(2*pi*t),84-66*sin(2*pi*t)];
 let s='<circle cx="152" cy="84" r="66" fill="none" stroke="#c8d5d7" stroke-width="4"/>';
 s+=path(seq(160,z=>P(z*t)),blue)+path(seq(160,z=>P(.5+z*t)),gold)
 s+=dot(...P(0),blue,5)+dot(...P(.5),gold,5)+dot(...P(t),blue,6)+dot(...P(t+.5),gold,6)
 s+=txt(315,46,'连同对跖平移覆盖',gray,'start',18)+txt(315,99,pct(Math.min(1,t*2),0),green,'start',34)
 s+=txt(315,135,t<.5?'仍有未检验的时段':'已覆盖整个周期',gray,'start',16)
 fig(s,'arc','共形长度 '+t.toFixed(2)+' × 2π。'+(v<50?'仅有这段静态历史还不够作统一保证。':'在给定模型中足以继续到整条时间轴。'))
})
bind('phase',(v,o)=>{
 const t=v/100;label(t.toFixed(2)+' 圈',o)
 waves('both',t,1,[0,.25,.5,.75,1],[[x=>0,gold],[x=>cos(4*pi*x),blue]],
  '联合读数之差为峰值的 '+fmt(cos(4*pi*t))+' 倍。两场各自的状态差始终为 0。')
})
const sr=(k,R)=>k===0?R:sin(k*R)/k;
function terms(R,nmax){
 let weights=[],Z=0;
 for(let n=1;n<=nmax;n++){
    const I=(sr(n-2,R)-sr(n+2,R))/4-cos(R)*(sr(n-1,R)-sr(n+1,R))/2;
    let w=I*I/(n*Math.tanh(2.2482677256019*n/2));weights.push(w);Z+=w
 }
 return weights.map(w=>w/Z)
}
const weight=terms(.4,120),kernel=x=>weight.reduce((a,w,i)=>a+w*cos((i+1)*2*pi*x),0);
const kp=seq(392,x=>[55+529*x,78-60*kernel(x)])
bind('lag',(v,o)=>{
 const t=v/100,x=u=>55+529*u,y=u=>78-60*u;label(t.toFixed(2)+' 圈',o)
 let s=axis([0,.25,.5,.75,1],[-1,0,1],x,y,0,1,-1,1)+path(kp,blue)+line(x(t),12,x(t),139,gray,1,'3 4')+dot(x(t),y(kernel(t)),gold,5)
 fig(s,'patch','归一化关联约为 '+fmt(kernel(t),4)+'。反向间隔给出同一个值。再看时间导数，可以检验方向。')
})
