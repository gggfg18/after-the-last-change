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

const D=.927037338650686, seq=(n,fn)=>Array.from({length:n+1},(_,i)=>fn(i/n));
function histories(){
 let b=1,q=0,K=6000,h=D/K,arr=[];
 const g=x=>-Math.sqrt(1+x**4),l=x=>x*x/(1+x**4)
 for(let i=0;i<=K;i++){
    if(i%60===0)arr.push({a:1/b,b,q,t:(Math.asinh(b**-2)-Math.asinh(1))/2,u:(Math.asinh(1)-Math.asinh(b*b))/2})
    let y=b+g(b)*h/2,z=b+g(y)*h/2,w=b+g(z)*h
    q+=h*(l(b)+2*l(y)+2*l(z)+l(w))/6
    b+=h*(g(b)+2*g(y)+2*g(z)+g(w))/6
 }
 return arr
}
const data=histories();
bind('epoch',(v,o)=>{
 const X=k=>50+5.25*k,Y=k=>86-k*16;
 let s=line(50,86,575,86,gray)+txt(42,92,'0',gray,'end')+txt(50,166,'起点',gray,'start')+txt(575,166,'末端 D',gray,'end')
 for(let i of [1,-1]){
   let col=i>0?green:gold;
   s+=path(data.slice(0,100).map(({a},k)=>[X(k),Y(i*Math.log(a))]),col)
   s+=dot(X(v),Y(i*Math.log(data[v].a)),col,6)
 }
 s+=line(X(v),10,X(v),156,gray,1.3,'4,4')+txt(72,28,'膨胀',green,'start',18)+txt(72,145,'收缩',gold,'start',18)
 label(v+'%',o)
 let {a,b,t,u}=data[v]
 fig(s,'scaleChart','当 η 走到全程的 '+v+'%，膨胀支的尺度因子为 '+a.toFixed(4)+'，收缩支为 '+b.toFixed(4)+'。两边已经历的固有时分别为 '+t.toFixed(6)+' 和 '+u.toFixed(6)+'。')
});
function bar(y,value,mx,col,name,custom){
 let x=112,end=x+325*value/mx
 return txt(15,y+6,name,col,'start',18)+line(x,y,x+325,y,'#d2e0da',14)+line(x,y,end,y,col,14)+dot(end,y,col,6)+txt(599,y+6,custom||value.toFixed(6),col,'end',20)
}
let fixed=false;
bind('echo',(v,o)=>{
 let {q,t,u}=data[v],x=fixed?t:q,y=fixed?u:q,mx=fixed?t:0.2118032712;
 let s=txt(12,24,fixed?'固有时恒速钟　F = 1':'随密度变慢的钟　F = r^(3/4) / (1 + r)',gray,'start',17)
 s+=bar(68,x,mx,green,'膨胀支')+bar(120,y,mx,gold,'收缩支')
 label(v+'%',o)
 fig(s,'echoChart','当往返光程占 D 的 '+v+'%，'+(fixed?'两次回光读数相差 '+(t-u).toFixed(6)+' 个周期。只用这一面镜子就能看出不同。':'两边都走过 '+q.toFixed(6)+' 个周期。此时若另有恒速钟，它会分别读出 '+t.toFixed(6)+' 和 '+u.toFixed(6)+'。'))
})
for(let key of ['slow','fixed'])get(key).onclick=()=>{fixed=key=='fixed';get('fixed').setAttribute('aria-pressed',fixed);get('slow').setAttribute('aria-pressed',!fixed);get('echo').oninput()}
bind('samples',(v,o)=>{
 let x=i=>98+(i-1)*215
 let s=line(43,73,574,73,gray,1,'6,4')+txt(45,23,'收缩支',gold,'start',17)+txt(45,122,'膨胀支',green,'start',17)
 for(let i=1;i<=3;i++){
  s+=txt(x(i),151,'第 '+i+' 次',i<=v?gray:'#75898b','middle',17)
  if(i>v)continue
  if(i<=2)s+=dot(x(i),73,gold,10)+dot(x(i),73,green,6)
  if(i>1)for(let j of [1,-1]){let col=j==1?green:gold,y=73+(i==3?(j==1?49:-47):0);s+=line(x(i-1)+9,73,x(i)-10,y,col,2.4,j==-1?'6,4':'');if(i==3)s+=dot(x(i),y,col,7)}
 }
 label(v+' 次',o);fig(s,'testChart',['','第一次数值都为 1，未知增益可以做到。','第二次都约为 1.999900000833，两边的解释仍成立。','第三次，膨胀支约 2.999594756，收缩支约 2.999605133。前两次相等，第三次相差约十万分之一。'][v])
})
const risk=d=>{let c=1-4*d*d/3,s=2.4*d,L=Math.log(4);return [.5+.8*d/(L+5.2*d),1-(1+Math.log(c))*c*c*(L-2*s+2*Math.log(c))/(2*(L-s))]}
bind('windowSize',(v,o)=>{
 const X=x=>85+490*x,Y=p=>134-3600*(p-.5),d=v/1000
 let s=''
 for(let k=0;k<4;k++)s+=line(85,Y(.5+k/100),575,Y(.5+k/100))+txt(72,Y(.5+k/100)+5,(50+k)+'%',gray,'end',17)
 for(let k=0;k<4;k++)s+=txt(X(k/3),158,(k/100).toFixed(2))
 for(let i=0;i<2;i++){let col=i?gold:green;s+=path(seq(100,x=>[X(x),Y(risk(.03*x)[i])]),col)+dot(X(v/30),Y(risk(d)[i]),col,6)}
 s+=txt(105,22,'严格上界',gold,'start',16)+txt(105,47,'可实现的下界',green,'start',16)
 label(d.toFixed(3),o);let [lo,hi]=risk(d)
 fig(s,'riskChart','窗口长度 '+d.toFixed(3)+'，保守向外取整后，最优保证正确率介于 '+(Math.floor(lo*10000)/100).toFixed(2)+'% 和 '+(Math.ceil(hi*10000)/100).toFixed(2)+'% 之间。')
})
bind('spot',(v,o)=>{
 const X=x=>45+530*x,Y=x=>128-96*6.75*x*x*(1-x),u=v/100
 let s=line(45,128,575,128,gray)+path(seq(150,x=>[X(x),Y(x)]),green)
 s+=txt(45,151,'起始极限',gray,'start')+txt(575,151,'末端 d',gray,'end')+txt(X(2/3),19,'峰值在 2/3',green,'middle',17)
 s+=line(X(u),Y(u),X(u),128,gold,1.6,'4,3')+dot(X(u),Y(u),gold,6)
 label(v+'%',o);fig(s,'noiseChart','在窗口的 '+v+'% 处，首项所示的差距约为峰值的 '+pct(6.75*u*u*(1-u),2)+'。起点只取极限，实际要在正时刻读。')
})
bind('elapsed',(v,o)=>{
 let rem=1/(1+v),prob=-Math.expm1(-(rem**2))
 let s=txt(12,23,'余下的固有时',gray,'start',17)+txt(15,70,'甲',green,'start',18)+line(112,64,435,64,green,3,'8,4')+txt(445,72,'→',green,'end',26)+txt(599,72,'无限',green,'end',19)
 s+=bar(115,rem,1,gold,'乙',rem.toFixed(5))
 label(v+'',o);fig(s,'tailChart','甲已经走过 '+v+'，乙已经走过 '+(1-rem).toFixed(5)+'。两边以后至少再收到一枚的概率都是 '+pct(prob,4)+'。')
})
bind('alpha',(v,o)=>{
 let X=k=>33+36.8*k,s=line(X(0),72,X(10),72,gold,10)+line(X(10),72,X(15),72,green,10)+dot(X(10),72,green,7)
 s+=txt(202,32,'晚期趋近猜测',gold,'middle',18)+txt(490,32,'可以辨认',green,'middle',18)
 for(let k of [0,5,10,15])s+=txt(X(k),109,(k/10).toFixed(1),gray,'middle',17)
 s+=txt(X(10),136,'分界',green)+line(X(v),48,X(v),89,blue,2.5)+dot(X(v),72,blue,8)
 label((v/10).toFixed(1),o)
 fig(s,'tickChart','α = '+(v/10).toFixed(1)+' 时，参考钟有无穷次滴答。'+(v<10?'但启动时间趋向无穷时，最高正确率仍趋向一半。':'从任何有限起点开始，都能用足够多次读取把正确率推到任意接近 1。'))
})
bind('jumps',(v,o)=>{
 let X=t=>72+100*t,Y=p=>128-515*p,f=t=>t*Math.exp(-t)/2,t=v/10,s=''
 for(let k of [0,.1,.2])s+=line(72,Y(k),572,Y(k))+txt(59,Y(k)+5,pct(k,0),gray,'end')
 for(let i=0;i<=5;i++)s+=txt(X(i),151,i)
 s+=path(seq(140,q=>[X(5*q),Y(f(5*q))]),green)+dot(X(t),Y(f(t)),gold,6)+txt(300,18,'上限约 18.394%',gold,'start',17)
 label(t.toFixed(1),o)
 fig(s,'lampChart','λT = '+t.toFixed(1)+' 时，起点空白且在截止时仍保存着首份记录的联合概率约为 '+pct(f(t),3)+'。')
})
