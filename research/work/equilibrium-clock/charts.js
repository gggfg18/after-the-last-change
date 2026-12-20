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

const {cos,sin,log,PI}=Math;
const cells=k=>{
 let a=[1,0,1,1];for(let i=0;i<k;i++)a=[1-a[3],a[0],a[1],a[2]];
 return a;
};
bind('steps',(v,o)=>{
 label('第 '+v+' 步',o);
 let s='',seq=[];
 for(let i=0;i<4;i++){
    let x=135+i*115;
    s+=txt(x,21,i==0?'当前':'前 '+i+' 步',i?blue:gold,'middle',17);
    let b=cells(v)[i]
    s+='<rect x="'+(x-41)+'" y="35" width="82" height="72" rx="8" fill="'+(i?blue:gold)+'"/>'+txt(x,81,b?'亮':'灭','#fff','middle',28);
    if(i<3)s+=txt(x+58,78,'→',gray,'middle',21)
 }
 for(let i=0;i<8;i++){
  let k=(v+1+i)%8;
  s+=txt(75+67*i,150,cells(k)[0]?'亮':'灭',i==7?gold:(i>=4?blue:gray),'middle',17)
 }
 fig(s,'tape','第 '+v+' 步，从左到右为“'+cells(v).map(i=>i?'亮':'灭').join('、')+'”。最右格移回左边时翻转。四步后全部相反，八步后复原。')
});
const vis=p=>{
 let a=0,b=PI/2;
 for(let j=0;j<55;j++){let t=(a+b)/2;if(Math.tan(t)*Math.tanh(t)<1)a=t;else b=t}
 const u=Math.min(a,p<=.5?1e4:Math.acosh(1/(2*p-1)));
 return sin(u)/Math.cosh(u)
}
bind('reliability',(v,o)=>{
 label(v+'%',o)
 let X=k=>59+526*(k-50)/50,Y=u=>137-116*u/.62;
 let z=axis([50,60,70,80,90,100],[0,.2,.4,.6],X,Y,50,100,0,.62)+path(seq(400,u=>[X(50+50*u),Y(vis(.5+.5*u))]),blue)+line(X(v),15,X(v),137,gray,1,'3 4')+dot(X(v),Y(vis(v/100)),gold,5.5)
 fig(z,'contrast','读准率至少 '+v+'% 时，条件变化量最多为 '+vis(v/100).toFixed(4)+'。即便告知原标签，猜对有没有等这一段的概率也至多 '+pct(.5+.5*vis(v/100),2)+'。')
});
const price=m=>log(Math.sinh(PI)/(m*Math.sinh(PI/m)));
bind('slots',(v,o)=>{
 label(v+' 个日期',o);
 let s='',p=price(v);
 for(let k=0;k<2;k++){
   let y=39+66*k,tot=p+k*log(v);
   s+=txt(15,y+5,k?'机器自存':'已知起点',gray,'start',17)+line(107,y,107+95*p,y,blue,28)+txt(107+95*tot+11,y+5,tot.toFixed(3),blue,'start',16)
   if(k)s+=line(107+95*p,y,107+95*tot,y,gold,28)
 }
 fig(s+txt(107,158,'蓝色为已知起点的费用，橙色为新增的记录费用',gray,'start',16),'memory','分清 '+v+' 个日期，自己记住起点要多准备 '+log(v).toFixed(4)+' 个 kBT。两种最低初始费用相差 ln '+v+' 个 kBT。')
});
const orbit=b=>b===0?1:Math.tanh(PI*b/2)/(8*Math.tanh(PI*b/16));
bind('cold',(v,o)=>{
 label('b = '+v.toFixed(1),o);
 plot('rate',[0,1,2,3,4,5,6,7,8],ticks,8,1,[[orbit,blue],[x=>1/8,gold]],v,
 'b = '+v.toFixed(1)+'，完整标签的最佳读对率为 '+pct(orbit(v),2)+'。橙线为极冷极限的 12.50%。',percent)
});
const data=@@PACKET@@;
bind('squeeze',(v,o)=>{
 let s='',xs=i=>65+85*i;
 for(let y of [0,.25,.5,.75,1])s+=line(65,139-117*y,575,139-117*y)+txt(52,144-117*y,pct(y,0),gray,'end')
 s+=line(xs(v),15,xs(v),139,gray,1,'3 4');
 for(let i=0;i<7;i++)s+=txt(xs(i),161,data[i][0]);
 for(let j=1;j<=2;j++){
   let c=j===1?blue:gold,arr=data.map((r,i)=>[xs(i),139-117*r[j]]);
   s+=path(arr,c)+arr.map(([x,y],i)=>dot(x,y,c,i===v?6:3.7)).join('')
 }
 let [n,p,q,k]=data[v];
 label('n = '+n,o);
 fig(s,'boundary','初始读准率 '+pct(p,3)+'，等待后 '+pct(q,3)+'。所需均方根频率 B 至少达到 10 的 '+k.toFixed(1)+' 次方（无量纲）。')
});
const entropy=a=>a>=1||a<=0?0:-a*log(a)-(1-a)*Math.log1p(-a);
bind('coherence',(v,o)=>{
 label(v+'%',o);
 const A=log(2)-entropy(.5+v/200),D=A-.5*log(.75)
 plot('finalstage',[0,1,2,3,4],ticks,4,1,[[x=>.5+.005*v*cos(PI*x),blue],[x=>.5,gold]],1,
  '剩余相对熵 '+D.toFixed(4)+'，其中相干部分 '+A.toFixed(4)+'。隔半圈再查，两次“是”的概率相差 '+v+' 个百分点。',percent)
});
