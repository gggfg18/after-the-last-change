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


function graph(id,X,Y,lo,hi,base,top,data,t,info,ylabel=String,xlabel=String,logarithm=false){
 const T=logarithm?Math.log: (x=>x);
 const x=k=>67+520*(k-lo)/(hi-lo), y=k=>136-117*(T(k)-T(base))/(T(top)-T(base));
 let s=line(67,19,67,136);
 for(let b of Y)s+=line(67,y(b),587,y(b))+txt(58,y(b)+5,ylabel(b),gray,'end',16)
 for(let k of X)s+=txt(x(k),159,xlabel(k),gray,'middle',16)
 s+=line(x(t),18,x(t),136,gray,1,'4 4');
 for(let [f,c,step,detail] of data){
   let pts=[];
   for(let i=lo;i<=hi;i+=step){
     if(detail=='step'&&i>lo)pts.push([x(i),y(f(i-step))]);
     pts.push([x(i),y(f(i))]);
   }
   s+=path(pts,c)
   if(detail=='points')for(let [a,b] of pts)s+=dot(a,b,c,3.5)
   s+=dot(x(t),y(f(t)),c,6)
 }
 fig(s,id,info)
}
bind('spanpower',(n,o)=>{
 const cnt=n=>Math.ceil((n-2)*Math.LN2/Math.log(2.5)),bits=n=>Math.ceil(Math.log2(.95)-cnt(n)*Math.log2(-Math.expm1(Math.log(.95)/cnt(n))));
 label('2 的 '+n+' 次方',o);
 graph('windowchart',[3,6,10,15,20,25,30],[0,50,100,150,200],3,30,0,205,[[bits,blue,1,'step']],n,
 '从第 1 年至第 '+(2**n).toLocaleString('zh-CN')+' 年，可排 '+cnt(n)+' 组检验。由 B3 得整机至少 '+bits(n)+' 位。横轴为末年的二进制对数。')
})
bind('agepower',(n,o)=>{
 const floor=[999999999,989715162,987225993,972937519,967836624,964253358,961260579,958568467,955978219,954148056,951085559],f=k=>floor[k]/1e7;
 label('第 '+2**n+' 年',o);
 graph('treechart',[0,2,4,6,8,10],[95,96,97,98,99,100],0,10,94.8,100.1,[[f,green,1,'points']],n,
 '从第 1 年到第 '+2**n+' 年，全程合格的概率至少为 '+f(n).toFixed(7)+'%。纵轴从约 95% 起。',y=>y+'%',x=>2**x+'年')
})
bind('factor',(n,o)=>{
 const f=n=>{let a=n/100,z=2*Math.log(a)/(a*a-1);return 1/(z-1-Math.log(z))};
 label((n/100).toFixed(2)+' 倍',o)
 graph('costchart',[110,150,200,250,300],[2,5,10,20,50,100,200],110,300,1.5,245,[[f,blue,1]],n,
 '倍率 '+(n/100).toFixed(2)+' 时，K 约为 '+f(n).toFixed(4)+'。纵轴用对数刻度。',String,x=>(x/100).toFixed(1),true)
})
bind('stretch',(n,o)=>{
 const s=k=>1/k,r=k=>1/(k*k);label('A = '+n,o);
 graph('sky',[1,5,10,15,20],[0,.25,.5,.75,1],1,20,0,1,[[s,blue,1],[r,gold,1]],n,
 '各自以今天的上界为 100%。固定面积的上界（蓝）剩 '+pct(s(n),2)+'，按波长积分限制截面的上界（橙）剩 '+pct(r(n),2)+'。',y=>pct(y,0))
})
bind('digits',(n,o)=>{
 const I=Math.log(2)+.95*Math.log(.95)+.05*Math.log(.05),f=k=>Math.ceil(Math.exp(k*I));
 label(n+' 位',o);
 graph('levels',[1,4,8,12,16],[2,10,50,250,1000,3000],1,16,1.5,3600,[[f,blue,1,'points']],n,
 'R 约为 '+(5.01**n).toLocaleString('zh-CN',{maximumSignificantDigits:4})+'，至少要占用 '+f(n)+' 个不同能级。纵轴为对数刻度。',String,String,true)
})
const cost=[0],weighted=[0];let a=0,b=0;
for(let n=2;n<=100000;n++){a+=1/(n*Math.log(n)**2);b+=Math.log(n+1)/(n*Math.log(n)**2);if([10,100,1000,10000,100000].includes(n)){cost.push(a);weighted.push(b)}}
bind('rounds',(n,o)=>{
 label('截至第 '+(10**n).toLocaleString('zh-CN')+' 轮',o)
 graph('reset',[1,2,3,4,5],[0,1,2,3,4,5],1,5,0,5,[[x=>cost[x],blue,1,'points'],[x=>weighted[x],gold,1,'points']],n,
 '从第 2 轮起算。温度之和（蓝）约 '+cost[n].toFixed(3)+'，各项再乘 ln(n+1) 后的和（橙）约 '+weighted[n].toFixed(3)+'。',String,x=>['','10','100','1000','1万','10万'][x])
})
bind('indexr',(n,o)=>{
 const x=t=>142+211*t;let s='',r=n/10;label('r = '+r.toFixed(1),o);
 for(let [i,y,title] of [[0,42,'最长波长'],[1,95,'总计数']]){
  s+=txt(113,y+6,title,gray,'end',19)+line(x(0),y,x(2),y,grid,5)+line(x(i)+4,y,x(2),y,green,6)
  s+='<circle cx="'+x(i)+'" cy="'+y+'" r="6" stroke="'+green+'" stroke-width="3" fill="white"/>'
  s+=dot(x(r),y,r>i?blue:gold,6)
 }
 for(let k=0;k<=2;k+=.5)s+=txt(x(k),146,k.toFixed(1),gray,'middle',17)
 s+=line(x(r),12,x(r),125,gray,1,'3 4')
 fig(s,'recordchart','绿色线段表示能趋准的范围。r = '+r.toFixed(1)+' 时，'+(r>1?'两种读法都能趋准。':r>0?'记最长波长能趋准，只记总数做不到。':'两种读法都做不到。'))
})
