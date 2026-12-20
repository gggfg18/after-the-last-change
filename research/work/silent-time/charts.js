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
bind('lap',(n,o)=>{
 let t=n/10,F=k=>(1+Math.exp(-2*k))/2;
 label(t.toFixed(1),o);
 plot('lamp',[0,.5,1,1.5,2,2.5,3],[0,.25,.5,.75,1],3,1,[[F,blue],[()=>.5,gold]],t,
 '离开 '+t.toFixed(1)+' 个时间单位。知道起初亮着，回来看到亮的概率为 '+pct(F(t),2)+'。没有起初的记录，概率始终是 50%。',k=>pct(k,0),
 txt(380,40,'知道前一次结果',blue,'start',16)+txt(380,104,'没有前一次记录',gold,'start',16))
})
bind('power',(n,o)=>{
 let a=n/100,F=k=>a==1?k:Math.expm1((a-1)*k)/(a-1);
 label(a.toFixed(2),o);let mx=24,my=Math.ceil(F(mx)/2)*2;
 plot('limit',[0,4,8,12,16,20,24],[0,my/2,my],mx,my,[[F,blue]],mx,'α = '+a.toFixed(2)+'。当积分上限走到 exp(24)，累计为 '+F(24).toFixed(4)+'。'+(a<1?'继续往后，积分趋向 '+(1/(1-a)).toFixed(3)+'。目标可行。':'继续往后，积分没有上限。除非从来没有区别，否则目标不可行。'),String,txt(73,22,'累计积分',gray,'start',16)+txt(540,123,'横轴为 ln t',gray,'end',16))
})
bind('at',(n,o)=>{
 let t=n/10,F=k=>k?(Math.sin(Math.PI*k)/(Math.PI*k))**2:1;
 label(t.toFixed(1),o);plot('sinc',[0,1,2,3,4],[0,.25,.5,.75,1],4,1,[[F,blue]],t,
 '年龄 '+t.toFixed(1)+'，亮灯概率 '+pct(F(t),3)+'。年龄 1 时恰好为零，随后仍有小波峰。单个时刻完全熄灭，不足以说明此后永远熄灭。',k=>pct(k,0),
 txt(262,41,'年龄 0　必亮',blue,'start',18)+txt(262,73,'年龄 1　必暗',gold,'start',18)+dot(57,18,blue,5)+dot(57+535/4,139,gold,5))
})
bind('steps',(n,o)=>{
 let mass=1+(n-1)*.99,dim=1+Math.ceil(mass-1e-9)
 label(n+' 步',o);let s=txt(14,27,'复查期间　始终是暗的概率下界',blue,'start',17)
 let dx=590/n;
 for(let i=0;i<n;i++){let a=15+dx*(i+.5);s+=line(a,108,a,i?52:51,i?blue:gold,dx*.82)}
 s+=txt(14,137,'第 1 步',gray,'start',15)+txt(602,137,'第 '+n+' 步',gray,'end',15)+txt(602,27,'至少 '+dim+' 维',gold,'end',21)
 fig(s,'cost','从第 1 步开始，共 '+n+' 个读数。概率下界之和为 '+mass.toFixed(2)+'。暗至少占 '+(dim-1)+' 维，另有亮的 1 维。')
})
bind('phase',(n,o)=>{
 let t=n/6,F=k=>Math.sin(k*Math.PI/2)**2;
 label(t.toFixed(2)+' π',o)
 plot('ground',[0,1,2,3,4],[0,.25,.5,.75,1],4,1,[[F,blue],[()=>0,gold]],t,'相位差 '+t.toFixed(2)+' π。两次问正负，翻转概率 '+pct(F(t),2)+'。若两次都只测能量，翻转概率一直为零。',k=>pct(k,0))
})
bind('fib',(n,o)=>{
 let a=0,b=1;for(let k=0;k<n;k++) [a,b]=[b,a+b];
 let ph=(1+Math.sqrt(5))/2,p=Math.sin(Math.PI*a*ph)**2;
 label('F'+n+' = '+a,o)
 let s='';
 for(let i=0;i<3;i++){
  let t=[1,ph,1/(2*a)][i],x=106+i*202,y=67,k=t*a*2*Math.PI;
  s+='<circle cx="'+x+'" cy="'+y+'" r="46" fill="#fffefa" stroke="'+grid+'" stroke-width="3"/>'+line(x,y,x,y-46,gray,1,'4 2')+line(x,y,x+46*Math.sin(k),y-46*Math.cos(k),i==2?gold:blue,3)+dot(x+46*Math.sin(k),y-46*Math.cos(k),i==2?gold:blue,5)
  s+=txt(x,137,['等待 1','等待黄金比','等待半圈'][i],gray,'middle',16)+txt(x,159,['0%',pct(p,5),'100%'][i],i==2?gold:blue,'middle',17)
 }
 fig(s,'spin','每单位时间转 '+a+' 圈。第一次完全回原位，第二次翻转率仅 '+pct(p,5)+'。若改为只等 1/'+(2*a)+' 个单位，翻转率却达 100%。')
})
bind('angle',(n,o)=>{
 let t=n*10,F=k=>.5+Math.exp(-Math.sqrt(3)*k*Math.PI/180)*Math.sin(k*Math.PI/180)/Math.sqrt(3);
 label(t+'°',o)
 plot('loop',[0,30,60,90,120,150,180],[0,.05,.1,.15],180,.15,[[k=>F(k)-.5,blue]],t,'相位为 '+t+'°，正确率为 '+pct(F(t),4)+'。横轴从 0° 到 180°，纵轴从盲猜的 50% 开始。',k=>pct(.5+k,0),txt(527,45,'最高约 61.66%',gold,'end',18))
})
bind('batch',(n,o)=>{
 let t=n/2,F=k=>Math.min(1,.5+k/8),G=k=>1-Math.exp(-k/4)/2;
 label(t.toFixed(1),o);plot('many',[0,2,4,6,8,10,12],[0,.1,.2,.3,.4,.5],12,.5,[[k=>F(k)-.5,blue],[k=>G(k)-.5,gold]],t,
 'nε = '+t.toFixed(1)+'。仅当前批次对称，最高 '+pct(F(t),2)+'。要求可向所有更大批次一致扩展，最高 '+pct(G(t),2)+'。',k=>pct(.5+k,0),txt(357,99,'当前批次',blue,'start',17)+txt(357,126,'可一致扩展',gold,'start',17))
})
bind('extra',(n,o)=>{
 let t=n/5,F=k=>2*k/Math.log(10);
 label(t.toFixed(1),o);plot('costly',[0,1,2,3,4],[0,1,2,3],4,3.6,[[F,blue]],t,
 '再拉长 '+t.toFixed(1)+' 个衰减时间，所需样本量约变为原来的 '+Math.exp(2*t).toFixed(2)+' 倍。纵轴按十倍递增。',k=>10**k+'×',txt(80,31,'相对样本量',blue,'start',17))
})
bind('age',(n,o)=>{
 let t=2**n;
 const ahead=(a,b)=>Array.from({length:80},(_,j)=>Math.exp(-a*2**(-j-1))*(-Math.expm1(-b*2**(-j-1)))).reduce((s,v)=>s+v,0);
 let F=k=>ahead(2**k,1),G=k=>ahead(2**k,2**k);
 label(n+' 次方',o);
 plot('lights',[0,4,8,12,16],[0,.25,.5,.75,1],16,1,[[F,gold],[G,blue]],n,'当前年龄 '+t+'。接下来一单位时间，期望熄灭 '+F(n).toFixed(6)+' 盏。若等到年龄翻倍，期望熄灭 '+G(n).toFixed(6)+' 盏。',String,txt(465,49,'等到年龄翻倍',blue,'end',17)+txt(465,116,'只等一单位时间',gold,'end',17))
})
