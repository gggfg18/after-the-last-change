'use strict';

const get=id=>document.getElementById(id), blue='#125575',gold='#b34325',green='#017563',gray='#445b67',grid='#bdd0d5';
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

const data=@@DATA@@;
function bind(key,fn){
 const ctrl=get(key);function display(){fn(+ctrl.value,get(key+'out'))}
 ctrl.oninput=display;display()
}
function next(a,k){return a<=1?1:-Math.expm1(-(10**(-k*(a-1)))/(a-1))}
function bars(name,u,v,labels){
 let s='';
 for(let [i,c,r] of [[0,blue,u],[1,gold,v]]){
   let y=33+i*68;
   s+=txt(10,y+7,labels[i],c,'start',18)+line(171,y,499,y,'#d6e3dd',20)+line(171,y,171+328*r,y,c,20)+txt(605,y+7,pct(r,r<.001?5:2),c,'end',17)
 }
 get(name).innerHTML=s;
}
bind('alpha',(v,o)=>{
 let a=v/100,x=k=>70+k*62,y=p=>129-93*p;
 let s=axis([0,2,4,6,8],[0,.5,1],x,y,0,8,0,1,p=>pct(p,0));
 for(let [r,c] of [[1,blue],[a,gold]])s+=path(Array.from({length:241},(_,j)=>[x(j/30),y(next(r,j/30))]),c)
 s+=txt(70,21,'蓝色  α = 1',blue,'start',16)+txt(566,21,'橙色  α = '+a.toFixed(2),gold,'end',16)
 s+=dot(x(6),y(next(a,6)),gold,6)
 get('future').innerHTML=s;o.textContent=a.toFixed(2)
 get('futureinfo').textContent='横轴为 1+t 的常用对数，6 表示 1+t 已到一百万。此时若灯熄着，α = '+a.toFixed(2)+' 时再亮的概率为 '+(a<=1?'100%':pct(next(a,6),next(a,6)<.001?5:2)+'（近似）')+'。'+(a<=1?'两条曲线完全重合。':'最终几乎必然不再亮。')
});
bind('age',(k,o)=>{
 let x=10**k,p=-Math.expm1(1-x)/x;
 bars('glance',p,1,['当时正在亮','灭后还会亮']);o.textContent='x = '+x.toLocaleString('en-US')
 get('glanceinfo').textContent='当 x = 1+t = '+x.toLocaleString('en-US')+'，此刻正在亮的概率约 '+pct(p,Math.max(2,k-1))+'。若现在灭着，再等 '+x.toLocaleString('en-US')+' 个时间单位，至少亮一次的概率为 50%。'
});
bind('end',(k,o)=>{
 const x=i=>62+i*51,y=p=>131-108*p,[n,A,B,C,l,h]=data[k];
 let s=axis([0,2,4,6,8,10],[0,.5,1],x,y,0,10,0,1,p=>pct(p,0))
 s=s.replace(/>(2|4|6|8|10)<\/text>/g,(_,n)=>'>'+10**(n/2)+'</text>')
 for(let [j,c] of [[4,blue],[5,gold]]){
  s+=path(data.map((v,i)=>[x(i),y(v[j])]),c)+dot(x(k),y(data[k][j]),c,6)
 }
 s+=txt(328,21,'橙色上界',gold,'middle',16)+txt(328,123,'蓝色下界',blue,'middle',16)
 get('branch').innerHTML=s;o.textContent='x ≈ '+(+n.toPrecision(4)).toLocaleString('en-US')
 get('branchinfo').textContent='横轴为 x = 1+t，按对数取点。算到 x ≈ '+(+n.toPrecision(5))+'，得到的下界约为 '+pct(l,4)+'，上界约为 '+pct(h,4)+'。'
});
bind('reader',(r,o)=>{
 let a=[0,1,2,1,0,1,0,1,0,1,0,1,0],s='',c=r?blue:gold;
 for(let level=0;level<3;level++)s+=txt(55,139-level*56,['左','右','高处'][level],gray,'end',17)+line(78,133-level*56,592,133-level*56);
 let pts=[];a.forEach((v,i)=>{let y=133-v*56,x=80+i*39;pts.push([x,y],[x+39,y])})
 s+=path(pts,blue)
 if(!r)s+=path(pts.map(([x,y])=>[x,y<34?y:133]),gold)
 s+=txt(572,25,r?'分辨三个位置':'两个低位合并成一个读数',c,'end',17)
 get('readout').innerHTML=s;o.textContent=r?'位置':'能量'
 get('readoutinfo').textContent=r?'蓝线记录全部位置。离开高处后，左右仍不断切换。':'蓝线是位置，橙线是能量。离开高处后，橙线停在同一个数，两个低位都读作零。'
});
function rail(name,t,lo,hi,bound,left,right,equalLeft=true){
 const x=v=>32+556*(v-lo)/(hi-lo),cut=x(bound)
 let s=line(x(lo),67,cut,67,blue,13)+line(cut,67,x(hi),67,gold,13)
 s+=txt(32,24,left,blue,'start',17)+txt(588,24,right,gold,'end',17)
 s+=line(cut,51,cut,85,gray,2)+txt(cut,113,'临界值 '+bound,gray,'middle',16)
 s+=dot(x(t),67,(equalLeft?t<=bound:t<bound)?blue:gold,10)+txt(x(t),48,t.toFixed(1),gray,'middle',17)
 get(name).innerHTML=s;
}
bind('position',(v,o)=>{
 const seq=[1,0,1,2,1,2,1,0,1],k=seq[v],names=['正面 H','空白 O','反面 T'],x=i=>105+205*i;
 let s='';
 for(let j=0;j<2;j++)for(let a of [-1,1]){
  let u=x(j)+39,b=x(j+1)-39,y=48+a*8,e=a>0?b:u;
  s+=line(u,y,b,y,blue,2)+line(e-a*8,y-4,e,y,blue,2)+line(e-a*8,y+4,e,y,blue,2);
 }
 for(let i=0;i<3;i++)s+=dot(x(i),48,i===k?gold:blue,i===k?29:23)+txt(x(i),55,'HOT'[i],'white','middle',21)+txt(x(i),105,names[i],i===k?gold:gray,'middle',18);
 for(let i=0;i<seq.length;i++)s+=txt(118+48*i,140,'HOT'[seq[i]],i==v?gold:blue,'middle',i==v?23:16)
 get('star').innerHTML=s;o.textContent='第 '+v+' 步'
 get('starinfo').textContent='当前是'+names[k]+'。'+(k==1?'下一步可去左边或右边，各有一半机会。':'下一步只能回到空白。')+'下方字母由外部读者记下。'
});
bind('power',(v,o)=>{
 let a=v/10;o.textContent=a.toFixed(1)
 rail('tail',a,.1,1.8,1,'平均最后跳时无穷','平均最后跳时有限')
 get('tailinfo').textContent='a = '+a.toFixed(1)+' 时，平均最后跳时'+(v<=10?'无穷':'有限')+'，平均跳数'+(v<=5?'无穷':'有限')+'。每个参数值下，系统都几乎必然停在 C。'
})
function poisson(n){
 let p=Math.exp(-n)
 if(n>100){
   let lp=-n;
   for(let k=1;k<=n;k++)lp+=Math.log(n/k);
   p=Math.exp(lp)
 }else for(let k=1;k<=n;k++)p*=n/k;
 let probs=[p],a=p,b=p;
 for(let k=1;k<=8;k++){
  if(k<=n){a*=(n-k+1)/n;probs.push(a)}
  b*=n/(n+k);probs.push(b)
 }
 return probs.sort((a,b)=>b-a).slice(0,8).reduce((a,b)=>a+b,0)
}
bind('flips',(v,o)=>{
 let n=10**v,s='';
 for(let k=0;k<5;k++){
  let x=74+116*k,f=poisson(10**k),c=k==v?gold:blue
  s+=line(x,117,x,117-79*f,c,47)+txt(x,107-79*f,pct(f,2),c,'middle',17)+txt(x,141,10**k,gray,'middle',17)
 }
 get('counts').innerHTML=s;o.textContent=n.toLocaleString('en-US');get('countsinfo').textContent='横轴为期望次数。均值为 '+n+'，即使事先告诉解码器观察了多久，猜对精确次数的概率上限也只有约 '+pct(poisson(n),2)+'。'
});
bind('expo',(v,o)=>{
 let q=v/10;rail('mix',q,.1,1.8,.5,'可行','小能隙处接触不足')
 o.textContent=q.toFixed(1);get('mixinfo').textContent='不另加时间衰减，2q = '+(2*q).toFixed(1)+'。'+(v<=5?'在这个理想模型里，有限电池可支持无限轮。':'即使允许无限等待，目标误差也无法一直缩小。')
});
bind('arrive',(v,o)=>{
 const a=v/10;rail('buffer',a,1,6,4,'需无限能量','存在有限预算')
 o.textContent=a.toFixed(1);get('bufferinfo').textContent='a = '+a.toFixed(1)+'，aq = '+(a/2).toFixed(2)+'。'+(v<=20?'两笔成本都发散。':v<=40?'背景温度这一笔可以求和，但散热窗口仍然太短。':'两笔成本都能求和。')
});
