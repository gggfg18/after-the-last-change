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

bind('delay',(k,out)=>{
 const r=k/10,x=t=>85+36*t;
 label(r.toFixed(1)+' 秒',out)
 let z=line(x(10),16,x(10),135,gold,1.4,'3 4')+txt(x(10),12,'第 10 秒',gold);
 for(let i=1;i<=2;i++){
  const y=i==1?51:108,t=i+r,c=t>=10?gold:blue;
  z+=txt(6,y+5,'起点 '+i,gray,'start',16)+line(x(0),y,x(12),y,grid,2)+line(x(i),y,x(t),y,c,4)+dot(x(i),y,gray,5)+dot(x(t),y,c,7)+txt(591,y+5,t.toFixed(1)+' 秒',c,'end',16)
  z+='<circle cx="610" cy="'+y+'" r="9" fill="'+(t>=10?'#eeb633':'#293c50')+'" stroke="#a6906e"/>';
 }
 for(let v=0;v<=12;v+=2) z+=txt(x(v),154,v)
 fig(z,'lamp',r<8?'灯还没有亮。两边都是黑的。':r>=9?'两边都亮了。只看这一次，又分不出来了。':'一边仍然黑着，另一边已经亮了。相同的后续等待揭示了差别。')
})
bind('epsilon',(k,out)=>{
 const e=k/1000,a=n=>Math.min(1,e*n),b=n=>Math.min(1,e*n+2**(1-n));
 let n=0;
 if(k)while(b(n+1)<=b(n)&&n<14){n++;if(n>=2&&e>=2**(-n))break}
 label((k/10).toFixed(1)+' 个百分点',out)
 const count=k?n:14
 let msg=k?'最优折半 '+n+' 次。最大概率差 '+(100*b(n)).toFixed(4)+' 个百分点，正确率上限 '+pct((1+b(n))/2,5)+'。':'误差为零。可以无限次折半，极限正确率为 50%。图中只显示前 14 次。'
 graph('bound',[0,2,4,6,8,10,12,14],[0,.25,.5,.75,1],0,14,0,1.02,[[a,gold,1,'points'],[b,blue,1,'points']],count,msg,v=>Math.round(v*100)+'%')
})
let z=''
for(let row=0;row<3;row++){
 let y=30+row*54
 z+=txt(4,y+5,['始终可分','按周期重复','从此合并'][row],gray,'start',18)+line(137,y,588,y,grid,2)
 for(let k=0;k<8;k++){
  let j=(row===1&&k>=2?2+(k-2)%3:row===2&&k>=2?2:k),x=140+63*k;
  z+=dot(x,y,j<2?gray:[blue,green,gold,'#5b5285','#733456','#4f6435'][j-2],17)+txt(x,y+6,'ABCDEFGH'[j],'white','middle',17);
 }
}
get('modes').innerHTML='<svg viewBox="0 0 620 168" role="img" aria-label="三种可能依次是 ABCDEFGH、ABCDECDE、ABCCCCCC">'+z+'</svg><p class="note">同一行相同字母表示所有允许检验都分不开。图只抽取若干时刻。</p>'
