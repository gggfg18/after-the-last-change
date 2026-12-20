'use strict';
const {rows,noise}=@@DATA@@;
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
const hC=t=>[2,2+1/Math.sinh(t)**2,2+1.5/Math.sinh(t/2)**2];
function three(){
 let T=+get('time').value,x=t=>63+(t-1)*102,y=q=>138-18*(q-2);
 let s=axis([],[2,4,6,8],x,y,1,6,2,8)+txt(56,16,'R / 6h²',gray,'middle',14);
 let cs=[blue,green,gold];
 [[285,'甲   德西特'],[385,'乙   热态'],[481,'丙   真空']].forEach(([a,n],i)=>s+=txt(a,18,n,cs[i]));
 s+=line(x(T),25,x(T),207,gray,1.2,'4 4');
 for(let i=2;i>=0;i--)s+=path(Array.from({length:251},(_,j)=>[x(1+j/50),y(hC(1+j/50)[i])]),cs[i]);
 for(let i of [2,1,0])s+=dot(x(T),y(hC(T)[i]),cs[i],5-i*.25);
 s+=line(63,192,573,192,blue,3)+txt(61,175,'Q / h²',gray,'middle',14)+txt(49,198,'.921',gray,'end',14)+txt(343,181,'甲、乙、丙完全重合',blue)+dot(x(T),192,gold,5);
 for(let t=1;t<=6;t++)s+=txt(x(t),226,t);s+=txt(601,226,'ht');
 get('three').innerHTML=s;get('moment').innerText=T.toFixed(2);
 get('curves').innerText='当 ht = '+T.toFixed(2)+'，三个宇宙的 R/(6h²) 分别为 '+hC(T).map(n=>n.toFixed(5)).join('、')+'。';
}
const pct=x=>(x*100).toFixed(6)+'%';
function counts(){
 let k=+get('row').value,r=rows[k],x=t=>50+113*(t-1.5),y=u=>127-12.5*(u-6);
 let s=axis([1.5,2,2.5,3,3.5,4,4.5,5,6],[6,8,10,12,14],x,y,1.5,6,6,14);
 s+=txt(588,148,'hT')+path(rows.map(a=>[x(a.T),y(Math.log10(a.n))]),blue);
 rows.forEach((a,i)=>s+=dot(x(a.T),y(Math.log10(a.n)),i==k?gold:blue,i==k?6:4));
 s+=txt(68,25,'约 '+r.n.toExponential(2).replace('e+',' × 10').replace(/(?<=10)\d+$/,v=>[...v].map(j=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[+j]).join(''))+' 份',gold,'start',17);
 get('cost').innerHTML=s;get('picked').innerText=r.T.toFixed(1);
 get('expense').innerText='hT = '+r.T.toFixed(1)+'，单窗正确率 '+pct(r.PC)+'。同方向任意窗组的上界为 '+(Math.ceil((.5+r.bound)*1e8)/1e6).toFixed(6)+'%。';
 document.querySelectorAll('#numbers tbody tr').forEach((e,j)=>e.classList.toggle('hi',j==k));
}
function limits(){
 let p=+get('error').value,k=Math.round((p+8)*4),x=t=>57+62.5*(t+8),y=a=>126-202*(a-.5);
 let s=axis([-8,-7,-6,-5,-4,-3,-2,-1,0],[.5,.75,1],x,y,-8,0,.5,1,t=>(100*t)+'%')+line(x(p),16,x(p),126,gray,1.2,'4 4');
 let cs=[green,gold,blue];
 noise.forEach((a,i)=>{
   s+=path(a.p.map((v,j)=>[x(-8+j/4),y(v)]),cs[i])+dot(x(p),y(a.p[k]),cs[i],4.7);
   s+=txt(320+i*91,15,'hT = '+a.T,cs[i]);
 });
 s+=txt(586,148,'lg σ');get('noise').innerHTML=s;
 get('epsilon').innerText=p.toFixed(2);
 get('comparison').innerText='σ = '+Math.pow(10,p).toExponential(2)+' 时，按图例顺序，单次正确率为 '+noise.map(a=>(100*a.p[k]).toFixed(3)+'%').join('、')+'。';
}
for(let [id,fn] of [['time',three],['row',counts],['error',limits]]){get(id).addEventListener('input',fn);fn();}

