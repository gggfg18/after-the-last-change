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



bind('checked',(v,o)=>{
label(v+' 步',o);let s=''
for(let j=0;j<2;j++){s+=txt(6,48+67*j,j?'延迟亮起':'一直不亮',gray,'start',17)
for(let i=1;i<=10;i++){
let x=65+52*i,c=i>v?'#c5d5d3':i===8&&j?gold:blue
s+=dot(x,42+67*j,c,15)+txt(x,48+67*j,i<=v?(i===8&&j?'亮':'暗'):'？',i<=v?'white':gray,'middle',16)
if(j)s+=txt(x,150,i)
}}
fig(s,'lamps',v<8?'到第 '+v+' 步，两份记录仍然完全相同。灰色格还没有查。':'第八步出现第一处差别。后来再变暗也抹不掉已保存的区别。')
})
bind('pieces',(n,o)=>{
label(n+' 次',o)
plot('limits',[1,10,20,30,40,50],[0,.25,.5,.75,1],50,1,[[v=>1/Math.max(v,1),green]],n,'甲的最大允许长度为乙的 1/'+n+'，即 '+pct(1/n,2)+'。有限的上界依然大于零。')
})
bind('mix',(v,o)=>{
let q=.5**v,f=(1+q)/2,g=1-f;label(v+' 次',o)
let s=''
for(let [i,p,c] of [[0,f,blue],[1,g,gold]]){
let y=33+61*i;s+=txt(3,y+6,i?'准备乙':'准备甲',gray,'start',17)+line(91,y,513,y,'#cfdeda',22)+line(91,y,91+422*p,y,c,22)+txt(535,y+6,pct(p,2),c,'start',17)
}
s+=line(91+422*g,135,91+422*f,135,green,3)+dot(91+422*g,135,green,5)+dot(91+422*f,135,green,5)
fig(s,'contrast','对比度是 '+(v?'1/'+(2**v):'1')+'。用对比度减半作一个单位，算出的长度为 '+v+'。')
})
bind('stage',(v,o)=>{
let a=x=>Math.max(1-x,0),b=x=>Math.min(1,2-x);label(v<10?'第一段':v===10?'分界点':'第二段',o)
plot('stages',[0,.5,1,1.5,2],[0,.5,1],2,1,[[a,blue],[b,gold]],v/10,'蓝线，甲和乙的区别剩 '+pct(a(v/10),0)+'。橙线，这一组和丙的区别剩 '+pct(b(v/10),0)+'。',String,line(324,16,324,139,gray,1,'4 5'))
})
bind('factor',(n,o)=>{
let m=2*n,z=10/m,s='';label('m = '+m,o)
for(let [k,c,z0] of [[0,blue,z],[1,gold,10-z]]){
let y=35+k*74;s+=txt(0,y+5,k?'乙':'甲',gray,'start',18)+line(42,y,587,y,c,2)
for(let [i,t] of [0,z0,10,10+z0,20].entries()){
let x=42+545*t/20;s+=dot(x,y,c,6)+txt(x,y+(i%2?-13:26),(i%4)+' 号',c,'middle',16)
}}
fig(s,'dial','从 0 到 1，甲用 '+(+z.toFixed(3))+' 秒，乙用 '+(+(10-z).toFixed(3))+' 秒。乙是甲的 '+(m-1)+' 倍。')
})
bind('height',(v,o)=>{
let y=x=>136-v*2.9*(1-x*x);label(v+' 厘米',o)
let s=line(37,136,585,136)+line(310,136,310,y(0),gold,2,'5 4')+path(seq(140,u=>[57+506*u,y(2*u-1)]),green)
for(let i=-1;i<2;i++)s+=dot(310+253*i,y(i),i===0?gold:green,6)+txt(310+253*i,160,i+' 米')
fig(s,'arc','用时 '+(2*Math.sqrt(v/500)).toFixed(3)+' 秒。图中纵向放大，横向间距不变。')
})
bind('portion',(v,o)=>{
let t=v/12,F=z=>2/Math.sqrt(3)*Math.exp(-Math.PI*Math.sqrt(3)*z)*Math.abs(Math.sin(Math.PI*z))
label(v===2?'六分之一':v===12?'第一次重合':v+'/12',o)
plot('ring',[0,.5,1,1.5,2],[0,.08,.16,.24],2,.24,[[F,blue]],t,'当前总变差为 '+pct(F(t),2)+'。两方向事先各占一半时，单次最优正确率为 '+pct((1+F(t))/2,2)+'。',n=>pct(n,0),dot(57+535/12,139-121*F(1/6)/.24,gold,5)+txt(128,25,'最佳点',gold,'start',16))
})
bind('odds',(v,o)=>{
 const p=v/12,q=1/3,R=2*v/(12-v);label(pct(p),o);let s=''
 for(const [i,l,h] of [[0,'甲和白',p],[1,'乙和白',q]]){
 const y=36+i*69
 s+=txt(2,y+6,l,gray,'start',17)+line(90,y,563,y,gold,27)+line(90,y,90+473*h,y,blue,27)
 s+=txt(90+236.5*h,y+5,+(12*h).toFixed(3),'white','middle',16)+txt(90+236.5*(1+h),y+5,+(12*(1-h)).toFixed(3),'white','middle',16)
 }
 s+=txt(160,153,'蓝色　第一样先动',blue,'middle',16)+txt(455,153,'橙色　第二样先动',gold,'middle',16)
 fig(s,'race','按十二份画出概率。甲的速率是乙的 '+(+R.toFixed(3))+' 倍。平均等待是乙的 '+(+(1/R).toFixed(3))+' 倍。')
})
