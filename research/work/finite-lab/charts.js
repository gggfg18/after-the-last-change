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

const radius=x=>x<=0?1:x>=64?0:-Math.expm1(1-(64/x)**2)
bind('when',(n,o)=>{
 label(n+' 单位',o)
 const x=t=>52+t*3.36,y=b=>137-104*b
 let s=axis([0,32,64,96,128,160],[0,.5,1],x,y,0,160,0,1)+line(x(0),y(1),x(160),y(1),green,3)
 s+=txt(x(160),21,'永远静止 →',green,'end')+line(x(n),y(1),x(n),137,gray,1,'4 4')
 s+=line(x(0),y(1)+1,x(n),y(1)+1,gold,2,'3 5')+path(seq(220,u=>[x(n+64*u),y(radius(64*u))]),gold)+dot(x(n),y(1),gold,5)
 s+=txt(x(n)+7,65,'启动 '+n,gold,'start')+txt(x(n+64)-14,119,'终点 '+(n+64),gold,'end')+'<circle cx="'+x(n+64)+'" cy="137" r="5" fill="white" stroke="'+gold+'" stroke-width="2.5"/>'
 fig(s,'fork','在第 '+n+' 个单位以前，两条历史一致。收缩的那条在第 '+(n+64)+' 个单位到达边界。另一条可以永远延续。')
})
bind('close',(v,o)=>{
 label((v/100).toFixed(2),o)
 const f=d=>-100/(d*Math.LN10),x=k=>60+65*(9-k),y=z=>16-2.76*z
 let s=axis([],[-40,-30,-20,-10,0],x,y,9,1,-45,0)+path(seq(260,u=>[x(9-8*u),y(f(9-8*u))]),blue)
 for(let k=1;k<=9;k+=2)s+=txt(x(k),161,(-k/100).toFixed(2))
 s+=dot(x(v),y(f(v)),gold,6)
 fig(s,'last','日期为 −'+(v/100).toFixed(2)+' 时，z 约为 10 的 '+f(v).toFixed(2)+' 次方。再小的正数也和零有区别。')
})
const wait=p=>64/(p-1)
bind('power',(p,o)=>{
 label(p.toFixed(2),o)
 const x=k=>60+525*(k-1),y=t=>138-119*t/640
 let s=axis([1,1.2,1.4,1.6,1.8,2],[0,160,320,480,640],x,y,1,2,0,640)+path(seq(240,u=>[x(1.1+.9*u),y(wait(1.1+.9*u))]),blue)
 s+=line(x(p),18,x(p),138,gray,1,'4 3')+dot(x(p),y(Math.min(640,wait(p))),gold,6)
 s+=txt(x(1.19),40,'左端超过图示范围',gray,'start')
 fig(s,'start',p===1?'p = 1，无法从零出发。':'p = '+p.toFixed(2)+'。若启动，从启动到终点为 '+Number(wait(p).toFixed(2))+' 个单位。等待多久才启动仍然未定。')
})
const ratio=q=>2**(1-q/2)
bind('response',(q,o)=>{
 label(q.toFixed(2),o)
 let r=ratio(q),m=Math.max(1,r**7),x=k=>64+72*k,y=t=>136-t*111/m
 let s=axis([],[],x,y,0,7,0,m)+line(32,136,605,136)+line(32,y(1),605,y(1),gray,1,'4 4')
 for(let j=0;j<=7;j++){
  let t=r**j
  s+='<rect x="'+(x(j)-21)+'" width="42" y="'+y(t)+'" height="'+(136-y(t))+'" fill="'+(q>2?gold:green)+'" rx="3"/>'+txt(x(j),y(t)-7,Number(t.toFixed(2)))+txt(x(j),158,'第 '+(j+1)+' 段')
 }
 fig(s,'layers','相邻两段的比值为 '+r.toFixed(3)+'。'+(q<=2?'下界总和发散，无法从零启动。':'下界总和有限。正文另给出了能从零启动的例子。'))
})
const tail=t=>t===0?1/32:radius(64-t)/t
bind('tail',(t,o)=>{
 label(t.toFixed(2),o)
 const x=k=>59+531*k/32,y=v=>138-120*(v-.028)/.015
 let s=axis([0,8,16,24,32],[.028,.032,.036,.04],x,y,0,32,.028,.043)+path(seq(310,u=>[x(u*32),y(tail(u*32))]),blue)+line(x(0),y(1/32),x(32),y(1/32),gold,1.6,'4 4')
 s+=dot(x(t),y(tail(t)),gold,6)+txt(194,128,'极限为 1/32',gold)
 fig(s,'end','还剩 '+t.toFixed(2)+' 个单位，半径与剩余时间之比为 '+tail(t).toFixed(5)+'。往左靠近终点，这个比值趋于 0.03125。')
})
const pi=Math.PI,vol=s=>s<=pi?pi*(s*s-Math.sin(s)**2):2*pi*pi*(s-pi/2)
bind('date',(s,o)=>{
 label(s.toFixed(1),o)
 plot('cone',[0,2,4,6,8],[0,40,80,120],8,132,[[vol,green]],s,'静止后第 '+s.toFixed(1)+' 个单位，过去四体积约 '+vol(s).toFixed(3)+'。'+(s<pi?'最早切片上仍有部分空间来不及影响此处。':'在最早的切片上，光已来得及从对跖点抵达。'),String,line(57+535*pi/8,20,57+535*pi/8,139,gold,1.5,'4 4')+txt(280,38,'π 以后斜率恒定',gold,'start'))
})
