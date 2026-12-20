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

function paint(){
 let s='',x0=147,x1=464;
 for(let j of [x0,x1]){
  for(let i=-2;i<=2;i++)s+=line(j+48*i,25,j+48*i,159);
  for(let i=0;i<5;i++)s+=line(j-118,31+i*30,j+118,31+i*30);
  s+=line(j-47,20,j-47,160,blue,2.5)+line(j+49,20,j+49,160,green,2.5,'4 3');
 }
 s+=line(307,13,307,181,'#afc8c6')+txt(x0,15,'单个事件',blue)+txt(x1,15,'一对事件',blue);
 for(const [j,dy] of [[100,0],[196,-37],[417,0],[513,-37]]){
  s+=dot(j,131+dy,gold,6);
  if(j>300)s+=dot(j,71+dy,gold,6)+line(j,73+dy,j,129+dy,gold,2.6)+txt(j+13,106+dy,'L',gold,'start',17);
 }
 for(const j of [100,417])s+=line(j+10,126,j+85,98,gold,1.7,'3 4');
 s+=txt(147,183,'平移后，周围仍然一样',gray)+txt(464,183,'两端一起平移，间隔保持 L',gray);
 get('pair').innerHTML=s;
}
function echo(){
 let t=+get('age').value,v=2*t,x=k=>128+11.5*k,s='';
 for(let j of [0,10,20,30,40])s+=line(x(j),16,x(j),113)+txt(x(j),135,j);
 for(let [k,i,name,c] of [[12,39,'实验时长',blue],[v,87,'首束回光',gold]]){
  s+=txt(12,i+6,name,c,'start',16)+line(x(0),i,x(k),i,c,9)+dot(x(k),i,c,7)+txt(x(k)+10,i+5,k,c,'start');
 }
 s+=line(x(12),20,x(12),111,blue,1.6,'5 4');get('echo').innerHTML=s;
 get('ageout').textContent=t;get('echoinfo').textContent='在年龄 '+t+' 时发光，需等待 '+v+' 个时间单位。实验只持续 12 个单位，'+(v>12?'还差 '+(v-12)+' 个单位才能收到第一束光。':v==12?'刚好在截止时收到。':'能收到回光。');
}
function slab(){
 let t=+get('edge').value/1000,x=v=>53+531*v,y=v=>154-19.5*v,f=v=>-Math.log1p(-v),g=v=>Math.log1p(v);
 let s=axis([0,.25,.5,.75,1],[0,2,4,6],x,y,0,1,0,7);
 s+=line(x(t),y(0),x(t),y(7),gray,1.3,'3 3');
 for(let [h,c] of [[f,blue],[g,gold]])s+=path(Array.from({length:1000},(_,i)=>[x(i/1000),y(h(i/1000))]),c)+dot(x(t),y(h(t)),c,5.6);
 s+=txt(73,39,'膨胀一侧',blue,'start',16)+txt(73,70,'收缩一侧',gold,'start',16)+txt(607,175,'t');
 get('slab').innerHTML=s;get('edgeout').textContent=t.toFixed(3);
 get('slabinfo').textContent='同样到 t = '+t.toFixed(3)+'，膨胀一侧积累 '+f(t).toFixed(4)+'，收缩一侧积累 '+g(t).toFixed(4)+'。后者的上限约为 0.6931。';
}
function solve(T){
 if(T==1)return {D:0,m:1,x:r=>r,F:r=>1};
 let high=T>1,c=high?Math.cosh:Math.cos,s=high?Math.sinh:Math.sin,t=high?Math.tanh:Math.tan;
 let lo=0,hi=high?8:Math.PI/2;
 for(let j=0;j<65;j++){
  let u=(lo+hi)/2,r=2*u/(t(u)+u/c(u)**2);
  if(high?r<T:r>T)lo=u;else hi=u;
 }
 let u=(lo+hi)/2,m=1/c(u)**2,D=4*(high?1-m-(m*u)**2:(m*u)**2-(m-1));
 return {D,m,x:r=>T*m*(r/2+(s((4*r-2)*u)+s(2*u))/(8*u)),F:r=>m*c((2*r-1)*u)**2};
}
function cost(){
 let T=+get('duration').value/10,o=solve(T),M=Math.max(1.15,o.m*1.12),x=r=>42+218*r,y=v=>151-116*v/M;
 let u=t=>344+(t-.5)*46,v=d=>151-120*Math.log1p(d)/Math.log(17);
 let s=axis([0,.5,1],[0,1],x,y,0,1,0,M)+axis([1,2,3,4,5,6],[0,1,4,12],u,v,.5,6,0,12);
 s+=txt(149,18,'时间剖面  f(x)',blue,'middle',16)+txt(470,18,'最小代价  D∗(T)',gold,'middle',16);
 s+=line(u(.5),v(4),u(6),v(4),gray,1.4,'4 3');
 s+=path(Array.from({length:201},(_,i)=>[x(o.x(i/200)),y(o.F(i/200))]),blue)+dot(x(.5),y(o.m),blue,5);
 s+=path(Array.from({length:221},(_,i)=>[u(.5+i/40),v(solve(.5+i/40).D)]),gold)+dot(u(T),v(o.D),gold,5.5);
 get('bound').innerHTML=s;get('dout').textContent=T.toFixed(1);
 get('dinfo').textContent='累积时长为原来的 '+T.toFixed(1)+' 倍，中点 f = '+o.m.toFixed(4)+'，D 的下确界为 '+o.D.toFixed(5)+'。右图纵轴按 ln(1+D) 缩放。';
}
function sizeplot(){
 let t=+get('ratio').value/10,x=a=>47+(a-1)*60,y=a=>113-a*67,h=a=>4*Math.PI/9*(1-4/a**3+3/a**4);
 let s=axis([1,2,3,4,5,6,7,8,9,10],[0,.5,1],x,y,1,10,0,1.5)+line(x(1),y(4*Math.PI/9),x(10),y(4*Math.PI/9),gray,1.3,'3 4');
 s+=path(Array.from({length:301},(_,i)=>[x(1+i*.03),y(h(1+i*.03))]),green)+dot(x(t),y(h(t)),gold,6);
 s+=txt(61,13,'极限  4π / 9',gray,'start')+txt(607,134,'T');
 get('sizeplot').innerHTML=s;get('rout').textContent=t.toFixed(1);
 get('rinfo').textContent='时长放大 '+t.toFixed(1)+' 倍时，E / ρ² 至少为 '+(Math.floor(1e4*h(t))/1e4).toFixed(4)+'。虚线标出这条下界的极限。';
}
function before(){
 const T=+get('horizon').value,x=t=>56+5.23*t,y=r=>122-Math.log(r)/Math.log(10)*46-14;
 let s=axis([0,20,40,60,80,100],[.5,1,2,5,10,50],x,y,0,100,.5,50);
 let lo=t=>.99/(1.01+.01*t),hi=t=>1.01/(.99-.01*t);
 s+=line(x(99),y(.5),x(99),y(65),gray,1.2,'3 3');
 s+=line(x(T),y(.5),x(T),y(65),gray,1.5);
 s+=path(Array.from({length:101},(_,j)=>[x(j),y(lo(j))]),blue);
 s+=path(Array.from({length:197},(_,j)=>[x(j/2),y(hi(j/2))]),gold);
 s+=txt(79,34,'上界',gold,'start')+txt(79,65,'下界',blue,'start')+txt(606,142,'T');
 s+=dot(x(T),y(lo(T)),blue,5);
 if(T<99)s+=dot(x(T),y(hi(T)),gold,5);
 get('future').innerHTML=s;get('hout').textContent=T;
 get('hinfo').textContent='往前 '+T+' 个单位，时长比下界约 '+lo(T).toFixed(3)+'，'+(T<99?'上界约 '+hi(T).toFixed(3)+'。':'已经没有有限的统一上界。')+'纵轴采用对数刻度。';
}
before();get('horizon').addEventListener('input',before);
paint();
for(let [id,fn] of [['age',echo],['edge',slab],['duration',cost],['ratio',sizeplot]]){get(id).addEventListener('input',fn);fn();}

