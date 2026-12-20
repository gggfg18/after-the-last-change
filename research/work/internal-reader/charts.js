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

bind('threshold',(n,o)=>{
 let p=[Math.exp(-10)],P=Array(82).fill(0)
 for(let i=1;i<=80;i++)p[i]=p[i-1]*10/i
 for(let i=80;i>=0;i--)P[i]=P[i+1]+p[i]
 label('第 '+n+' 次',o)
 const x=i=>45+22.75*i,y=t=>137-790*t
 let s=''
 for(let t of [0,.05,.10,.15])s+=line(53,y(t),609,y(t))+txt(45,y(t)+5,pct(t,0),gray,'end')
 for(let j=1;j<=24;j++){
 s+=line(x(j),y(0),x(j),y(p[j]),j==n?gold:'#427e98',15)
 if(j==1||j%3==0)s+=txt(x(j),159,j,j==n?gold:gray)
 }
 fig(s,'chance','第 '+n+' 次才报，交卷且正确的概率是 '+pct(p[n],n>=20?5:2)+'。能交卷的有 '+pct(P[n],n>=20?5:2)+'，在这些报告中，'+pct(p[n]/P[n],2)+' 判断正确。')
})
bind('target',(n,o)=>{
 const values=t=>{
 const z=t/100,M=-2*Math.log(z),a=z*(1-Math.sqrt(z))/2.879804914864508,del=a/M
 return [-Math.log1p(-Math.LN2/M)/del/Math.LN10,z*z+a*2.879804914864508+a*a/Math.E/((1+del)*(1+2*del))]
 }
 label(n+'%',o)
 let x=i=>52+(i-2)*67,y=t=>138-1.94*t
 let s=axis([2,3,4,5,6,7,8,9,10],[0,20,40,60],x,y,2,10,0,60)
 s+=path(seq(300,u=>[x(2+8*u),y(values(2+8*u)[0])]),blue)
 const [m,e]=values(n)
 s+=dot(x(n),y(m),gold,6)+txt(586,24,'横轴为设计误差参数（%）',gray,'end')
 fig(s,'wait','失败概率上界向上取整为 '+(Math.ceil(e*10000)/100).toFixed(2)+'%。等到首报的中位数约为 '+(10**(m-Math.floor(m))).toFixed(2)+' × 10 的 '+Math.floor(m)+' 次方个模型时间单位。')
})
bind('ratio',(k,o)=>{
 label(k+' 倍',o)
 const x=i=>60+(i-1)*75,y=t=>137-116*t,F=i=>1/(1+Math.log(i))
 let s=axis([1,2,3,4,5,6,7,8],[0,.25,.5,.75,1],x,y,1,8,0,1,z=>pct(z,0))
 s+=path(seq(270,u=>[x(1+7*u),y(F(1+7*u))]),blue)+dot(x(k),y(F(k)),gold,6)+txt(582,27,'横轴为窗口两端的比',gray,'end')
 fig(s,'range','κ = '+k+'。可逼近的指数上限是知道准确年龄时的 '+pct(F(k),2)+'。报告比例和初态能量上限保持相同。')
})
bind('cut',(n,o)=>{
 const f=t=>.5-Math.atan(t)/Math.PI
 label(n+'',o)
 plot('cauchy',[0,5,10,15,20],[0,.1,.2,.3,.4,.5],20,.5,[[f,blue]],n,'截点为 '+(n==0?'0':n+'a')+'。最后一次在截点之后的概率为 '+pct(f(n),3)+'，在此前或恰好在此刻的概率为 '+pct(1-f(n),3)+'。',t=>pct(t,0),txt(585,29,'尚未发生的概率',blue,'end',17))
})
bind('slices',(k,o)=>{
 const n=2**k,F=i=>(1-Math.cos(Math.PI/2**i)**(2**i))/2
 label(n+' 段',o)
 const x=i=>66+i*86,y=p=>134-108*p
 let s=''
 for(const p of [0,.25,.5,.75,1])s+=line(58,y(p),590,y(p))+txt(48,y(p)+5,pct(p,0),gray,'end',14)
 s+=line(66,y(1),582,y(1),gold,2.5,'7 4')+txt(573,17,'只测首尾',gold,'end',16)
 s+=path(Array.from({length:7},(_,i)=>[x(i),y(F(i))]),blue)
 for(let i=0;i<=6;i++){
  s+=txt(x(i),157,2**i+' 段',i===k?blue:gray,'middle',15)
  s+=dot(x(i),y(F(i)),blue,i===k?7:4)
 }
 s+=txt(340,66,'每个分点都测',blue,'start',17)
 fig(s,'finer','分成 '+n+' 段，共测 '+(n+1)+' 眼。首尾不同的概率为 '+pct(F(k),2)+'。'+(n===1?'这时还没有加测。':'若只测首尾，这个概率仍是 100%。'))
})
bind('startcell',(j,o)=>{
 label('第 '+j+' 格',o)
 const pos=(k,r)=>[99+r*Math.sin((k+.5)*Math.PI/6),84-r*Math.cos((k+.5)*Math.PI/6)]
 const on=k=>k%12<6,ink=k=>on(k)?gold:blue,word=k=>on(k)?'亮':'暗'
 const change=6-j%6
 let s=''
 for(let i=0;i<12;i++){
  s+=line(...pos(i,54),...pos(i+1,54),grid,2)+txt(pos(i,73)[0],pos(i,73)[1]+5,i,ink(i),'middle',15)
 }
 for(let i=0;i<6;i++)s+=line(...pos(j+i,54),...pos(j+i+1,54),green,4)
 for(let i=0;i<12;i++)s+=dot(...pos(i,54),ink(i),6)
 const start=pos(j,54),end=pos(j+6,54)
 s+='<circle cx="'+start[0]+'" cy="'+start[1]+'" r="10" fill="none" stroke="'+gray+'" stroke-width="2"/>'
 s+='<rect x="'+(end[0]-9)+'" y="'+(end[1]-9)+'" width="18" height="18" fill="none" stroke="'+gray+'" stroke-width="2"/>'
 s+=txt(99,80,'顺时针',gray,'middle',15)+txt(99,101,'走六步',green,'middle',15)
 s+=txt(210,25,'○ 起点 '+j+'　□ 终点 '+((j+6)%12),gray,'start',17)
 for(let i=0;i<7;i++){
  const a=228+i*58
  s+=txt(a,60,i?'第'+i+'步':'起点',gray,'middle',14)+line(a,73,a,111,ink(i+j),42)+txt(a,99,word(i+j),'#fffefa','middle',20)
 }
 const c=228+(change-.5)*58
 s+=line(c,70,c,119,green,3)+txt(402,149,'第 '+change+' 步切换',green,'middle',19)
 fig(s,'halfring','从第 '+j+' 格出发，第 '+change+' 步由'+word(j)+'变'+word(j+6)+'。终点是第 '+((j+6)%12)+' 格。把起点移到对面，切换时间不变，方向反过来。')
})
bind('readbudget',(i,o)=>{
 // I17–I18，取 128 级截断，以半个能隙为步长。数值为百分比。
 const full=[12.5,37.44,48.87,57.23,63.75,68.96,73.20,76.68,79.57,81.99,84.02,85.74,87.21,88.48,89.57,90.52,91.35][i]
 const slot=[25,48.02,57.63,64.52,69.84,74.09,77.53,80.37,82.72,84.70,86.36,87.78,89.00,90.05,90.96,91.75,92.45][i]
 const x=t=>131+t*4.53
 label(i/2+' Δ',o)
 let s=''
 for(const t of [0,25,50,75,100])s+=line(x(t),27,x(t),138)+txt(x(t),157,t+'%',gray,'middle',15)
 for(const [y,p,b,name,color] of [[53,full,12.5,'猜完整历史',blue],[111,slot,25,'只猜切换格',gold]]){
  s+=txt(116,y+6,name,color,'end',17)+line(x(0),y,x(100),y,'#d6e4e6',32)+line(x(0),y,x(p),y,color,32)
  s+=line(x(b),y-21,x(b),y+21,gray,1.7,'4 3')
  s+=txt(x(p)+(p<72?9:-10),y+6,p.toFixed(2)+'%',p<72?color:'#fffefa',p<72?'start':'end',17)
 }
 s+=txt(580,18,'虚线标出盲猜的正确率',gray,'end',15)
 fig(s,'ringread','预算 '+i/2+' Δ。猜对完整历史的概率约为 '+full.toFixed(2)+'%，只猜切换格约为 '+slot.toFixed(2)+'%。'+(i?'两条横条各用自己的最优参照。':'没有能量预算时，两项都只能盲猜。'))
})
