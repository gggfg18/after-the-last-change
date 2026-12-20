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


const seq=(n,f)=>Array.from({length:n+1},(_,i)=>f(i/n)),numer=n=>n>=.001?n.toFixed(5):n.toExponential(3).replace('e-',' × 10^−');
bind('halves',(n,o)=>{
 let x=u=>49+532*u,y=u=>159-140*u,s=axis([0,.25,.5,.75,1],[0,.5,1],x,y,0,1,0,1);
 s+=line(x(0),y(0),x(0),y(1))+path(seq(120,u=>[x(u),y(u*u)]),blue);
 s+=txt(95,35,'v = u²',blue,'start',21)+txt(96,72,'已过 '+(n*Math.log(2)).toFixed(4)+' 个时间单位',gray,'start',18);
 for(let i=0;i<=n;i++)s+=dot(x(.5**i),y(.25**i),i===n?gold:green,i===n?7:5);
 label(n+' 次',o);fig(s,'arc','橙点的横坐标为 '+numer(.5**n)+'。要让它再减半，仍然需要约 0.6931 个时间单位。')
});
function z(s,m,a){
 let sum=1,term=1;
 for(let j=1;j<=16;j++){let p=a+2*j;term*=-m*s*s/p/(p-.5);sum+=term}
 return sum*s**a
}
const ratio=s=>z(s,12,.5)/z(s,7,0);
function remain(n){
 let lo=0,hi=.1;
 for(let i=0;i<95;i++){let m=(lo+hi)/2;if(ratio(m)/ratio(.1)>.5**n)hi=m;else lo=m}
 return (lo+hi)/2
}
bind('paircount',(n,o)=>{
 let a=n*Math.log(2),b=remain(n),x=v=>35+262*v/12,y=v=>126-91*v;
 let s=txt(164,22,'膨胀 · 已过时长',blue,'middle',18)+txt(463,22,'收缩 · 已过时长',gold,'middle',18);
 [0,.5,1].forEach(v=>{s+=line(35,y(v),297,y(v))+line(340,y(v),602,y(v))});
 s+=path(seq(80,v=>[x(12*v),y(v)]),blue)+path(seq(140,v=>[x(12*v)+305,y(1-10*remain(12*v))]),gold);
 s+=dot(x(n),y(n/12),blue,6)+dot(x(n)+305,y(1-10*b),gold,6);
 s+=txt(165,155,a.toFixed(5)+'　未来无限',blue,'middle',19)+txt(468,155,(.1-b).toFixed(9)+'　上限 0.1',gold,'middle',18);
 label(n+' 次',o);fig(s,'two','两图横轴均为减半次数（0 至 12），纵轴分别缩放。比值同为 '+numer(.5**n)+'，右图只剩 '+numer(b)+' 个时间单位。');
});
const logbound=n=>Math.log(2.45*(1+1/11)/(11-2.45))-n;
bind('past',(n,o)=>{
 let x=t=>66+520*t/24,y=l=>15-4.72*l,s=axis([0,6,12,18,24],[0,-6,-12,-18,-24],x,y,0,24,-26,0);
 s+=path(seq(24,t=>[x(24*t),y(logbound(24*t))]),blue);
 s+=line(x(n),y(logbound(n)),x(n),y(-26),gold,1.6,'4 4')+dot(x(n),y(logbound(n)),gold,6);
 s+=txt(555,37,'偏差上界的自然对数',gray,'end',17);
 label('N = '+n,o);fig(s,'common','在这组参数下，所有配对读数所需的相对误差不超过 '+Math.exp(logbound(n)).toExponential(4)+'。每延长一个单位，上界就乘以 1/e。')
});
function integrate(sgn){
 const F=([a,y,v])=>[sgn*Math.sqrt(1+a**4),v,-2*a*a*y],add=(u,f,h)=>u.map((a,i)=>a+h*f[i]);
 let p=[1,0,1],out=[],h=.00005;
 for(let i=1;i<=600;i++){
   let a=F(p),b=F(add(p,a,h/2)),c=F(add(p,b,h/2)),d=F(add(p,c,h));
   p=p.map((z,j)=>z+h*(a[j]+2*b[j]+2*c[j]+d[j])/6);
   if(!(i%20)){let q=p[0]**2,A=(q+1/q)/2;out[i/20]=[A*A*i*h*p[1],Math.log(p[1]/(i*h))]}
 }
 return out
}
const sols=[integrate(1),integrate(-1)];
function variation(arr,n){let S=([r,u],[t,v])=>(v-u)/(t-r);return S(arr[n],arr[30])/S(arr[5],arr[n])}
bind('middle',(n,o)=>{
 let [a,b]=sols.map(p=>variation(p,n)),x=t=>323+3650*(t-1);
 let s=line(x(1),14,x(1),129,gray,1.4,'5 5');
 [.95,.975,1,1.025,1.05].forEach(v=>s+=txt(x(v),151,v.toFixed(3),gray,'middle',16));
 [a,b].forEach((v,i)=>{let y=41+i*59,c=i?gold:blue;s+=txt(62,y+6,i?'收缩':'膨胀',c,'middle',20)+line(115,y,536,y,grid,2)+line(323,y,x(v),y,c,6)+dot(x(v),y,c,7)+txt(x(v)+(i?-13:13),y-12,v.toFixed(5),c,i?'end':'start',17)});
 label((n/1e3).toFixed(3),o);fig(s,'slopes','第二段与第一段相比，膨胀支变陡 '+pct(a-1,3)+'，收缩支变平 '+pct(1-b,3)+'。图中横轴为两段斜率绝对值之比。')
});

bind('prior',(n,o)=>{
 let s='',names=['已知参数为正','只知初始走速','两者均未知'];
 names.forEach((t,i)=>{let c=n===i?gold:blue,y=28+56*i;
 s+=txt(11,y+7,t,c,'start',19);for(let j=0;j<7;j++)s+=dot(199+45*j,y,j<3+2*i?c:grid,10);s+=txt(588,y+7,(3+2*i)+' 次',c,'end',19)});
 label(names[n],o);fig(s,'samples','最少 '+(3+2*n)+' 次。可靠相对容差与 d'+['³','⁵','⁷'][n]+' 同阶。相位窗口缩短一半，按主导幂次估算，容差缩至原来的 1/'+(2**(3+2*n))+'。')
});
bind('trial',(n,o)=>{
 let [d,delta,u,v,e]=[['0.03','0',.28124,.78972,'3.259 × 10⁻⁹'],['0.03','1.08 × 10⁻⁷',.21179,.74167,'1.477 × 10⁻⁹'],['0.01','0',.28156,.79010,'3.903 × 10⁻¹¹']][n-1],x=t=>36+t*538;
 let s=line(36,81,574,81,blue,2);
 for(let i=0;i<=20;i++)s+=line(x(i/20),81,x(i/20),i%5?88:92,gray);
 [0,.25,.5,.75,1].forEach(t=>s+=txt(x(t),117,t===1?'D':t,gray,'middle',16));
 [u,v,1].forEach((t,i)=>s+=line(x(t),43,x(t),81,gray,1.5,'3 3')+txt(x(t),31,i===2?'末点':t.toFixed(5)+' D',i===2?blue:gold,'middle',18)+dot(x(t),81,i===2?blue:gold,7));
 label('第 '+n+' 组',o);fig(s,'jitter','d = '+d+'，幅度相对误差上限为 '+delta+'，可容忍的绝对时刻误差临界值约为 '+e+'。')
});
bind('slot',(n,o)=>{
 let p=i=>[124+77*Math.sin(Math.PI*i/10),96-77*Math.cos(Math.PI*i/10)],s='';
 for(let i=0;i<20;i++)s+=line(...p(i),...p(i+1),i<n?blue:gold,3);
 for(let i=0;i<20;i++)s+=dot(...p(i),i===n?green:i?(i<n?blue:gold):'#222438',i===n?10:6);
 s+=txt(124,91,'第 '+n+' 格',green,'middle',20)+txt(124,118,'共 20 格',gray,'middle',16);
 [n,20-n].forEach((j,i)=>{let y=25+91*i,c=i?gold:blue;s+=txt(249,y,(i?'逆时针':'顺时针')+'　平均年龄 '+j,c,'start',20)+line(250,y+24,585,y+24,grid,5)+line(250,y+24,250+335*j/20,y+24,c,6)+dot(250+335*j/20,y+24,c,7)});
 label('第 '+n+' 格',o);fig(s,'ring','在亮着的第 '+n+' 格，两种方向给出 '+n+' 段或 '+(20-n)+' 段独立的随机等待。'+(n===10?'这里是正中间，两个方向的年龄分布恰好相同。':'位置一样，过去的平均时长却相差 '+Math.abs(20-2*n)+' 个单位。'))
});
const poisson=[[4,0.594171825,0.796947162,0.796947162],[16,0.54911207,0.815994007,0.95117247],[64,0.524837251,0.827597797,0.999550218],[256,0.512454795,0.834150328,1],[1024,0.506231952,0.837658955,1],[4096,0.503116546,0.839478524,1],[16384,0.501558345,0.840405646,1],[65536,0.500779181,0.840873678,1],[262144,0.500389592,0.84110883,1],[1048576,0.500194796,0.841226692,1]];

bind('order',(n,o)=>{
 let [t,u,v]=poisson[n-1];
 let x=p=>138+(p-.5)*830,s='';
 [.5,.6,.7,.8,.9,1].forEach(p=>s+=line(x(p),10,x(p),127,grid,1)+txt(x(p),157,pct(p,0),gray,'middle',17));
 [u,v].forEach((val,i)=>{let c=i?blue:gold,y=38+i*64;s+=txt(5,y+7,i?'多等 2√t':'多等 1 秒',c,'start',19)+line(x(.5),y,x(val),y,c,6)+dot(x(val),y,c,7)+txt(x(val)+16,y+5,pct(val,3),c,'start',18)});
 label(t.toLocaleString('zh-CN')+' 秒',o);fig(s,'counter','已经走了 '+t.toLocaleString('zh-CN')+' 秒。多等 1 秒的正确率只有 '+pct(u,3)+'，多等 '+(2*Math.sqrt(t))+' 秒则可达到 '+pct(v,3)+'。')
});
const phi=(1+Math.sqrt(5))/2;
function precise(e){
 let best=.5,j=0,k=0;
 for(let a=-Math.floor(.5/e);a<=.5/e;a++)for(let b=-Math.floor(.5/e);b<=.5/e;b++){
 let loss=(Math.abs(a)+Math.abs(b))*e+Math.abs(.5-a-phi*b);
 if(loss<best){best=loss;j=a;k=b}
 }
 return [best,j,k]
}
bind('accuracy',(n,o)=>{
 let e=n/100,[f,a,b]=precise(e),l=Math.max(0,a)+Math.max(0,b)*phi,r=.5+Math.max(0,-a)+Math.max(0,-b)*phi,x=t=>103+398*t/Math.max(l,r);
 let s='';
 [l,r].forEach((v,i)=>{
   let c=i?gold:blue,y=37+i*60;
   s+=txt(3,y+6,i?'从 ½ 起':'从 0 起',c,'start',18)+line(103,y,501,y,grid,2);
   let p=i?.5:0;s+=dot(x(p),y,c,5);
   for(let [n,h] of [[a,1],[b,phi]])for(let z=0;z<(i?-n:n);z++){
     s+=line(x(p),y,x(p+h),y,c,4)+dot(x(p+h),y,c,6);p+=h
   }
   s+=txt(610,y+5,v.toFixed(4),c,'end',18);
 });
 label(pct(e,0),o);
 fig(s,'half','最佳统一上界为 '+pct(f,3)+'。两边共追加 '+Math.abs(a)+' 个整秒和 '+Math.abs(b)+' 个 φ 秒，终点还差 '+Math.abs(l-r).toFixed(5)+' 秒。')
});
const guesses=[[16,0.4044699796411582,0.3393958669351015,0.3989422804014327],[64,0.20192619202268453,0.18381713933968755,0.19947114020071635],[256,0.10048023512246314,0.09572504323022829,0.09973557010035818],[1024,0.050070216518316654,0.04885299020888564,0.04986778505017909],[4096,0.0249865305222791,0.02467867233431087,0.024933892525089544],[16384,0.01248035943389904,0.012402950995709839,0.012466946262544772],[65536,0.006236858130175532,0.006217450536105848,0.006233473131272386],[262144,0.0031175867785281104,0.0031127279445040423,0.003116736565636193]];

bind('widths',(n,o)=>{
 let [w,u,v]=guesses[n-1],s='';
 [u,v].forEach((p,i)=>{let y=31+i*57,c=i?blue:gold,x=152+350*p/.45;s+=txt(10,y+7,i?'按总数猜':'最优读法',c,'start',20)+line(152,y,502,y,grid,5)+line(152,y,x,y,c,7)+dot(x,y,c,6)+txt(610,y+6,pct(p,3),c,'end',19)});
 s+=txt(152,134,'0%',gray)+txt(327,134,'22.5%',gray)+txt(502,134,'45%',gray);
 label(w.toLocaleString('zh-CN')+' 秒',o);fig(s,'guess','在 0 到 '+w.toLocaleString('zh-CN')+' 秒之间随机挑一个时刻。即使知道最优猜法，最高也只有 '+pct(u,3)+' 的机会把绝对误差控制在一秒以内。')
});
