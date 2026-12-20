'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');



const gate=k=>k<150?3:k==150?1:0;
const rate=(t,n)=>t===0?0:Math.exp(-1/Math.abs(t)**n);
const color=(yes)=>yes?teal:'#93a5a5';
show('threshold','gate',k=>{
 const n=gate(k),x=285+(k-150)*22;
 let s=line(65,51,505,51,gray,2)+line(285,37,285,75,red,1.6,'3 2')+dot(x,51,7,red)+label(65,31,'1.40')+label(285,24,'1.50',red)+label(505,31,'1.60');
 ['持续活动','间歇且有限','永久退化'].forEach((v,i)=>{let x=108+i*177,c=color(i<n);s+=dot(x,103,9,c,i<n?c:bg)+label(x,143,v,c)})
 return [fix(k/100),s,n===3?'门槛低于 1.50，三种结局都有合法的最大历史。':n?'刚好 1.50，条件强制恢复。绿色实点表示仍然允许。':'超过 1.50，已知的过去都接不上，三种结局全部被排除。']
})
show('pulse','zero',k=>{
 const y=x=>145-60*(x<0?Math.min(1,x*x):x<=1?0:Math.min(1,(x-1)**2)),X=t=>60+150*(t+1);
 let s=line(42,145,530,145)+line(210,23,210,150,gray,1.4,'5 5')+line(360,23,360,150,gray,1.4,'5 5')+label(285,21,'中间的趋零段',dark)
 s+=curve(-1,2,X,x=>y(x)-.44*k,teal)+curve(-1,2,X,y,red)+label(68,167,'红线为极限',red,'start')+label(506,167,'绿线保持正值',teal,'end')
 return [k+'%',s,'示意图把纵向系数抬高了图示调节幅度的 '+k+'%。只要抬高一点，绿线就处处为正。取极限，红线中间出现整段零值。']
})
show('repeat','decision',k=>{
 let s=line(26,116,545,116,gray,1.4)+label(140,27,'红点　预测终将停下',red)+label(404,27,'绿峰　又出现活动',teal)
 for(let j=0;j<k;j++){
  let x=38+64*j;
  s+=dot(x,116,5,red)+curve(0,1,u=>x+8+46*u,u=>116-55*Math.sin(pi*u)**4)+label(x+25,150,j+1)
 }
 return [k+' 轮',s,'保留每次判断前的全部历史。图中已出现 '+k+' 次停下的判断，每次之后都可以再接一次活动。']
})
show('rank','ranks',k=>{
 const a=['零维','一维','二维','三维'],x=i=>78+i*138;
 let s=line(x(0),60,x(3),60,gray)
 for(let i=0;i<=3;i++){const c=i<2?teal:red;s+=dot(x(i),60,i===k?12:6,c,i===k?c:bg)+label(x(i),99,a[i],c)}
 s+=label(143,141,'所有最大解恢复',teal)+label(414,141,'有永久退化反例',red)
 return [a[k],s,'边界最少保留'+a[k]+'。'+(k<2?'可以构造同律出口，永久退化不能成为最大解。':'额外的扭率变化可以阻断出口，门槛不再强制恢复。')]
})
show('type','heights',k=>{
 let s=line(43,98,525,98,gray,1.5)+label(43,133,'0')+label(525,133,k===4?'8':'1')
 let d=['','间隔迅速缩小，极限也保留','同样的间隔，删掉极限','间隔缩小较慢，极限仍保留','一直向后，没有上界'][k]
 s+=label(285,30,d)
 for(let i=0;i<=8;i++){let u=k===4?i/8:k===3?1-1/(i+1):1-2**(-i);s+=dot(43+482*u,98,4,teal)}
 if(k<4)s+=dot(525,98,7,red,k===2?bg:red)
 else s+=label(547,103,'→',teal)
 return [k+'/4',s,['','所有最大解最终持续正规。红色实点是保留的极限。','极限处被新律挡住，活动总量可以有限。红色空心点是删去的值。','即使补回终点，活动总量仍可以有限。','活动总量必定无限，却可能不停地中断。'][k]]
})
show('power','flat',n=>{
 const x=t=>285+195*t,y=v=>146-167*v;
 let s=line(30,146,540,146)+line(285,22,285,146,gray,1.5,'4 4')+label(140,25,'固定的过去',dark)+label(423,25,'可以改变的未来',red)
 s+=curve(-1.25,1.25,x,t=>y(rate(t,2)),teal)+curve(0,1.25,x,t=>y(rate(t,n)),red)+dot(285,146,4,dark)+label(285,169,'零截面')
 return [n+' 次',s,'正侧使用 '+n+' 次幂。'+(n===2?'红线和参考线重合。':'红线与参考线不同。')+' 两侧靠近零点时，各阶导数都趋向零。']
})
show('pick','checks',k=>{
 const desc=['持续恢复','排除停带','唯一历史'],v=[0,0,1,3,3][k]
 let s=label(285,32,['','原场的全部方程','另加物质门槛','再加对数速率条件','另立带时序约束的作用量'][k],dark)
 desc.forEach((a,i)=>{let x=98+i*187,c=i<v?teal:red;s+=dot(x,82,11,c,i<v?teal:bg)+label(x,130,a,c)})
 return [k+'/4',s,['','原模型允许三种结局。','门槛排除了两种结局，仍允许先等待再恢复。','门槛与对数速率条件合用，选出一个光滑等价类。','作用量明确规定了跨过停点的排序变量。这条假设不由旧方程推出。'][k]]
})
