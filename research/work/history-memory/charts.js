'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');





const box=(x,y,w,h,c)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="4" fill="'+c+'"/>'
const cosp=t=>Math.cos(t*2*pi)

const tenth=n=>Math.abs(n)<.0001?'0':(n>0?'+':'')+fix(n,3)
show('old','pair',t=>{
 let x=(t-1)*.35,m=x*127/128,c=-m*127/128,g=''
 for(let [i,v,txt,col] of [[0,x,'上次的信号',gray],[1,0,'现在的信号',teal],[2,m,'保留的旧值',teal],[3,c,'两次的差值',red]]){
  let y=23+41*i
  g+=label(12,y+6,txt,dark,'start')+line(145,y,462,y,gray,1.2)+line(305,y-9,305,y+9,dark,1.6)+line(305,y,305+396*v,y,col,7)+dot(305+396*v,y,6,col)+label(550,y+6,tenth(v),i<2?dark:col,'end')
 }
 return [tenth(x),g,'现在都读成零。'+(t===0?'从负值升到零，差值为正。':t===1?'上次也是零，比较结果为零。':'从正值降到零，差值为负。')+'移动滑条可更换上次的输入。']
})
const gap=k=>4/3*Math.pow(.25,k-1)
show('depth','stored',k=>{
 let g='',d=gap(k)
 for(let [i,sg] of [[0,1],[1,-1]]){
   let y=41+48*i
   g+=label(9,y+5,i?'乙':'甲',dark,'start')
   for(let j=8;j>=0;j--){
      let x=63+55*(8-j),v=j===k?sg:j%3===0?-1:1
      g+=box(x-19,y-17,38,34,j===k?'#f3c3a8':j?'#d7e4e0':'#b2d6cc')+label(x,y+6,v>0?'＋':'−',j===k?red:teal)
   }
 }
 g+=label(63,134,'最早')+label(503,134,'现在')+label(274,161,'记忆场相距 '+fix(d,6),red)
 return ['第 '+k+' 位',g,'允许绝对误差 0.01。'+(d>.02?'这两个候选的记忆读数还能保证分开。':'两个误差范围发生重叠，可以收到同一份报告。')+'横向各格只表示先后。']
})
show('start','truth',v=>{
 let g=label(94,24,'反弹时')+label(282,24,'至今的过程')+label(484,24,'现在读到')
 for(let i of [0,1]){
  let y=62+63*i,c=i?(v?gray:red):teal
  g+=box(17,y-21,145,42,'#dfeae6')+label(90,y+6,i?'自带上升记录':'空白记录',dark)
  g+=line(165,y,410,y,c,2,'4,4')+box(191,y-20,186,40,bg)+label(284,y+6,i?(v?'被启动证据排除':'尚未开始写入'):'确实发生过上升',c)
  g+=box(411,y-21,142,42,c)+label(482,y+6,'上升',i&&v?dark:'#fff')
  if(i&&v)g+=line(430,y-13,535,y+14,red,3)
 }
 return [v?'知道':'不知道',g,v?'起始范围和当前半径足以证明走完作用区时，第二种解释被排除。':'两种来历都能解释这份报告，单靠它无法断定曾经上升。']
})
const alignDist=t=>t<=pi?2:2*Math.sin(t/2)
show('speed','align',v=>{
 let a=v*pi/12,t=alignDist(a),U=x=>51+x*463/(2*pi),V=d=>135-52*d
 let g=line(51,20,51,135)+line(51,135,515,135)+label(34,37,'2')+label(34,139,'0')+label(51,160,'0')+label(282,160,'π')+label(514,160,'2π')+line(282,31,282,135,gray,1,'4,5')+curve(0,2*pi,U,x=>V(alignDist(x)))+dot(U(a),V(t),5,red)+label(63,98,'全程最大差的最小值',dark,'start')+label(63,122,fix(t,3),red,'start')
 return ['上限 '+fix(Math.exp(a),2),g,'经过时长的对数比最多为 '+fix(Math.exp(a),2)+'（渐近限制）。'+(v<13?'最优对齐仍会遇到接近相反的位置。':v===24?'只要次序不变，位置就能一直对上。':'允许重配得更自由，差异被压小。')]
})
const lock=x=>Math.round(x)+Math.atan(Math.exp(-6)*Math.tan(pi*(x-Math.round(x))))/pi
show('gain','tally',t=>{
 let delta=(t-8)/100,y=83,raw=0,z=0,points=''
 let g=line(38,y,533,y,dark)+label(22,y+6,'0')+label(50,16,'计数误差',dark,'start')
 for(let a of [1,-1])g+=line(38,y-22*a,533,y-22*a,gray,1,'5,5')+label(36,y-22*a+4,a>0?'+½':'−½',dark,'end')
 for(let n=0;n<=16;n++){
   let sx=44+n*30,sy=y-44*(raw-n)
   if(n)g+=line(sx-30,sy+44*delta,sx,sy,red,2)
   g+=dot(sx,sy,2.6,red)+dot(sx,y-44*(z-n),2.5,teal)
   if(n<16){raw+=1+delta;z=lock(z+1+delta)}
 }
 g+=label(40,164,'未校正　'+fix(raw,3),red,'start')+label(333,164,'校正后　'+fix(z,4),teal,'start')
 return [(t>8?'+':'')+(t-8)+'%',g,'实际完成 16 次。按最近整数读取，未校正时得到 '+Math.round(raw)+'，校正后得到 '+Math.round(z)+'。虚线是取整边界。']
})
const sumAt=(n,p)=>{let s=0;for(let i=1;i<=n;i++)s+=1/(Math.pow(i+1,p)-Math.pow(i,p));return s}
show('expo','days',v=>{
 let p=1+v/4,end=sumAt(120,p),c=p>2?teal:red
 let g=line(50,20,50,138)+line(50,138,532,138)+label(43,28,fix(end,1),dark,'end')+label(48,162,'0')+label(288,162,'60')+label(522,162,'120')+curve(0,120,t=>50+4*t,t=>138-sumAt(Math.round(t),p)/end*115,c,120)+label(300,114,p>2?'无穷和有限':'无穷和发散',c)+dot(530,23,4,c)
 return ['p = '+fix(p),g,'日期取 exp(nᵖ)。图为前 120 项的累加，纵轴自适应。'+(p>2?'指数大于 2，可以构造相应物质。':p===2?'指数等于 2，仍不够。':'指数小于 2，无法保证分清。')]
})
show('scope','meaning',v=>{
 let g='',vals=['可证明旧值','可算固有时','可给先后','间隔无定义'],desc=['保留写入证据','保留类时度规','只保留顺序','不再有端点']
 for(let i=0;i<4;i++){
   let y=22+41*i,col=v===i?teal:'#dfe9e6'
   g+=box(25,y-18,217,35,col)+line(248,y,304,y,v===i?red:gray,2)+box(310,y-18,234,35,col)+label(133,y+6,desc[i],i===v?'#fff':dark)+label(427,y+6,vals[i],i===v?'#fff':dark)
 }
 return [(v+1)+' / 4',g,['要有已知的启动条件和可靠的写入路径。','即使没有一只钟在走，理论仍能给指定路径算出长度。','单靠顺序无法给出经过的秒数。','缺少输入对象不能直接改写成“零秒”。'][v]]
})
