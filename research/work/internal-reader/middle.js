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
