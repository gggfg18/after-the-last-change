'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');




function axis(x=45,y=131){return line(x,12,x,145)+line(x,y,541,y)}

const bar=(x,y,w,h,c)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="3" fill="'+c+'"/>';
const fold=n=>n<30?n/30-1:n>70?(n-70)/30:0;
show('position','merge',n=>{
 let x=69+4.37*n,z=287.5+218.5*fold(n);
 let g=label(68,21,'原来的标签',dark,'start')+label(510,21,'同一空间位置',dark,'end')
 g+=line(69,51,506,51,teal,4)+line(200.1,51,374.9,51,red,7)+line(69,123,506,123,teal,4)
 for(let j of [30,40,50,60,70])g+=line(69+4.37*j,56,287.5,119,gray,1,'4 5')
 g+=line(x,51,z,123,red,2.5)+dot(x,51,7,red,bg)+dot(z,123,7,red,bg)
 g+=label(287,156,'压缩以后  ·  事件位置 '+fix(fold(n)),teal)
 return [n+' 格',g,fold(n)===0?'标记在第 '+n+' 格。第 30 至 70 格都落在同一事件上。它们与正规区的因果关系和对应物质量全部相同。':'标记已在正常演化的区域。每个位置都对应不同的事件，不能再合并。']
})
show('path','road',k=>{
 let g=bar(195,13,180,142,'#d8e6e0')+label(285,36,'停带',dark)
 g+=line(40,130,195,85,teal,4)+line(195,85,375,85,k===1?teal:gray,3,'6 6')+line(375,85,530,40,k===1?teal:gray,4)
 g+=dot(195,85,5,k===1?teal:red)+dot(375,85,5,k===1?teal:gray)
 g+=label(285,117,k===1?'零长度通过':'在入口受阻',k===1?teal:red)+label(93,158,'过去')+label(473,158,'未来')
 return [['','允许零速度','处处非零','固定仿射速度'][k],g,['','允许沿核经过，方向可以平行传过去。两端的几何长度仍由停带以外的部分贡献。','入口处只剩三个空间方向，没有非零的因果速度。严格通过要求在这里失败。','若直接要求标架速度沿路平行，非零速度就不能在入口变成零。'][k]]
})
const dist=n=>2*Math.sin(n*pi/360)
show('angle','points',n=>{
 let a=n*pi/180,x=121+62*Math.cos(a),y=85-62*Math.sin(a)
 let g=curve(0,2*pi,t=>121+62*Math.cos(t),t=>85-62*Math.sin(t),gray)
 g+=line(121,85,183,85,teal,2)+line(121,85,x,y,red,2)+line(183,85,x,y,dark,1.5,'5 4')
 g+=dot(183,85,6,teal)+dot(x,y,5,red)+label(245,48,'两组标记的合计差值',dark,'start')
 g+=bar(245,72,265,16,'#ccdcd8')+bar(245,72,265*dist(n)/2,16,teal)+label(245,125,fix(dist(n),3)+'  /  2.000',teal,'start')
 return [n+'°',g,'同一演化层，夹角 '+n+'°，归一化距离 '+fix(dist(n),3)+'。'+(n?'它们可以由物质标记区分。':'两点重合，所有这些物质读数一致。')]
})
show('loop','record',n=>{
 let g=label(140,158,'闭合路径')+label(381,40,'归一化的记录')
 if(n){
  let r=n>0?teal:red
  g+=curve(0,2*pi,t=>140+94*Math.cos(t),t=>77-52*Math.sin(t),r)+dot(234,77,5,dark)
  for(let j of [-1,1]){let y=77+j*52,d=13*j*Math.sign(n);g+=line(140-d,y-8,140+d,y,r,3)+line(140-d,y+8,140+d,y,r,3)}
 }else g+=dot(234,77,6,dark)
 g+=line(265,89,515,89,gray,2)+line(390,77,390,101,dark)+dot(390+60*n,89,6,n<0?red:teal)
 for(let j of [-2,-1,0,1,2])g+=label(390+j*60,125,j)
 return [n+' 圈',g,n===0?'保留静止，没有写入。':(n>0?'正向':'反向')+'走 '+Math.abs(n)+' 圈，归一化写入量为 '+n+'。环的形状保持不变，改变方向会改变符号。']
})
const U=q=>q*q*(7-10*q+4*q*q)
show('mode','branches',k=>{
 let g=label(104,20,'物质取值',dark)+label(456,20,'曲率读数',dark)
 for(let i=0;i<3;i++){let q=[0,.875,1][i],y=54+42*i,ok=k===1||k===2&&i!==1||i===0,c=ok?teal:gray
 g+=label(104,y+5,['0','7/8','1'][i],c)+line(166,y,348,y,c,2,ok?'':'4 5')+dot(348,y,5,c,ok?c:bg)+label(455,y+5,ok?fix(U(q),5):'已排除',ok?teal:red)}
 return [['','原辅助势','局部极小','正动能'][k],g,['','三个驻点都满足无动能的辅助方程。八分之七这一支的读数略高于取值为一的分支。','若另行排除局部极大的根，仍有两种几何响应。','加上正动能，保持相同的零过去。能量估计排除了另外两支。'][k]]
})
show('share','energy',n=>{
 let g=label(45,35,'原标量动能  '+(100-n)+'%',teal,'start')+label(525,35,'空间标记  '+n+'%',red,'end')
 g+=bar(45,58,4.8*(100-n),28,teal)+bar(525-4.8*n,58,4.8*n,28,red)
 g+=label(45,134,'初始速度  '+fix(Math.sqrt(1-n/100),3),teal,'start')+label(525,134,'标记幅度  '+fix(Math.sqrt(n/100),3),red,'end')
 return [n+'%',g,'标记占用 '+n+'% 的初始能量，余下 '+(100-n)+'% 用于原标量的演化。两项都要按平方计算能量。']
})
show('test','criterion',n=>{
 let g=''
 for(let i=0;i<4;i++){let y=25+i*40,c=n===i+1?teal:dark
 if(n===i+1)g+=bar(28,y-18,514,34,'#d6e6df')
 g+=label(42,y+5,['弱因果关系和几何长度','五场模型的物质取值','冻结段每一个点的先后','另有可变化物质的全部输出'][i],c,'start')+label(520,y+5,['能','能','不能','未必'][i],i<2?teal:red,'end')}
 return [['','可达性','物质取值','内部顺序','额外物质'][n],g,['','允许在停带中以零几何长度通过时，正规区的可达关系保持。','同一地点的九个物质读数全部相同，压成一个事件后保留它们的联合取值。','一个点不能再表示两个内部点谁先谁后。若要求保留这项关系，压缩就有损失。','只有把相应的物质过程也验证一遍，才知道它是否会留下不同的记录。'][n]]
})
