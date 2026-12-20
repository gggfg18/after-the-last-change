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
function sign(r){return r>=0?'+':''}
show('wait','still',d=>{
 let r=186+d*33, g=axis(38,84);
 let f=v=>v<=0?0:Math.exp(1-1/v/v);
 g+=curve(0,1,v=>186-v*147,v=>84+60*f(v))+curve(0,1,v=>r+v*147,v=>84-60*f(v))
 g+=line(186,84,r,84,red,5)+dot(186,84,5,red)+dot(r,84,5,red)
 g+=label(76,32,'物质场')+label(509,110,'标签')+label((r+186)/2,59,d?'整块不变':'只有接头',red)
 g+=label(120,159,'同一过去',teal)+label(436,159,'同一恢复曲线',teal)
 return [d+' 格',g,d?'中间标了 '+d+' 格。沿停带内的核方向，几何长度始终为零。所有正宽例子都能通过平滑换坐标彼此对齐。':'开区域消失了。未来立即恢复，几何在接头这一张薄片上仍然没有类时方向。']
})
const flux=a=>a**3*Math.sqrt(Math.max(0,6/(a*a)-2))
show('radius','past',i=>{
 let a=i/100,x=v=>55+478*(v-Math.sqrt(2))/(Math.sqrt(3)-Math.sqrt(2)),y=v=>134-38*flux(v)
 let g=axis(55,134)+curve(Math.sqrt(2),Math.sqrt(3),x,y,teal,500)
 g+=line(x(a),134,x(a),y(a),red,2,'5 4')+dot(x(a),y(a),6,red)+label(55,158,'√2')+label(533,158,'√3')
 g+=label(493,34,'通量系数  '+fix(flux(a)),red,'end')+label(300,158,'最小半径')
 return [fix(a),g,'半径 '+fix(a)+'，守恒通量的绝对值除以单位球面的体积后为 '+fix(flux(a))+'。左端空间尺度恒定，右端标量不再变化，图中只取两端之间的值。']
})
function scaled(x,k){return k===1?(x-1)**2-.2:k===2?(x-1)**2+25*Math.exp(-25):x*x+1}
show('sample','join',k=>{
 let x=v=>50+240*v,y=v=>130-108*scaled(v,k)/(k===3?5:1)
 let m=k===3?0:1,g=axis(50,130)+curve(0,2,x,y,k===1?red:teal)
 g+=line(x(m),12,x(m),152,gray,1.4,'4 5')+dot(x(m),y(m),5,red)+label(290,164,'1')+label(50,164,'0')+label(530,164,'2')
 g+=label(k===3?150:285,31,['','最低值 −0.2','最低值约 3.47 × 10⁻¹⁰','最低值 1'][k],red)
 return [['','无法续接','多份未来','唯一接合'][k],g,['','最低点已经低于零。缩小尺度后，代数阶的负值仍然压过任何平坦修正。','最低点严格为正。它太靠近零，图上看似贴在线上。不同的极小修正会给出不同的光滑接合类。','比值始终不低于一。不论位置怎样移动，速率都至少等于标签的四次方。'][k]]
})
show('kind','test',k=>{
 let g=axis(46,137)+curve(-1,1,x=>285+226*x,x=>137-105*Math.abs(x),teal)
 if(k===3)g+=line(48,100,532,100,red,1.5,'6 4')
 let w=[0,226,0,79.6][k]
 g+=line(285-w,137,285+w,137,red,6)+dot(285,137,5,red)+label(285,30,'横向方向差',teal)
 g+=label(115,161,'收缩')+label(285,161,'反弹')+label(455,161,'扩张')
 return [['','无附加限制','严格为零','正容差'][k],g,['','红线为可停范围。原方程容许在正高度上多次停住。','红色只剩反弹点。再加曲率沿核的条件，全部最大历史最终都持续恢复。','红线重新有了宽度。在这个范围内能构造总时长有限的最大历史。'][k]]
})
function sums(n){let a=0,b=0;for(let i=1;i<=n;i++){a+=1/(i*i);b+=1/i}return [a,b]}
show('terms','sums',n=>{
 let [a,b]=sums(n),g=axis(45,135),x=i=>45+9.7*i,y=v=>135-25*v
 for(let j=0;j<2;j++){
  let c=[teal,red][j]
  for(let i=1;i<=n;i++)g+=line(x(i-1),y(sums(i-1)[j]),x(i),y(sums(i)[j]),c,2.8)
  g+=dot(x(n),y(sums(n)[j]),4,c)
 }
 g+=label(521,65,'出口下界  '+fix(b),red,'end')+label(521,118,'活动时长  '+fix(a),teal,'end')+label(280,158,'累计次数，横轴上限 50')
 return [n+' 次',g,'前 '+n+' 次活动加起来约 '+fix(a,3)+' 秒，极限约 1.645 秒。出口下界中的和已经达到 '+fix(b,3)+'，还会继续增大。']
})
function rows(items,flags){
 return items.map((s,i)=>{let y=27+39*i,k=flags[i],c=k===2?red:k?teal:gray
 return line(38,y,530,y,gray,.7,'4 6')+dot(39,y,6,c,k===0?bg:c)+ '<rect x="57" y="'+(y-15)+'" width="285" height="31" fill="'+bg+'"/>'+label(63,y+5,s,dark,'start')+'<rect x="354" y="'+(y-15)+'" width="179" height="31" fill="'+bg+'"/>'+label(525,y+5,['未给出','保留','排除','可选','须先停一段'][k],k?c:dark,'end')}).join('')
}
show('mirror','choice',k=>{
 let g=rows(['某个位置立即恢复','先出现开停带','所有原场同时静止一段','指定可测的唯一接合'],[[],[3,3,3,0],[1,2,2,2],[2,4,4,3]][k])
 return [['','任意反演中心','固定反演中心','可测唯一规则'][k],g,['','整段历史对称，仍可让反演中心落在一段停顿的中间。','反演逐点固定零片并交换两侧，强迫立即恢复，却无法对全部平坦过去可测且协变地唯一选出一类。','撤去反演要求。对贝尔纲下典型的平坦齐次过去，唯一、协变且有全场可测代表的选律必须留下开停带。'][k]]
})
show('facts','meaning',k=>{
 let g=rows(['理论给出两端的先后','正的有限几何间隔','产生新的内部读数','独立的客观流逝'],[[],[1,1,1,0],[1,1,2,0],[1,0,2,0],[0,0,2,0]][k])
 return [['','钟与度规','仅留时空','只留先后','关系也消失'][k],g,['','给定两件事、一条连接它们的类时路径和确能工作的内部钟。此时还保留了变化。','给定两点和连接它们的有限类时路径，保留度规但排除记录。几何仍规定固有时，内部没有新读数。','只给顺序和常值资料，要求唯一协变构造。任意保序伸缩没有留下正的有限可加时长。','连可比较的两端和它们的关系都不指定。有没有另外一种客观流逝，需独立的哲学或物理原则。'][k]]
})
