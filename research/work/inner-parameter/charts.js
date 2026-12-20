'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}
function arcGap(d){return Math.abs(Math.sin(pi*d/360))}
function flipP(d){return arcGap(d)**2}
function loss(d){return -.5*Math.expm1(-2*d)}
function face(cx,cy,ang,r=53,c=teal,zero=false){
 let f=dot(cx,cy,r,gray,'none');
 for(let j=0;j<12;j++){let x=Math.sin(pi*j/6),y=-Math.cos(pi*j/6);f+=line(cx+(r-5)*x,cy+(r-5)*y,cx+r*x,cy+r*y,gray,2)}
 let X=cx+(r-6)*Math.sin(ang),Y=cy-(r-6)*Math.cos(ang);
 return f+(zero?line(cx,cy,cx,cy-r+3,teal,3):'')+line(cx,cy,X,Y,c,3.3)+dot(cx,cy,3,c)+dot(X,Y,4,c)}
show('order','distance',v=>{let a=168+v*3;let h='';for(let [y,x,s] of [[42,310,'原图'],[129,a,'重画']]){
 h+=label(38,y+6,s)+line(95,y,530,y,teal,2)+dot(95,y)+dot(x,y,6,red)+dot(530,y)+label(95,y+27,'甲')+label(x,y+27,'乙',red)+label(530,y+27,'丙')}
 return [Math.round(100*(a-95)/435)+'%',h+line(310,51,a,117,red,1.5,'4,5'),'图上的乙可以移动。若每个严格点对只能填同一个有限数，满足可加性的数值为 0.000。它没有秒这个单位。']});
show('wait','hold',v=>{let D=v/10,X=t=>143+t*27,Y=q=>83-91*q;
 let g=line(24,83,549,83)+line(X(0),20,X(0),150,gray,1,'4,5')+line(X(D),20,X(D),150,gray,1,'4,5');
 g+=curve(-4,0,X,t=>Y(t<0?Math.exp(1/t):0))+line(X(0),83,549,83,teal,3.6)+curve(D,15,X,t=>Y(t>D?-Math.exp(-1/(t-D)):0),red);
 g+=line(X(0),48,X(D),48,red,2)+dot(X(0),83,4)+dot(X(D),83,4,red)+label((X(0)+X(D))/2,33,'D = '+D.toFixed(2),red)+label(540,68,'永远停住',teal,'end')+label(540,169,'允许离开',red,'end')+label(60,103,'过去');
 return [D.toFixed(2),g,'图中橙线在零点停留 '+D.toFixed(2)+' 个长度单位。两条定律在负日期给出的四个变量完全相同。']});
show('angle','phase',d=>{let z=arcGap(d),t=d*pi/180,x=111+65*Math.sin(t),y=88-65*Math.cos(t),g=dot(111,88,65,gray,'none')+line(111,88,111,23,teal,3)+line(111,88,x,y,red,3)+line(111,23,x,y,dark,2.5,'4,3')+dot(111,88,4)+dot(111,23)+dot(x,y,5,red);
 let X=v=>248+v*.8,Y=v=>145-104*arcGap(v);
 g+=line(248,145,536,145)+curve(0,360,X,Y)+dot(X(d),Y(d),6,red)+label(248,169,'0°')+label(392,169,'180°')+label(536,169,'360°')+label(392,22,'问题之间的差别',teal);
 return [d+'°',g,'归一差别为 '+z.toFixed(4)+'。从这个数恢复的短弧是 '+Math.min(d,360-d)+'°。']});
show('turns','dial',n=>{let y=n*Math.SQRT2,w=Math.abs(y-Math.round(y)),g=face(142,78,0,62)+face(415,78,2*pi*y,62,red,true)+label(142,167,'第一根针',teal)+label(415,167,'第二根针',red);
return [n+' 圈',g,'第二根针已转 '+y.toFixed(3)+' 圈，离起点还差 '+(w*360).toFixed(2)+'°。这里按较短的方向算。']});
show('era','volume',n=>{let y=n/10,d=t=>-Math.log(Math.tanh(t/2)),X=t=>47+81*t,Y=t=>139-38*d(t);
let g=line(47,139,541,139,red,1.5,'5,4')+line(47,14,47,139)+curve(.1,6,X,Y)+dot(X(y),Y(y),5.5,red)+label(42,29,'3',dark,'end')+label(42,143,'0',dark,'end')+label(215,24,'距钟读数上限的差',teal)+label(538,121,'趋近零',red,'end');
 for(let j=0;j<=6;j++)g+=label(X(j),165,j);
 return [y.toFixed(2),g,'无量纲固有时为 '+y.toFixed(2)+'，标量读数距上限还差 '+d(y).toFixed(5)+'。曲线按经典方程计算。']});
show('delay','norm',n=>{let D=n/20,x=t=>40+96*t,y=h=>142-h*117;
let g=line(40,142,524,142)+line(40,18,40,142)+curve(0,5,x,t=>y(loss(t)),red)+curve(0,5,x,t=>y(Math.exp(-t)))+dot(x(D),y(loss(D)),5,red)+dot(x(D),y(Math.exp(-D)),5)+label(535,58,'区间内的范数平方',red,'end')+label(510,129,'传递因子',teal,'end');
 for(let i=0;i<6;i++)g+=label(x(i),166,i);for(let i of [0,.5,1])g+=label(33,y(i)+5,i,dark,'end');
return [D.toFixed(2),g,'两支间的传递因子为 '+Math.exp(-D).toFixed(4)+'，收缩区间内的范数平方趋于 '+loss(D).toFixed(4)+'。']});
show('probe','flip',d=>{let X=t=>49+2.6*t,Y=t=>144-119*flipP(t);
let g=line(49,144,517,144)+line(49,25,49,144)+line(49,84.5,517,84.5,red,3,'5,5')+curve(0,180,X,Y)+dot(X(d),84.5,4.5,red)+dot(X(d),Y(d),6,teal, bg)+label(85,71,'重置',red)+label(404,27,'理想投影',teal);
 for(let i of [0,90,180])g+=label(X(i),169,i+'°');for(let i of [0,.5,1])g+=label(40,149-119*i,i,dark,'end');
return [d+'°',g,'两次理想投影翻转概率为 '+flipP(d).toFixed(4)+'。每次重置后再测，翻转概率都为 0.5000。']});
