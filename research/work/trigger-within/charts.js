'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');
const q=u=>u>0?Math.exp(-1/u):0;
const rate=t=>Math.exp(-.5*t);
const spin=(cx,cy,a,h,c)=>dot(cx,cy,47,gray,'none')+line(cx,cy,cx+43*Math.sin(a),cy-43*Math.cos(a),c,3)+dot(cx,cy,4,c)+label(cx,cy+75,h,c);
show('place','end',v=>{
 let t=v/10,X=t=>203+42*t,Y=t=>120-111*q(-t);
 let s=line(30,120,551,120)+curve(-4,0,X,Y)+line(203,120,539,120,teal,3)+line(203,22,203,138,gray,1.5,'4 5')+label(92,60,'曾有变化',teal)+label(203,157,'静止起点')+label(391,32,'同一个完整状态',teal)+dot(203,120,5,teal)+line(X(t),52,X(t),120,red,1.6,'4 3')+dot(X(t),120,6,red)+label(Math.min(X(t)+10,487),78,'q = 0',red);
 return [fix(t),s,'离静止起点的几何长度为 '+fix(t)+'。源、两只存储和物质变量都没有新增变化。'];
});
show('duration','two',v=>{
 let d=v/10,a=d*pi/4;
 let s=spin(120,69,0,'全部静止',teal)+spin(435,69,a,'仍有转动',red)+label(278,54,'多转过的角度')+label(278,86,fix(a*180/pi,1)+'°',red)+label(278,119,'每单位转 45°',teal);
 return [fix(d),s,'停留长度 '+fix(d)+'。完全静止时额外转角恒为零，慢振子的末端方向每 8 个单位重复。'];
});
show('delay','markov',v=>{
 let t=v/10,X=t=>55+59*t,Y=t=>139-115*rate(t);
 let s=line(55,24,55,139)+line(55,139,535,139)+curve(0,8,X,Y)+line(X(t),Y(t),X(t),139,red,1.7,'4 3')+dot(X(t),Y(t),5,red)+label(29,31,'1')+label(29,144,'0')+label(55,162,'0')+label(527,162,'8')+label(386,32,'一直停到这里的概率',teal)+label(386,66,fix(rate(t)*100,1)+'%',red);
 return [fix(t),s,'等到 '+fix(t)+' 仍未离开的概率为 '+fix(rate(t),4)+'。若此时还在原地，再等一个单位仍不动的概率恒为 0.6065。'];
});
show('cut','slope',v=>{
 let d=Math.pow(10,-1-v),h=-1/Math.log(d),y=q(1+h),X=x=>78+900*x;
 let s=line(78,51,536,51)+line(78,123,536,123)+label(14,56,'起初',teal,'start')+label(14,129,'后来',teal,'start')+dot(78,51,8,teal,'none')+dot(78,123,8,teal,'none')+dot(X(d),51,4,red)+dot(X(y),123,5,red)+label(366,35,'初始间距  10⁻'+String(1+v).split('').map(i=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[i]).join(''),red)+label(78,159,'甲',teal)+label(X(y),159,'乙',red)+label(289,99,'一个单位后相距 '+fix(y,4));
 return ['10^−'+(1+v),s,'青圈为甲，橙点为乙。把初值推向停点，后来两者的间距趋向 0.3679。'];
});

show('scale','units',v=>{
 let k=v/100,d=(3+7*k)/(3+k);
 let row=(y,c,p,t)=>label(17,y+5,t,c,'start')+line(105,y,214,y,teal,5)+line(214,y,214+109*p,y,c,5)+dot(105,y,5,teal)+dot(214,y,5,teal)+dot(214+109*p,y,5,c)+label(160,y-17,'1',teal)+label(214+54.5*p,y-17,fix(p,3),c)+label(105,y+28,'0')+label(214,y+28,'−1')+label(214+109*p,y+28,'−2');
 return [fix(k),row(43,teal,1,'尺一')+row(124,red,d,'尺二'),'第一段均为 1。第二段在尺一上为 1，在尺二上为 '+fix(d,3)+'。'];
});
function flip(d,t){return Math.sin(d*t*pi/360)**2}
show('omega','ring',v=>{
 let bar=(t,y,c)=>label(13,y+6,'路径 '+t,c,'start')+line(105,y,440,y,'#d1dfdc',15)+line(105,y,105+335*flip(v,t),y,c,15)+label(542,y+6,fix(100*flip(v,t),1)+'%',c,'end');
 return [v+'°',label(282,24,'两次答案不同的概率')+bar(3,66,teal)+bar(6,127,red),'转角速率 '+v+'°。长度 3 对应 '+fix(100*flip(v,3),1)+'%，长度 6 对应 '+fix(100*flip(v,6),1)+'%。'];
});
show('pert','press',v=>{
 let x=(v-50)/50,p=1.008277019*x,u=.09115977154*x;
 let b=(y,n,k)=>label(11,y+5,n,dark,'start')+line(119,y,539,y,gray)+line(329,y,329+198*k,y,k<0?red:teal,8)+dot(329+198*k,y,5,k<0?red:teal);
 return [fix(x)+' ε',label(127,22,'收缩侧',red)+label(329,22,'原解')+label(521,22,'膨胀侧',teal)+line(329,33,329,142,dark,1.25,'4 4')+b(64,'对数半径',u)+b(120,'膨胀率',p)+label(131,162,'−1')+label(329,162,'0')+label(527,162,'+1'),'除以扰动单位 ε，终点对数半径差约为 '+fix(u,4)+'，终点膨胀率差约为 '+fix(p,4)+'。'];
});
