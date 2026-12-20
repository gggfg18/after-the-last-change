'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');

function plank(x,y,l,w,c){return '<rect x="'+x+'" y="'+y+'" width="'+l+'" height="'+w+'" rx="3" fill="'+c+'"/>'}
function trace(y,t,u){return label(10,y+6,t,dark,'start')+line(128,y,545,y,gray,2)+dot(150,y,8,teal,'#edf3f1')+dot(150+u*3.7,y,4,red)}
show('gap','pair',v=>{
 let x=150+3.7*v;return [v+'%',trace(47,'原图',100)+trace(123,'再次标记',v)+label(150,24,'甲',teal)+label(520,24,'乙',red)+label(150,155,'甲',teal)+label(x,100,'乙',red)+label(317,82,v===0?'两点重合':'物理资料未变',teal), '图上保留 '+v+'% 的满格间距。'+(v?'在允许任意拉伸的假设下，连续读数保持相同。':'若在重合处仍然连续，读数也只能和原来一样。')];
});
show('rank','frame',v=>{
 function axes(x,h,t){
 let a=x+64;
 return line(x-66,119,a,119,teal,3)+line(x-41,146,x+45,91,teal,3)+line(x,119,x,119-h*82,red,3)+dot(x,119,4,teal)+dot(x,119-h*82,4,red)+label(x,21,t,red)+label(x,166,'空间方向',teal);
 }
 return [fix(v/100),axes(135,1,'N = 1')+axes(422,v/100,'N = '+fix(v/100))+label(278,89,'→',teal),'右图单位标签跨度对应 '+fix(v/100)+' 个固有时单位。'+(v===0?'此时只保留三个空间方向。':'时间方向仍在。')];
});
function record(a){let p=4*a*a*a/9;return [p,p*Math.tan(p)]}
show('pulse','write',v=>{
 let a=v/100,[p,y]=record(a),[p0,y0]=record(.5);
 function bars(t,k,frac,num){return label(14,t+5,k,teal,'start')+line(133,t,454,t,'#ccddda',12)+line(133,t,133+321*frac,t,red,12)+label(552,t+5,fix(num,5),red,'end')}
 return [fix(a),label(277,19,'两份记录的大小')+bars(53,'第一份',p/p0,p)+bars(98,'第二份',y/y0,y)+line(130,141,454,141,gray,2)+label(13,146,'另一分支',teal,'start')+label(546,146,'均为零',teal,'end'),'第一份记录的大小是 '+fix(p,5)+'，第二份响应为 '+fix(y,5)+'。几何脉冲不存在时，两份记录都为零。'];
});
function ramp(t){if(t<=0)return 0;if(t>=1)return 1;return 1/(1+Math.exp(1/t-1/(1-t)))}
show('span','acc',v=>{
 let d=v/10,w=v*2.6,L=(474-w)/2,R=43+L;
 let s=line(43,144,532,144)+line(43,144,43,16)+line(R,81,R,144,gray,1,'3 4')+line(R+w,81,R+w,144,gray,1,'3 4')+curve(0,1,t=>43+L*t,t=>137-56*ramp(t))+line(R,81,R+w,81,red,4)+curve(0,1,t=>R+w+t*L,t=>81-56*ramp(t))+label(280,52,'停带增量为零',red)+label(28,141,'0')+label(28,86,'1')+label(28,30,'2')+label(280,165,'标签位置');
 return [fix(d,1),s,'停带在图上占 '+fix(d,1)+' 个标签单位。两次活动各积累 1，合计仍为 2。'];
});
show('power','edge',v=>{
 let b=1+v/10,g=line(30,139,308,139);
 for(let j=1;j<=12;j++){
 let h=114/Math.pow(j,b);g+=plank(34+(j-1)*23,139-h,15,h,teal)+label(41+(j-1)*23,160,j)}
 for (let [i,c,w] of [[0,1,'总量有限'],[1,2,'容许一阶延拓'],[2,3,'容许二阶延拓']]){
 let k=40+i*45;g+=dot(362,k,5,b>c?teal:red)+label(379,k+6,w,dark,'start')+label(552,k+6,b>c?'是':'否',b>c?teal:red,'end')}
 return ['b = '+fix(b,1),g,'指数 b 为 '+fix(b,1)+'。总量有限需要 b > 1。若场要有连续的第 r 阶导数，需 b > r + 1。'];
});
show('count','limit',v=>{
 let x=t=>40+4.9*t,y=t=>132-53*t,d=v+6;
 let p=t=>1-Math.exp(-t/9),g=plank(40,18,196,119,'#d9e8e5')+label(136,40,'固定窗口',teal)+line(40,132,544,132)+curve(0,100,x,t=>y(p(t)),teal)+curve(0,100,x,t=>y(p(t)+ramp((t-d)/18)),red)+line(x(40),18,x(40),132,gray,1.4,'3 3')+label(48,159,'相同部分',red,'start')+label(231,159,'有限上界',teal)+label(530,159,'另一种终值',red,'end')+line(346,79,520,79,teal,2,'5 4');
 return [v+' 格',g,'推迟 '+v+' 格。'+(d>=40?'两条示意线在窗口中重合，远处终值仍然不同。':'在固定窗口里已经能看出分离，继续向右推迟便会重合。')];
});
function mag(degrees){return .5*(1-Math.cos(degrees*pi/180))}
show('angle','space',v=>{
 let a=v*pi/180,p=mag(v),x=132+60*Math.sin(a),y=85-60*Math.cos(a);
 let g=dot(132,85,60,teal,'none')+line(132,25,132,145,gray,1,'4 4')+line(132,85,x,y,red,2.5)+dot(x,y,5,red)+label(54,29,'北极',teal)+label(54,149,'南极',teal)+label(385,40,'所在位置的活动幅度')+line(271,82,516,82,'#c9dcd9',13)+line(271,82,271+245*p,82,red,13)+label(390,125,fix(p*100,1)+'%',red);
 return [v+'°',g,'距北极 '+v+'°，相对幅度为 '+fix(p,3)+'。只有北极一直为零。'];
});
