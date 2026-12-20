'use strict';
const e=id=>document.getElementById(id),teal='#075e59',red='#b34120',dark='#172e44',gray='#9bb4b4',bg='#edf3f1',pi=Math.PI;
const line=(x,y,u,v,c=gray,w=1.5,d='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>';
const dot=(x,y,r=6,c=teal,f=c)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+c+'" stroke-width="2" fill="'+f+'"/>';
const label=(x,y,s,c=dark,anchor='middle')=>'<text x="'+x+'" y="'+y+'" font-size="16" text-anchor="'+anchor+'" fill="'+c+'">'+s+'</text>';
function curve(a,b,fx,fy,c=teal,n=180){let p=[];for(let i=0;i<=n;i++){let t=a+i*(b-a)/n;p.push(fx(t)+','+fy(t))}
return '<polyline points="'+p.join(' ')+'" fill="none" stroke="'+c+'" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round"/>'}
function show(k,g,fn){let input=e(k);function go(){let [out,svg,note]=fn(+input.value);e(g).innerHTML=svg;e(k+'out').textContent=out;e(g+'info').textContent=note}input.oninput=go;go()}

const fix=(x,n=2)=>x.toFixed(n).replace('-','−');


const ratio=d=>(1+2*Math.sin(pi*d/180)**2)/6
const contrast=(t,f)=>(t*f-1)*Math.sin(t)/(4*Math.hypot(1,t*f-1))
const sum=n=>Array.from({length:n},(_,j)=>1/(j+1)**2).reduce((s,v)=>s+v,0)
show('choice','branch',k=>{
let s=line(20,85,154,85,dark,3)+dot(154,85,5,dark)+label(82,68,'全部过去')+label(154,117,'共同截面',dark)
const titles=['① 持续活动','② 间歇活动','③ 类时消失']
for(let i=1;i<=3;i++){
 let c=k===i?red:'#648483', y=85+58*(i-2)
 s+=line(154,85,268,y,c,k===i?3:1.5)+label(283,y+6,titles[i-1],c,'start')
 if(i===2)for(let j=0;j<6;j++)s+=line(409+23*j,y,409+23*j+19/(1+j*.7),y,c,6)
 else s+=i===1?line(409,y,542,y,c,5):curve(0,5,x=>409+26*x,x=>y-10*Math.sin(2*pi*x),c)
}
return [k+' / 3',s,['','① 后来持续恢复，沿共动线可以累积任意长的固有时。','② 无穷多次恢复，普通活动的总增量却可以有限。','③ 永久失去类时方向，但物质场仍留下可区分的变化。'][k]]
})
show('strength','extra',k=>{
let b=k/400,q=6*b*b,s=line(280,25,280,138,dark)+label(148,41,'扭率项',teal)+label(416,41,'物质项',red)
s+='<rect x="'+(280-555*q)+'" y="62" width="'+555*q+'" height="33" fill="'+teal+'"/><rect x="280" y="62" width="'+555*q+'" height="33" fill="'+red+'"/>'
s+=label(145,123,'− '+fix(q,4),teal)+label(412,123,'+ '+fix(q,4),red)+label(280,155,'合计为零')
return [k+'%',s,'两项的绝对值都是 '+fix(q,4)+'。把强度降到零，几何和主标量仍可以保持原样。']
})
show('early','record',k=>{
let s=''
for(let i=0;i<2;i++){
 const a=i?0:pi*k/180,x=i?424:143,y=99
 s+=line(x-76,y,x+76,y)+line(x,y-75,x,y+10)+line(x,y,x+63*Math.cos(a),y-63*Math.sin(a),i?teal:red,4)+dot(x+63*Math.cos(a),y-63*Math.sin(a),5,i?teal:red)+label(x,142,(i?'后段  ':'早段  ')+fix(i?1/6:ratio(k),3),i?teal:red)
}
return [k+'°',s,'早段的关系值是 '+fix(ratio(k),3)+'。后段始终是 0.167。只交给你后段，就不能唯一还原早段。']
})
show('pulses','total',n=>{
const x=i=>40+493*Math.log(i)/Math.log(100),y=z=>146-69*z
let s=line(40,146,535,146)+line(40,18,40,146)+line(40,y(pi*pi/6),535,y(pi*pi/6),red,1.7,'6 5')+label(537,21,'上界 1.645',red,'end')
let v=0;for(let j=1;j<=n;j++){let q=v;v+=1/j**2;s+=line(x(j),y(q),x(j),y(v),teal,2.8);if(j<n)s+=line(x(j),y(v),x(j+1),y(v),teal,2.8)}
for(let j of [1,2,5,10,25,50,100])s+=label(x(j),168,j)
s+=dot(x(n),y(v),5,red)+label(304,108,'横轴为段数，按对数排列',dark)
return [n+' 段',s,'前 '+n+' 段共累积 '+fix(v,4)+'。每次都会增加，总和仍小于 1.645。']
})
show('turn','phase',d=>{
const b=t=>(2+Math.sin(pi*t/180))/10,x=t=>57+t*1.28,y=t=>125-300*b(t)
let s=line(57,127,523,127,teal,3)+curve(0,360,x,y,red)+line(x(d),y(d),x(d),127,gray,1.4,'5 5')+dot(x(d),y(d),6,red)+dot(x(d),127,5,teal)+label(286,154,'整段沿核的累计量为零',teal)+label(393,43,'额外场的振幅',red)
return [d+'°',s,'振幅 '+fix(b(d))+'，辅助向量的平方为 '+fix(-1.5+6*b(d)**2,3)+'。横轴只标一圈内的次序，没有预定周期。']
})
show('travel','ray',t=>{
let x=s=>30+12*s,y=q=>88-212*q
let s=curve(2,42,x,z=>y(contrast(z,.25)),red,460)+line(x(2),y(0),x(42),y(0),teal,3)+line(x(t),18,x(t),143,gray,1.6,'4 4')+dot(x(t),y(contrast(t,.25)),6,red)+dot(x(t),y(0),5,teal)+label(150,163,'固定地点',red)+label(408,163,'移动路径',teal)
return [t,s,'同一标签下，固定位置的振幅为 '+fix(contrast(t,.25),3)+'，移动路径上的振幅一直为 0.000。']
})
show('mix','weight',k=>{
let s='<rect x="45" y="65" width="'+4.8*k+'" height="38" fill="'+teal+'"/><rect x="'+(45+4.8*k)+'" y="65" width="'+4.8*(100-k)+'" height="38" fill="'+red+'"/>'
s+=label(45,41,'第一份律　'+k+'%',teal,'start')+label(525,41,'第二份律　'+(100-k)+'%',red,'end')+label(285,140,'允许的历史集合保持不变')
return [k+'%',s,'按这次分配，标量在整个未来端趋于其上限的概率是 '+k+'%。数值来自选择的权重。']
})
