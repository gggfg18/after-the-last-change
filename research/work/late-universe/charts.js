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


const seq=(n,f)=>Array.from({length:n+1},(_,i)=>f(i/n));
const plot=(id,X,Y,mx,my,func,t,info,fx=n=>+n.toPrecision(3),rest='')=>{
 const x=k=>57+535*k/mx,y=k=>139-121*k/my;
 let s=axis(X,Y,x,y,0,mx,0,my,fx)+line(57,18,57,139);
 for(const [f,c] of func)s+=path(seq(390,u=>[x(mx*u),y(f(mx*u))]),c);
 s+=line(x(t),y(0),x(t),y(my),gray,1,'3 4');
 for(const [f,c] of func)s+=dot(x(t),y(f(t)),c,5)
 fig(s+rest,id,info)
}


function graph(id,X,Y,lo,hi,base,top,data,t,info,ylabel=String,xlabel=String,logarithm=false){
 const T=logarithm?Math.log: (x=>x);
 const x=k=>67+520*(k-lo)/(hi-lo), y=k=>136-117*(T(k)-T(base))/(T(top)-T(base));
 let s=line(67,19,67,136);
 for(let b of Y)s+=line(67,y(b),587,y(b))+txt(58,y(b)+5,ylabel(b),gray,'end',16)
 for(let k of X)s+=txt(x(k),159,xlabel(k),gray,'middle',16)
 s+=line(x(t),18,x(t),136,gray,1,'4 4');
 for(let [f,c,step,detail] of data){
   let pts=[];
   for(let i=lo;i<=hi;i+=step){
     if(detail=='step'&&i>lo)pts.push([x(i),y(f(i-step))]);
     pts.push([x(i),y(f(i))]);
   }
   s+=path(pts,c)
   if(detail=='points')for(let [a,b] of pts)s+=dot(a,b,c,3.5)
   s+=dot(x(t),y(f(t)),c,6)
 }
 fig(s,id,info)
}

const poly=(points,c)=>'<polygon fill="'+c+'" points="'+points.map(p=>p.join(',')).join(' ')+'"/>';
bind('later',(v,o)=>{
 const n=2**(v/4),d=1/n,h=130*d,x=180,y=15;
 label(n.toFixed(2)+' 倍',o);
 let s=poly([[50,145],[180,15],[310,145]],'#dce7e9')+poly([[x-h,y+h],[x,y],[x+h,y+h]],'#a7cdd4')+poly([[x,y],[x-h/2,y+h/2],[x,y+h],[x+h/2,y+h/2]],'#236174');
 s+=line(180,15,180,149,'#183744',1,'3 3')+dot(180,15,gold,5)+dot(x,y+h,gold,5);
 s+=line(182,15,336,15,gold)+txt(345,20,'无限未来的共形终点',gold,'start',16);
 s+=line(184,y+h,332,64,blue,1,'4 4')+txt(345,69,'今天才出发',blue,'start',16);
 s+=txt(345,112,'剩余共形时间',gray,'start',16)+txt(345,140,pct(d,2),green,'start',23);
 fig(s,'cone','以最早的出发日为基准，剩余共形时间为 '+pct(d,2)+'。浅灰是原来可收信的范围。这里用两维剖面表示时空。')
})
bind('rho',(r,o)=>{
 const a=k=>50+100*Math.asin(k/100)/Math.PI;
 label((r/100).toFixed(2),o)
 graph('signs',[-95,-75,-50,-25,0],[0,25,50],-95,0,0,51,[[a,blue,.5]],r,'同号 '+a(r).toFixed(2)+'%，异号 '+(100-a(r)).toFixed(2)+'%。两次单独看都只有一半机会见到正号。',n=>n+'%',n=>(n/100).toFixed(2))
})
bind('err',(r,o)=>{
 const a=k=>1e3*(Math.log(2)+k/1e3*Math.log(k/1e3)+(1-k/1e3)*Math.log(1-k/1e3)),lim=1e3*(Math.PI**4/90)/(2*(1-Math.PI**2/72)**2*48**2);
 label((r/10).toFixed(1)+'%',o)
 graph('rate',[470,480,490,500],[0,.5,1,1.5],470,500,0,1.9,[[a,gold,.25],[()=>lim,green,1]],r,'目标错率 '+(r/10).toFixed(1)+'%。橙线为所需证据 '+a(r).toFixed(3)+'，绿线为上界 '+lim.toFixed(3)+'，均放大一千倍。'+(a(r)>lim?'目标低于长期可达范围。':'这条不等式无法排除该目标。'),n=>n,n=>n/10+'%')
})
bind('prec',(k,o)=>{
 let y=x=>100*x/(x+20);
 label((k/10).toFixed(1)+' 倍',o)
 graph('silent',[0,10,20,30],[0,20,40,60],0,30,0,64,[[y,gold,.25]],k,'对所有时刻对，误差上限为 '+(k/10).toFixed(1)+' × 10⁻¹²。允许有限次翻转的最大比例为 '+y(k).toFixed(2)+'%。',n=>n+'%',n=>n/10)
})
const mult=n=>Math.round(n).toLocaleString('zh-CN');
bind('halves',(k,o)=>{
 label(k+' 次',o)
 graph('samples',[0,3,6,9,12],[0,3,6,9,12,15],0,12,0,15,[[n=>2*n*Math.log10(2),blue,.25],[n=>4*n*Math.log10(2),gold,.25]],k,'纵轴为倍率的常用对数。减半 '+k+' 次，常量位移的主导项放大 '+mult(2**(2*k))+' 倍，热态放大 '+mult(2**(4*k))+' 倍。')
})
bind('decades',(k,o)=>{
 const n=2**(k/4);
 label(n.toFixed(2)+' 倍',o)
 graph('detect',[0,4,8,12,16],[0,1,2,3,4],0,16,0,4,[[n=>n/4*3*Math.log10(2),blue,.25]],k,'横轴为膨胀率缩小的倍数，纵轴为所需格数倍率的常用对数。总格数的三次方主导项放大约 '+n.toFixed(2)+'³ ≈ '+(+((n**3).toFixed(1)))+' 倍。',String,n=>2**(n/4))
})
bind('pulse',(m,o)=>{
 let peak=(1+4/m)**2,top=Math.ceil(peak*1.1*2)/2;
 label(m+' 对',o)
 let y=k=>136-113*k/top,x=k=>65+516*k/m;
 let s=line(65,23,65,136),pts=[[65,136]];
 for(let k of [0,top/2,top])s+=line(65,y(k),581,y(k))+txt(56,y(k)+5,+k.toFixed(2),gray,'end');
 for(let i=0;i<m;i++){
   for(let j=1;j<=40;j++){
    let amp=(i+(j<=20?5*j/20:5-4*(j-20)/20))/m;
    pts.push([x(i+j/40),y(amp**2)])
   }
 }
 s+=path(pts,blue)+dot(x(m-.5),y(peak),gold,5)+dot(x(m),y(1),green,5)+txt(65,157,'开始')+txt(581,157,'结束')+txt(304,15,'峰值 '+peak.toFixed(2)+'　 /　 终值 1',gold)
 fig(s,'steps','最高场能量为终值的 '+peak.toFixed(2)+' 倍。纵轴按当前峰值调整，横轴是操作进度。未计控制器的能耗。')
})
