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



function stored(t) {
 let a=0,b=0,c=1,x=0,y=0,z=1;
 for(let k=1;k<=24;k++){
    [x,y,z]=[(2*y-z)*t/k,-2*x*t/k,(x-z)*t/k];a+=x;b+=y;c+=z
 }
 return [a*a+b*b,c*c];
}
bind('instant',(v,o)=>{
 let u=v/100,t=u-.5;label('s = '+(t+1).toFixed(2),o);
 const x=n=>57+535*n,y=n=>139-121*n/2.45;
 let s=axis([.5,.75,1,1.25,1.5],[0,1,2],a=>x(a-.5),y,.5,1.5,0,2.45);
 const values=seq(240,z=>stored(z-.5));
 for(let i of [1,0]){
   let c=i?gold:blue;
   s+=path(values.map((w,k)=>[x(k/240),y(w[i])]),c)+dot(x(u),y(stored(t)[i]),c,5.5)
 }
 s+=line(x(u),12,x(u),139,gray,1,'3 4');
 fig(s,'energy','场能 '+stored(t)[0].toFixed(4)+'，电流储能 '+stored(t)[1].toFixed(4)+'。以 s = 1 那一刻的储能为单位。')
})
function decay(k,t) {
 const c=k/2,z=Math.sqrt(Math.abs(c*c-4));
 const f=z===0?1:c>2?Math.cosh(z*t):Math.cos(z*t);
 const g=z===0?t:(c>2?Math.sinh(z*t):Math.sin(z*t))/z;
 return Math.exp(-2*c*t)*(4*g*g+(f+c*g)**2)
}
bind('rate',(v,o)=>{
 const k=v/10;label(k.toFixed(1),o)
 plot('drag',[0,1,2,3,4],[0,.5,1],4,1.05,[[t=>decay(4,t),gold],[t=>decay(k,t),blue]],2,
 '经过 2 个时间单位，蓝线还剩 '+pct(decay(k,2),3)+'，橙线还剩 '+pct(decay(4,2),3)+'。',n=>100*n+'%')
})
function angle(L){return Math.atan(2/(L*L))*180/Math.PI}
bind('ell',(L,o)=>{
 label('ℓ = '+L,o)
 const w=2/L**2,a=angle(L),r=66,cx=152,cy=83;
 let s='<circle cx="'+cx+'" cy="'+cy+'" r="'+r+'" fill="none" stroke="#b7cdd1" stroke-width="2"/>';
 s+=line(42,cy,265,cy)+line(cx,6,cx,162)+txt(270,cy+5,'电',gray,'start')+txt(165,18,'磁',gray,'start');
 let u=r/Math.sqrt(1+w*w),v=u*w;
 s+=line(cx-u,cy+v,cx+u,cy-v,blue,2.4)+dot(cx+u,cy-v,gold,6)+dot(cx-u,cy+v,gold,6);
 s+=txt(345,35,'能停下的两个角度',gray,'start',17)+txt(345,81,a.toFixed(4)+'°',gold,'start',24)+txt(345,121,(180+a).toFixed(4)+'°',gold,'start',24);
 fig(s,'pair','选中任一橙点，距离停止还有 '+(1/L).toFixed(5)+' 个时间单位。圆上其余各点都不会在有限时间停下。')
})
const fraction=t=>t<2?.5+Math.exp(1/(t-2))/4:.5;
bind('day',(v,o)=>{
 const t=v/20;label('s = '+(t-2).toFixed(2),o);
 const x=k=>57+535*k/3,y=q=>139-121*(q-.325)/.35;
 let s=axis([-2,-1,0,1],[.35,.5,.65],a=>x(a+2),y,-2,1,.325,.675,n=>pct(n,0));
 s+=line(x(t),14,x(t),140,gray,1,'3 4');
 for(let [f,c] of [[fraction,blue],[z=>1-fraction(z),gold]])s+=path(seq(360,u=>[x(3*u),y(f(3*u))]),c)+dot(x(t),y(f(t)),c,5)
 fig(s,'rest','蓝色场占 '+pct(fraction(t),2)+'，橙色场占 '+pct(1-fraction(t),2)+'。两份场合计的能量不变。')
})
const sci=(value,places)=>{const [mantissa,k]=value.toExponential(places).split('e');return mantissa+' × 10'+Array.from(k,s=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(s)]).join('')};
const heat=L=>1.5*Math.exp(-2*L)*(1+L**4/4);
bind('split',(L,o)=>{
 label('ℓ = '+L,o);const x=n=>57+535*(n-16)/48,y=n=>139-121*(n+51)/44;
 const z=u=>Math.log10(heat(u));
 let s=axis([16,24,32,40,48,56,64],[-10,-20,-30,-40,-50],x,y,16,64,-51,-7)
 s+=path(seq(250,u=>[x(16+48*u),y(z(16+48*u))]),blue)+line(x(L),14,x(L),139,gray,1,'3 4')+dot(x(L),y(z(L)),gold,6)
 fig(s,'tiny','距原定停止还剩 '+(1/L).toFixed(5)+'。两条路各自还要转移的热量密度为 '+sci(heat(L),3)+'。')
})
function rem(L) {
 let h=L*L-2*L+4/(L*L),w=2/(L*L),a=(h+Math.sqrt(h*h-16))/2,b=4/a;
 let ms=(a*w-2)/(a-b),slow=ms*Math.exp(-b/L),fast=(w-ms)*Math.exp(-a/L);
 return (((a*fast+b*slow)/2)**2+(fast+slow)**2)/(1+w*w)
}
bind('ceiling',(L,o)=>{
 label('ℓ = '+L,o);const x=q=>57+535*(q-6)/64,y=q=>139-(q+11)*121/9;
 const z=l=>Math.log10(rem(l));
 let s=axis([6,20,30,40,50,60,70],[-3,-5,-7,-9,-11],x,y,6,70,-11,-2)
 s+=path(seq(350,u=>[x(6+64*u),y(z(6+64*u))]),gold)+line(x(L),14,x(L),139,gray,1,'3 4')+dot(x(L),y(z(L)),blue,6)
 fig(s,'remains','在原本的停止日，限制响应的模型仍保留截平时场能的 '+sci(rem(L),4)+' 倍。')
})
