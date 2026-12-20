'use strict';
const $=s=>document.getElementById(s);
const green='#126961',red='#aa4b24',grey='#455e60',grid='#b2c9c1';
const line=(x,y,X,Y,color=grid,width=1,dash='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+color+'" stroke-width="'+width+'" stroke-dasharray="'+dash+'"/>';
const txt=(x,y,str,color=grey,anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" font-size="16" font-weight="500" fill="'+color+'">'+str+'</text>';
function decay(){
 const n=Number($('rounds').value), L=Math.log10(2), X=i=>82+4.83*i,Y=log=>17+4.07*log;
 let a='';
 for(let j=0;j<=30;j+=10) a+=line(X(0),Y(j),X(100),Y(j))+txt(67,Y(j)+5,j?'10⁻'+['','¹⁰','²⁰','³⁰'][j/10]:'1',grey,'end');
 for(let j=0;j<=100;j+=20)a+=txt(X(j),163,j);
 a+=line(X(0),Y(0),X(100),Y(100*L),green,3)+line(X(n),Y(n*L),X(n),Y(30),red,1.6,'4 4')+'<circle r="6.2" fill="'+red+'" cx="'+X(n)+'" cy="'+Y(n*L)+'"/>';
 a+=txt(X(98),29,'纵轴为对数刻度',grey,'end')+txt(592,163,'n');
 $('decay').innerHTML=a;$('n').textContent=n;
 const expo=Math.floor(-L*n), coeff=10**(-L*n-expo);
 $('half').innerHTML=n===0?'初始比值为 1。横轴每增加一格，保证的上界就减半。':'经过 '+n+' 段 Δ，X 与起点的比值仍大于 0，上界 2<sup>−'+n+'</sup> 约为 <strong>'+coeff.toPrecision(4)+' × 10<sup>'+expo+'</sup></strong>。';
}
function paths(which){
 const one=which===0,delay=$('delay'),d=Number(delay.value);
 document.querySelectorAll('#choice button').forEach((b,i)=>b.setAttribute('aria-pressed',String(i===which)));
 delay.disabled=!one; $('d').textContent=one?d.toFixed(2):'不可离开';
 const X=s=>303+488*s, Y=h=>83-505*h;
 function curve(lo,hi,f,color){
  let line='';
  for(let i=0;i<=100;i++){const s=lo+(hi-lo)*i/100;line+=(i?' L':'M')+X(s)+' '+Y(f(s));}
  return '<path fill="none" stroke="'+color+'" stroke-width="3.4" d="'+line+'"/>';
 }
 let a=line(X(0),10,X(0),151,grid,1.3,'4 4')+line(X(-.5),Y(0),X(.53),Y(0),grey)+txt(31,24,'h')+txt(581,88,'s')+txt(59,171,'−0.5')+txt(303,171,'0')+txt(547,171,'0.5');
 a+=curve(-.5,0,s=>-(s**3),green)+line(X(0),Y(0),X(.5),Y(0),green,4)+txt(171,25,'共同的来路',green)+txt(434,61,'保持静止',green);
 if(one)a+=curve(d,.5,s=>-((s-d)**3),red)+txt(425,142,'也可以收缩',red);
 $('paths').innerHTML=a;
 $('legend').innerHTML=one?'甲允许沿绿线永久静止。另一条合法的未来在 d = '+d.toFixed(2)+' 后沿橙线转入收缩。':'乙只允许绿线。任何离开零点的解都必须使 h² 从零升高，与方程矛盾。';
}
$('rounds').oninput=decay;
$('delay').oninput=()=>paths(0);
document.querySelectorAll('#choice button').forEach((b,i)=>b.onclick=()=>paths(i));
decay();paths(0);
