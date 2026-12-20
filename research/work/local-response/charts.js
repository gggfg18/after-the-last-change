const $=s=>document.getElementById(s), nfmt=x=>x.toFixed(3);
function lengthAt(t,h){return h===0?t:-Math.expm1(-3*h*t)/(3*h)}
function factor(t){return t===0?1:Math.exp(-t*t*Math.exp(-1/t))}
function integral(t){
 const n=240,dx=t/n;
 let sum=factor(t)+factor(0);
 for(let j=1;j<n;j++) sum+=(j%2?4:2)*factor(dx*j);
 return sum*dx/3;
}
function plot(el,f,marker){
 const x=t=>35+111*t,y=z=>241-44*z;let svg='';
 for(let i=0;i<=5;i++)svg+='<path d="M35 '+y(i)+'H590" stroke="#b5ccc8"/><text x="17" y="'+(y(i)+6)+'" text-anchor="middle">'+i+'</text><text x="'+x(i)+'" y="269" text-anchor="middle">'+i+'</text>';
 svg+='<path d="M35 21V241H590" fill="none" stroke="#587a73"/>';
 svg+='<path d="M'+x(marker)+' 21V241" stroke="#536c73" stroke-dasharray="3 5"/>';
 for(let [fn,col] of [[t=>t,'#12645d'],[f,'#aa461e']]){
   let path='M35 241';
   for(let j=1;j<=200;j++)path+='L'+x(j/40)+' '+y(fn(j/40));
   svg+='<path d="'+path+'" fill="none" stroke="'+col+'" stroke-width="3.6"/><circle cx="'+x(marker)+'" cy="'+y(fn(marker))+'" r="6.5" stroke="white" stroke-width="2" fill="'+col+'"/>';
 }
 el.innerHTML='<g fill="#305856" font-size="18">'+svg+'</g>';
}
function plot1(){let h=+$('H').value;$('hread').value=h.toFixed(2);
 plot($('plot1'),t=>lengthAt(t,h),5);
 $('res1').textContent='固有时走过 5 个单位，场响应累计 '+nfmt(lengthAt(5,h))+'。'+(h?'它的极限为 '+nfmt(1/(3*h))+'。':'此时空间不膨胀，两条线完全重合。')}
function plot2(){let t=+$('T').value;$('tread').value=t.toFixed(2);
 plot($('plot2'),integral,t);$('res2').textContent='同一个坐标位置，平直世界走过 '+nfmt(t)+'，收缩世界走过 '+nfmt(integral(t))+'。'}
$('H').oninput=plot1;$('T').oninput=plot2;plot1();plot2();
