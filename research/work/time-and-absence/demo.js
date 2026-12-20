'use strict';
const $=s=>document.getElementById(s);
const green='#126961',red='#a64722',grey='#405b5e',grid='#a9c0b8';
const line=(x,y,X,Y,color=grid,width=1,dash='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+color+'" stroke-width="'+width+'" stroke-dasharray="'+dash+'"/>';
const txt=(x,y,str,color=grey,anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" font-size="16" font-weight="500" fill="'+color+'">'+str+'</text>';
function go(){
 const a=+$('power').value, T=(-2-a)*Math.LN10/Math.SQRT2,X=t=>77+10.6*t,Y=u=>21+3.55*(-2-u);
 let p='';
 const ylabels=['0.01','10⁻¹⁰','10⁻²⁰','10⁻³⁰'];
 [-2,-10,-20,-30].forEach((e,i)=>{p+=line(X(0),Y(e),X(45),Y(e),i?grid:red,1.1,'5 4')+txt(66,Y(e)+5,ylabels[i],grey,'end')});
 for(let s=0;s<=45;s+=9)p+=txt(X(s),145,s);
 p+=line(X(0),Y(a),X(T),Y(-2),green,3.5)+line(X(T),Y(-2),X(T),Y(-30),red,1.2,'3 4')+'<circle cx="'+X(T)+'" cy="'+Y(-2)+'" r="5" fill="'+red+'"/>'+txt(578,145,'s')+txt(550,113,'纵轴为 x 与 1 的差',grey,'end');
 $('leave').innerHTML=p;$('pwr').textContent=a;
 $('when').innerHTML='由 δ = 10<sup>'+a+'</sup> 出发，x 的偏差达到 1% 只需 <strong>'+T.toFixed(3)+'</strong> 个时间单位。若 δ 恰为 0，整条解保持静止。';
}
function cone(){
 const t=+$('shift').value,y=149-21*t,x=(y-15)*1.7;
 let p='<polygon points="280,'+y+' '+(280-x)+',15 '+(280+x)+',15" fill="#b0d7c8"/>';
 p+=line(30,149,561,149)+line(280,149,280,9,green,1,'3 4');
 for (const d of [-1,1])p+=line(280,149,280+d*134*1.7,15,red,3)+line(280,y,280+d*x,15,green,2);
 p+='<circle fill="'+red+'" cx="280" cy="149" r="5"/>'+txt(280,39,'未来观测锥',green)+txt(49,58,'向外的光',red)+txt(521,58,'向外的光',red)+txt(552,143,'空间')+txt(280,165,'激发');
 $('cone').innerHTML=p;$('sout').textContent=t.toFixed(1);
}
$('power').oninput=go;$('shift').oninput=cone;go();cone();
function drawEcho(){
 const T=+$('flip').value, R=2*T+1;
 const pos=t=>52+(t+1)/(R+1)*513;
 let p=line(52,186,568,186,grey,1.3)+line(52,42,52,186,grey,1.3)+txt(40,46,'1',grey,'end')+txt(40,190,'0',grey,'end');
 const branch=(later,color)=>{
   let d='';
   for(let j=0;j<=300;j++){
     let t=-1+j/300;
     let val=t===0?0:Math.exp(1+1/t);
     d+=(j?'L':'M')+pos(later?2*T-t:t)+' '+(186-144*val)+' ';
   }
   return '<path d="'+d+'" fill="none" stroke="'+color+'" stroke-width="3.4"/>';
 };
 p+=line(pos(0),186,pos(R),186,green,3.6)+line(pos(T),36,pos(T),186,red,1.7,'5 5')+
 line(pos(T),182,pos(2*T),182,red,1.8,'4 4')+branch(false,green)+branch(true,red);
 p+=txt(57,24,'原读数',green,'start')+txt(pos(T),24,'交换',red)+txt(pos(R),24,'恢复原读数',red,'end')+
 txt(pos(-1),211,'−1')+txt(pos(0),211,'0')+txt(pos(T),211,T.toFixed(2),red)+txt(pos(R),211,R.toFixed(2),red)+txt(601,210,'t');
 p+=txt(pos(T)-15,123,'保持静止',green,'end')+txt(pos(T)+20,93,'交换后重现',red,'start');
 $('echo').innerHTML=p;$('ft').textContent=T.toFixed(2);
 $('revival').innerHTML='交换前已经静止了 '+T.toFixed(2)+' 个时间单位。交换后再等 '+T.toFixed(2)+' 个单位，读数才开始偏离零。在 <strong>t = '+R.toFixed(2)+'</strong>，读数恢复到起点。若省略交换，读数始终为零。';
}
$('flip').oninput=drawEcho;drawEcho();
