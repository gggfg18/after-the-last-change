let connected=true;
function chain(){
 const z=+$('phase').value,p=Math.sin(z*Math.PI*.5)**2;
 let pmf=[1];
 for(let i=0;i<9;i++)pmf=Array.from({length:i+2},(_,j)=>(pmf[j]||0)*(1-p)+(pmf[j-1]||0)*p);
 const prob=i=>!connected&&i>=3?0:pmf.slice(i).reduce((a,b)=>a+b,0);
 let s='';
 for(let j=0;j<10;j++){
  const x=9+60*j,v=prob(j),q=pmf[j];
  s+=box(x,23,51,66,'#cddfe5')+box(x,89-v*66,51,v*66,blue);
  s+=text(x+25,66,(v*100).toFixed(0)+'%',v>.58?'white':ink,14);
  s+=text(x+25,108,j?'格 '+j:'来源',ink,15)+box(x,19-q*18,51,18*q,red);
 }
 if(!connected)s+=line(184,2,184,113,red,3,'5 3');
 $('chain').innerHTML=s;
 $('phaseout').textContent=z.toFixed(3);
 $('chaintext').textContent='九格链。橙色短条是标记的位置概率，蓝色是写对概率。'+(connected?'复制正常':'第 3 次复制关闭')+'。第 5 格有 '+(100*prob(5)).toFixed(2)+'% 的机会读到来源。';
 document.querySelectorAll('#link button').forEach((b,i)=>b.setAttribute('aria-pressed',String(+!connected===i)));
}
function cones(){
 const z=+$('duration').value,n=+$('pieces').value;
 let s='',u=87;
 for(let i=0;i<=5;i++){const x=132+i*u;s+=line(x,19,x,124,grey,1,'4 4')+text(x,142,i?' '+i+'πa':'0',ink,15);}
 const vals=[z,Math.min(z,1),Math.min(z,n)];
 ['几何时长','只看首尾','分段相加'].forEach((v,i)=>{
    const y=9+40*i,w=vals[i]*u;
    s+=text(112,y+21,v,ink,16,'end')+box(132,y,w,28,[ink,red,blue][i]);
    if(i===2)for(let k=1;k<n;k++)s+=line(132+w*k/n,y,132+w*k/n,y+28,ice,2);
 });
 $('cones').innerHTML=s;
 $('durout').textContent=z.toFixed(2);$('piecesout').textContent=n;
 $('conetext').textContent='只看首尾得到 '+vals[1].toFixed(2)+'πa。分 '+n+' 段得到 '+vals[2].toFixed(2)+'πa。'+(n>=z?'每段都不超过半个大圆的光行时。这时恢复了全长。':'每段仍然太长。增加分段数，直到光锥不再丢失信息。');
}
document.querySelectorAll('#link button').forEach((b,i)=>b.onclick=()=>{connected=!i;chain()});
$('phase').oninput=chain;$('pieces').oninput=$('duration').oninput=cones;
chain();cones();
