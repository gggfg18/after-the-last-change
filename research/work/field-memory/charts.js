const $=id=>document.getElementById(id), pi=Math.PI, sig=/*SIGNAL*/;
const colors=['#07685f','#b44a1b'];
const X=v=>62+v*500, Y=v=>215-v*194;
function plot(id,xs,ys,sets,u,title,label,shade=''){
  let out='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 590 282" role="img" aria-label="'+title+'" font-family="Microsoft YaHei, sans-serif" font-size="17" fill="#315861">';
  out+=shade;
  for(const [v,t] of ys)out+='<path d="M62 '+Y(v)+'H562" stroke="#c1d6ce"/><text x="54" y="'+(Y(v)+6)+'" text-anchor="end">'+t+'</text>';
  for(const [v,t] of xs)out+='<text x="'+X(v)+'" y="242" text-anchor="middle">'+t+'</text>';
  out+='<text x="312" y="272" text-anchor="middle">'+label+'</text>';
  out+='<path d="M'+X(u)+' 16V215" stroke="#55666a" stroke-width="1.5" stroke-dasharray="5,4"/>';
  sets.forEach((a,j)=>{out+='<path d="'+a.map((v,i)=>(i?'L':'M')+X(i/(a.length-1)).toFixed(3)+' '+Y(v).toFixed(3)).join(" ")+'" fill="none" stroke="'+colors[j]+'" stroke-width="3.6"/>';});
  sets.forEach((a,j)=>{out+='<circle cx="'+X(u)+'" cy="'+Y(a[Math.round(u*(a.length-1))])+'" r="'+(6.8-j*2)+'" stroke="white" stroke-width="2" fill="'+colors[j]+'"/>';});
  $(id).innerHTML=out+'</svg>';
}
let adaptive=false;
function curve(t,s,h){return Math.min(1,h/(1/s+t*(pi-s)))}
function draw(){
  const t=10**Number($('age').value),s=adaptive?pi-1/t:pi*Number($('size').value);
  if(adaptive)$('size').value=s/pi;
  $('elapsed').textContent=t.toLocaleString('en-US',{maximumSignificantDigits:4});
  $('frac').textContent=adaptive?'1−1/(πt)':(s/pi*100).toFixed(1)+'%';
  $('near').setAttribute('aria-pressed',String(adaptive));
  const vals=Array.from({length:601},(_,i)=>10**(i/100)), scale=v=>1+Math.log10(v)/7;
  $('rule').textContent=adaptive?'半径随日期扩大，缺口为 1/t。':'半径在整条曲线上固定。';
  const sets=[false,true].map(r=>vals.map(x=>scale(curve(x,adaptive?pi-1/x:s,r?x:1))));
  plot('agechart',['1','10','100','10³','10⁴','10⁵','10⁶'].map((n,i)=>[i/6,n]),['1','10⁻²','10⁻⁴','10⁻⁶'].map((n,i)=>[1-2*i/7,n]),sets,Number($('age').value)/6,'固定间隔与日期翻倍时的区分优势尺度','候选日期 t');
  const show=x=>Number(x.toPrecision(3)).toString();
  $('fixed').textContent='固定间隔　'+show(curve(t,s,1));
  $('twice').textContent='日期翻倍　'+show(curve(t,s,t));
}
function front(){
  const i=Number($('when').value);
  $('day').textContent=(i/200).toFixed(3);
  plot('signal',Array.from({length:6},(_,i)=>[i/5,(i/5).toFixed(1)]),[0,.01,.02,.03,.04].map(v=>[v/.046,v.toFixed(2)]),[0,1].map(j=>sig.map(x=>x[j]*(j?10:1)/.046)),i/200,'消息在两个接收场的响应','脉冲发出后的时间','<rect x="62" y="21" width="100" height="194" fill="#d6e7e3"/><text x="112" y="55" text-anchor="middle">抵达前</text>');
  $('y').textContent='Y　'+sig[i][0].toFixed(7);
  $('z').textContent='Z　'+sig[i][1].toFixed(7);
}
$('age').oninput=draw;$('size').oninput=()=>{adaptive=false;draw()};
$('full').onclick=()=>{adaptive=false;$('size').value=1;draw()};
$('half').onclick=()=>{adaptive=false;$('size').value=.5;draw()};
$('near').onclick=()=>{adaptive=true;draw()};
$('when').oninput=front;draw();front();
