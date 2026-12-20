'use strict';
function free(h){
 if(h<=0)return 0;
 if(h>=.5)return 1;
 let lo=0,hi=45;
 for(let i=0;i<60;i++){
  const y=(lo+hi)/2,l=1/Math.expm1(y);
  if(l*(l+1)*y-l>h)lo=y;else hi=y;
 }
 const y=(lo+hi)/2,l=1/Math.expm1(y);
 return (h+l)*y;
}
const get=id=>document.getElementById(id);
function plot(){
 const h=+get('value').value;
 let s='';
 const x=v=>46+460*v,y=p=>152-115*p;
 const red='#b4401a',blue='#15577e';
 function txt(a,b,v,c='#122a40'){s+='<text x="'+a+'" y="'+b+'" font-size="15" text-anchor="middle" fill="'+c+'">'+v+'</text>'}
 function ln(a,b,c,d){s+='<path d="M'+a+' '+b+'L'+c+' '+d+'" fill="none" stroke="#8fa8ba" stroke-dasharray="4 4"/>'}
 for(let p of [0,.5,1]){ln(46,y(p),598,y(p));txt(25,y(p)+5,p);}
 for(let v of [0,.25,.5,.75,1,1.2]){ln(x(v),37,x(v),152);txt(x(v),173,v)}
 txt(119,18,'长期正确率上界');txt(286,18,'任意读头',blue);txt(486,18,'内部参照',red);
 for(let [f,c] of [[free,blue],[v=>Math.min(v,1),red]]){
  let d='';
  for(let i=0;i<=480;i++){const v=i/400;d+=(i?'L':'M')+x(v)+' '+y(f(v))+' ';}
  s+='<path d="'+d+'" fill="none" stroke="'+c+'" stroke-width="3"/>';
  s+='<circle cx="'+x(h)+'" cy="'+y(f(h))+'" r="5.5" stroke="#fff" stroke-width="2" fill="'+c+'"/>';
 }
 get('budget').innerHTML=s;get('cost').textContent=h.toFixed(2);
 get('note').textContent='预算 h = '+h.toFixed(2)+'。允许任意读头时，最高为 '+(free(h)*100).toFixed(2)+'%。连内部参照也算进来，上确界为 '+(Math.min(h,1)*100).toFixed(2)+'%。'+(h===1?'此处红线的 100% 无法取到。':'两套模型允许的测量不同，见下页。');
}
get('value').oninput=plot;plot();
