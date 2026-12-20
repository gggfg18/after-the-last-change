'use strict';
const el=id=>document.getElementById(id), val=id=>Number(el(id).value);
const pos='#0a6664',alt='#b64b1d', pale='#cee2de',ink='#1e4046';
function plot(id,h,description,s){el(id).innerHTML='<svg viewBox="0 0 570 '+h+'" role="img" aria-label="'+description+'"><g fill="'+ink+'" font-size="19">'+s+'</g></svg>'}
function rect(x,y,w,h,fill){return '<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="3" fill="'+fill+'"/>'}
function text(x,y,t,a='start',c=ink){return '<text x="'+x+'" y="'+y+'" fill="'+c+'" text-anchor="'+a+'">'+t+'</text>'}
function label(id,s){el(id).textContent=s}
function first(){
 let n=val('ways'),s='';label('waysval',n);
 for(const [y,k,t] of [[18,2,'按类别'],[82,n+1,'按代表数']]){
   let w=440/k;s+=text(7,y+28,t);
   for(let i=0;i<k;i++)s+=rect(116+w*i,y,w-3,43,i?alt:pos)+text(116+w*(i+.5)-1.5,y+29,i?(k==2?'继续':i):'停','middle','#fff');
 }
 let r=(100/(n+1)).toFixed(1)+'%';label('rep','按代表数　'+r);plot('bars',146,'两类等权停下占一半，按代表数停下占'+r,s)
}
function second(){
 let b=val('mix')/100,a=(1-b)/3,s='';label('mixval',val('mix')+'%');
 const data=[a,a,a,b];
 for(let i=0;i<4;i++){
  const y=14+47*i;
  s+=text(5,y+21,'000 与 '+['110','101','011','111'][i]);
  s+=rect(142,y,338,27,pale)+rect(142,y,338*data[i],27,i==3?alt:pos)+text(555,y+21,data[i].toFixed(3),'end')
 }
 s+='<path stroke="#495452" stroke-dasharray="4 4" stroke-width="1.5" d="M226.5 4V186"/>'+text(226.5,210,'1/4','middle')
 label('worst','最大差值　'+Math.max(...data).toFixed(3));label('total','四项和　1.000')
 plot('pairs',218,'四项归一合并差为'+data.map(x=>x.toFixed(3)).join('，'),s)
}
function third(){
 let b=val('corr')/100,k=Math.sqrt(2/3),x=63+b*456,y=210-b*k*194;
 let s='<path stroke="#bfd7d0" d="M63 16H519M63 113H519M63 210H519"/><path fill="none" stroke="#588882" stroke-width="2" d="M63 12V210H532"/>';
 s+='<path d="M63 210L519 '+(210-k*194)+'V210Z" fill="#b8dcd2" opacity=".63"/><path d="M63 210L519 '+(210-k*194)+'" stroke="'+pos+'" stroke-width="4"/><path d="M63 '+y+'H'+x+'V210" stroke="'+alt+'" fill="none" stroke-dasharray="5 4" stroke-width="2"/><circle cx="'+x+'" cy="'+y+'" r="7" fill="'+alt+'"/>'
 for(let i=0;i<=2;i++){s+=text(43,216-97*i,i/2,'end')+text(63+228*i,238,i/2,'middle')}
 s+=text(72,39,'联合距离下界')+text(290,268,'原有相关强度','middle');
 let t=(k*b).toFixed(3);label('corrval',b.toFixed(2));label('bound','联合检验至少一对不小于　'+t)
 label('effect',b?'旧关系留下了差别':'恰好没有相关时')
 label('readout',b?'在达到下界的例子里，三对的距离都是 '+t+'。只看 S 始终看不出来。下界再小，只要严格为正，三条路就不可能对所有联合问题都一样。':'两边没有保留彼此的信息。可以写出四个正权分支，各自保持全部联合统计不变。这样的数学分解仍没有给出实际事件。')
 plot('trace',276,'相关强度'+b+'，三对中最大距离至少'+t,s)
}
for(const [name,render] of [['ways',first],['mix',second],['corr',third]]){el(name).addEventListener('input',render);render()}
