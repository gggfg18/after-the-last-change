'use strict';
const lookup=id=>document.getElementById(id),data=@@DATA@@;
const ink='#162f45',teal='#00695c',red='#af4026',blue='#2356a3',soft='#9eb3bb',gold='#fae2af';
function label(x,y,t,c=ink,n=15,align='middle'){
 return '<text x="'+x+'" y="'+y+'" font-size="'+n+'" fill="'+c+'" text-anchor="'+align+'">'+t+'</text>';
}
function line(x,y,u,v,c=soft,d='3 5',w=1){return '<path d="M'+x+' '+y+' L'+u+' '+v+'" stroke="'+c+'" stroke-dasharray="'+d+'" stroke-width="'+w+'"/>'}
function circle(x,y,r,c,f=c){return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+f+'" stroke="'+c+'" stroke-width="1.75"/>'}
function path(p,c,w=3){
 return '<path d="'+p.map(([x,y],i)=>(i?'L':'M')+x.toFixed(3)+' '+y.toFixed(3)).join(' ')+'" stroke="'+c+'" stroke-width="'+w+'" stroke-linejoin="round" fill="none"/>';
}
function interpolate(arr,x){
 if(x<arr[0][0]||x>arr.at(-1)[0])return null;
 let i=arr.findIndex(t=>t[0]>=x);
 if(!i)return arr[0][1];
 let [s,y]=arr[i-1],[t,z]=arr[i];
 return y+(z-y)*(x-s)/(t-s);
}
function branch(){
 const X=t=>57+(t+.8)*232,Y=a=>224-48*a,t=+lookup('now').value;
 let s='',txt=['加速膨胀','减速膨胀','转向收缩'],colors=[teal,blue,red];
 for(let a=0;a<=4;a++) s+=line(57,Y(a),593,Y(a))+label(41,Y(a)+5,a);
 for(let v of [-.5,0,.5,1,1.5]) s+=label(X(v),247,v===0?'今天':(v>0?'+':'')+v);
 s+=line(X(0),34,X(0),224,ink,'',1)+label(42,19,'尺度',ink,14)+label(141,19,'共同过去',ink,15);
 s+=path(data.past.map(([x,y])=>[X(x),Y(y)]),ink,3.6);
 s+=line(X(t),35,X(t),224,'#8e6b26','6 3',1.6);
 let notes=[];
 data.stats.forEach(({plot},i)=>{
  const a=interpolate(t<=0?data.past:plot,t);
  s+=label(285+131*i,19,txt[i],colors[i],16)+path(plot.filter(([x,y])=>x<=1.532).map(([x,y])=>[X(x),Y(y)]),colors[i],3);
  if(a!==null)s+=circle(X(t),Y(a),4.4,'#fff',t<=0?ink:colors[i]);
  notes.push(a===null?'经典解已结束':a.toFixed(3));
 });
 lookup('branches').innerHTML=s;
 lookup('nowval').textContent=t.toFixed(2);
 lookup('readout').textContent=t<=0?'三条历史完全重叠，此时的相对尺度均为 '+notes[0]+'。':
 '正平台为 '+notes[0]+'，零平台为 '+notes[1]+'。负平台'+(notes[2].includes('结束')?'的经典解已结束。':'为 '+notes[2]+'。');
}
function residuals(){
 const row=+lookup('which').value-1, X=k=>58+44*k,Y=u=>53-18*u;
 let s='';const r=data.observed[row];
 for(const u of [-2,0,2]) s+=line(33,Y(u),607,Y(u))+label(17,Y(u)+5,u);
 s+=line(X(row),9,X(row),96,gold,'',25);
 data.observed.forEach((a,i)=>{
   s+=circle(X(i),Y(a[0]),5,ink,'white')+circle(X(i),Y(a[1]),1.8,red)+label(X(i),113,i+1);
 });
 lookup('obs').innerHTML=s;
 lookup('whichval').textContent=row+1;
 lookup('obsnote').textContent='第 '+(row+1)+' 行。蓝圈 ΛCDM 偏差为 '+r[0].toFixed(3)+'σ，橙点三条共同历史均为 '+r[1].toFixed(3)+'σ。';
 document.querySelectorAll('.obs tbody tr').forEach((tr,i)=>tr.classList.toggle('hi',i===row));
}
function cost(){
 const j=+lookup('offset').value, rows=data.pairs,X=i=>60+i*99,Y=v=>142-5.5*v;
 let s=label(150,16,'等效独立数据套数',teal)+label(457,16,'右支转向时间（参考时间单位）',red);
 const y2=t=>142-t*12.3;
 for(let i of [0,10,20])s+=line(60,Y(i),557,Y(i))+label(50,Y(i)+4,'10^'+i,teal,13,'end');
 for(let t of [0,4,8])s+=label(575,y2(t)+4,t,red,14);
 s+=line(X(j),28,X(j),148,gold,'',26);
 const A=rows.map((r,i)=>[X(i),Y(Math.log10(r.samples))]),B=rows.map((r,i)=>[X(i),y2(r.turn)]);
 s+=path(A,teal,2.4)+path(B,red,2.4);
 rows.forEach((r,i)=>{s+=label(X(i),167,r.d,ink,14)+circle(...A[i],4,teal)+circle(...B[i],3.8,red,'white');});
 const row=rows[j];
 lookup('cost').innerHTML=s;lookup('offsetval').textContent=row.d;
 lookup('costnote').textContent='偏移为 '+row.d+'，一次判对约 '+(100*row.p).toFixed(6)+'%。提高至 90% 约需 '+row.samples.toExponential(2).replace('e+',' × 10^')+' 套等效数据。右支转向约在 '+row.turn.toFixed(3)+' 个参考时间单位后。';
}
function pulses(){
 const x=t=>310+t*34,Y=u=>106-490*u,P=s=>s>0?Math.exp(-s-1/s):0;
 let s=line(28,106,593,106,ink,'')+line(310,24,310,106,soft,'3 3');
 for(let k of [-8,-4,0,4,8])s+=label(x(k),128,k===0?'今天':k);
 const series=f=>Array.from({length:641},(_,i)=>{let t=i/40-8;return [x(t),Y(f(t))];});
 s+=path(series(t=>P(-t-2)),ink,2.8)+path(series(t=>t>=0?20*data.b*P(t-2):0).slice(320),red,2.8);
 s+=label(149,19,'共同的过去',ink,16)+label(460,19,'乙才有的新脉冲 × 20',red,16);
 lookup('arrival').innerHTML=s;
}
lookup('now').oninput=branch;lookup('which').oninput=residuals;lookup('offset').oninput=cost;
branch();residuals();cost();pulses();
