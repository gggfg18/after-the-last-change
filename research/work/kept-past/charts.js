'use strict';
const el=id=>document.getElementById(id), val=id=>Number(el(id).value), label=(id,s)=>{el(id).textContent=s};
const pos='#09615e',alt='#bb4c1e',blue='#4269a1',pale='#baceca',ink='#1e4046';
function plot(id,h,description,s){el(id).innerHTML='<svg viewBox="0 0 570 '+h+'" role="img" aria-label="'+description+'"><g fill="'+ink+'" font-size="18">'+s+'</g></svg>'}
function rect(x,y,w,h,fill){return '<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="3" fill="'+fill+'"/>'}
function text(x,y,t,a='start',c=ink){return '<text x="'+x+'" y="'+y+'" fill="'+c+'" text-anchor="'+a+'">'+t+'</text>'}
function line(x,y,l,h,c=pale){return '<path d="M'+x+' '+y+'L'+l+' '+h+'" stroke="'+c+'" stroke-width="1.2" fill="none"/>'}
function curve(a,c){return '<polyline points="'+a.map(q=>q.join(',')).join(' ')+'" stroke="'+c+'" stroke-width="3.5" fill="none" stroke-linejoin="round"/>'}
const data=/*SIGNALS*/;
function first(){
 let t=val('date'),i=t+150,d=data[i],X=j=>46+j*2.56,Y=v=>204-77*v;
 let s=rect(X(150),9,X(195)-X(150),196,'#d3e6df')+text(X(150)+11,39,'静止段');
 for(let j of [0,1,2])s+=line(44,Y(j),548,Y(j))+text(33,Y(j)+5,j,'end');
 for(let j of [-150,-100,-50,0,45])s+=text(X(j+150),230,(j/100).toString(),'middle');
 let colors=[alt,pos,blue];
 for(let j=0;j<3;j++)s+=curve(data.map((q,l)=>[X(l),Y(q[j])]),colors[j]);
 s+=line(X(i),10,X(i),209,ink)
 for(let j=0;j<3;j++)s+='<circle cx="'+X(i)+'" cy="'+Y(d[j])+'" r="'+(6-j)+'" fill="'+colors[j]+'" stroke="white"/>'
 label('timeval',(t/100).toFixed(2));label('signal','信号　'+d[0].toFixed(3));label('stored','存位　'+d[1].toFixed(3));label('copy','校验位　'+d[2].toFixed(3))
 let h=t<-110?0:t<-67?1:t<0?2:3;
 label('stage',['两处都是空白','开始写入','输入不再直接写入','进入永久静止'][h])
 label('stageinfo',['沿无限过去反推，存位如果一开始就有非零内容，数值便会超出允许范围。这里可以从方程证明它们是空白。','只有存位直接接到原信号。校验位跟着存位变化，因此稍有滞后。存位按最终值归一，过程中可以高于一。','写入门已关。原信号继续耗尽，两个存位仍在缓慢调整。接近零点时，图上四舍五入后的数值看似不动，精确解尚在变化。','此后无论取哪一张切片，三项都完全相同。改动任意一份记录，都需要这套模型已不允许发生的新变化。'][h])
 plot('track',243,'输入、存位、校验位的演化。当前时间 '+t/100,s)
}
function choose(n,k){let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r}
function second(){
 let n=val('count');el('prior').max=10*n-1;let a=val('prior'),d=a/10,k=(a==0?0:Math.floor(d)+1);
 label('num',n);label('observed',d.toFixed(1));
 let s=text(15,22,'名单数'),w=526/(n+1),peak=choose(n,Math.floor(n/2)),total=0;
 for(let j=0;j<=n;j++){
   let b=choose(n,j),h=116*b/peak,x=18+(j+.5)*w;
   s+=rect(x-w*.35,174-h,w*.70,h,j<k?pale:pos)+text(x,165-h,b,'middle',j<k?'#546c6e':pos)+text(x,198,j,'middle');
   if(j>=k)total+=b;
 }
 s+=line(15,175,555,175)+text(282,228,'真正写过的组数','middle')
 label('lower','至少写过　'+k+' 组');label('candidates','仍有　'+total+' 种名单')
 label('counttitle',k==n?'所有记录都写过':k?'可以排除一部分历史':'没有排除任何历史')
 label('countinfo',k==n?'观测值已经大到不能只靠较少的组产生。这份外加证据足够证明全部记录的来历。':k?'每组的贡献都严格小于一。现有资料足以给出最低组数，仍然可能不知道具体是哪几组。':'测到零只能说明取样时没有活跃组。真实的写入可能都在此前完成。')
 plot('grid',238,'从'+(2**n)+'种写入名单中还剩'+total+'种',s)
}
function third(){
 let n=10**val('copies'),b=val('reliability')/50-1,price=-Math.log1p(-b*b)/(4*Math.PI);
 label('acc',val('reliability')+'%');label('total',n)
 let aa=0,bb=0,s='',x=i=>75+454*Math.log10(i)/4,y=m=>205-178*m/10;
 let A=[],B=[];
 for(let k=1;k<=10000;k++){aa+=1/k;bb+=1/(k*k);if(k<=80||k%20===0){A.push([x(k),y(aa)]);B.push([x(k),y(bb)])}if(k==n){label('linear','匀速下界　'+(price*aa).toFixed(price<.0001?6:4));label('square','平方日期下界　'+(price*bb).toFixed(price<.0001?6:4))}}
 for(let j of [0,5,10])s+=line(74,y(j),538,y(j))+text(65,y(j)+6,(price*j).toFixed(price<.0001?5:price<.001?4:3),'end')
 for(let j of [1,10,100,1000,10000])s+=text(x(j),230,j,'middle')
 s+=line(x(n),22,x(n),205,ink)+curve(A,alt)+curve(B,pos)+text(89,40,'能量下界')+text(331,82,'匀速', 'start',alt)+text(331,162,'平方日期','start',pos)+text(300,255,'副本数','middle');
 plot('budget',268,'能量下界随副本数增长，两种截止日期的比较',s)
}
for(let [id,f] of [['date',first],['count',second],['prior',second],['copies',third],['reliability',third]]){el(id).addEventListener('input',f);f()}
