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

function graph(id,xmax,xs,min,max,ys,func,v,info,extra='',fx=String){
 const X=u=>58+532*u/xmax,Y=z=>133-107*(z-min)/(max-min)
 let body=axis(xs,ys,X,Y,0,xmax,min,max,fx)+line(58,26,58,133)
 for(let [fn,c] of func)body+=path(seq(200,t=>[X(t*xmax),Y(fn(t*xmax))]),c)
 body+=line(X(v),Y(min),X(v),Y(max),gray,1.2,'3 3')
 for(let [fn,c] of func)body+=dot(X(v),Y(fn(v)),c,5)
 fig(body+extra,id,info)
}

const percent=n=>pct(n,0),ticks=[0,.25,.5,.75,1], mid=[0,.2,.4,.6,.8,1];

const samples=@@SIGNALS@@;
const response=i=>t=>{
 let k=t*10,j=Math.floor(k),r=k-j;
 return samples[i][j]*(1-r)+samples[i][Math.min(400,j+1)]*r
}
bind('horizon',(v,o)=>{
 label('t = '+v,o);
 plot('age',[0,10,20,30,40],ticks,40,1,[[response(0),blue],[response(1),gold]],v,
 't = '+v+'　读到初始方向的概率，蓝线 '+pct(response(0)(v),2)+'，橙线 '+pct(response(1)(v),2)+'。两条曲线都从 100% 出发。',percent)
});
function histogram(id,entries,max,ticks,info){
 let X=(k,i)=>60+534*((k+.5)+(i===0?-.14:.14))/entries.length,Y=p=>137-116*p/max;
 let s=axis([],ticks,k=>k,Y,59,594,0,max,percent);
 entries.forEach(([name,l,r],k)=>{
   s+=txt((X(k,0)+X(k,1))/2,159,name);
   [l,r].forEach((p,i)=>{
     if(p>0)s+=line(X(k,i),137,X(k,i),Y(p),[blue,gold][i],Math.min(26,111/entries.length))
   })
 });
 fig(s,id,info)
}
const dimension=m=>2+3*m*(m+1);
bind('days',(m,o)=>{
 label(m+' 天',o);
 let hm=0,items=[];
 for(let j=1;j<=m;j++){hm+=1/j;items.push([j,2*(m+1-j)/(m*(m+1)),1/m])}
 let top=Math.ceil(20/(m+1))/10;
 histogram('dates',items,top,[0,top/2,top],
 '需要 '+dimension(m)+' 个正交方向。先等概率抽日期，首日完成记录是末日的 '+m+' 倍。纠偏后，一次查看恰好读到已完成记录的概率为 '+pct(m/((m+2)*hm),2)+'。')
});
const opposite=v=>Math.sin(Math.PI*v/2)**2;
bind('phase',(v,o)=>{
 label(v.toFixed(1)+' π',o);
 let b=opposite(v),a=1-b;
 histogram('record',[['＋ ＋',a,a/2],['＋ －',b,b/2],['－ ＋',0,b/2],['－ －',0,a/2]],1,ticks,
 '两台仪器的翻转率都是 '+pct(b)+'。第一答为“＋”的概率，蓝色为 100%，橙色只有 50%。')
});
const errors=[.13226934,.03193514,.00822633,.00207653],ds=[34,66,130,258];
bind('size',(v,o)=>{
 label(ds[v]+' 维',o);
 let s='';
 errors.forEach((e,i)=>{
   let y=22+41*i,c=i==v?gold:blue,end=87+388*e/.14;
   s+=txt(66,y+5,ds[i]+' 维',c,'end',16)+line(87,y,475,y,grid,11)+line(87,y,end,y,c,11)+txt(499,y+5,pct(e,4),c,'start',16);
 });
 fig(s,'device','钟为 '+ds[v]+' 维时，这 75 项测试中最大的迹距离为 '+errors[v].toFixed(6)+'。数字只代表测试过的设定。')
});
const slope=x=>x<=0?0:2/(2+x)/Math.tan(Math.PI/(2+x));
bind('windowLength',(v,o)=>{
 label(v.toFixed(1)+' s',o);
 plot('price',[0,2,4,6,8,10],[0,.2,.4,.6],10,.7,[[slope,blue],[x=>2/Math.PI,gold]],v,
 '查到过去间隔的 '+v.toFixed(1)+' 倍，蓝线的对数系数为 '+slope(v).toFixed(5)+'。橙线为无限期复查表的系数 0.63662。')
});
bind('radius',(v,o)=>{
 label('R = '+v,o);
 const X=s=>65+28*s,Y=r=>136-4.15*r;
 let s=axis([0,5,10,15],[0,10,20,30],X,Y,0,15,0,30);
 s+='<polygon points="'+[[X(0),Y(0)],[X(0),Y(v)],[X(15),Y(v+15)],[X(15),Y(0)]].map(q=>q.join(',')).join(' ')+'" fill="#155475" opacity=".14"/>';
 s+=line(X(0),Y(v),X(15),Y(v+15),blue,3)+line(X(0),Y(10),X(15),Y(25),gold,2.5,'6 4');
 s+=txt(502,45,'信号前沿',gold,'start',17)+txt(502,83,'接收边界',blue,'start',17)+txt(502,157,'调查时长',gray,'start',15)
 fig(s,'range','从 t = 10 开始、R = '+v+'。两条边界'+(v<10?'始终相差 '+(10-v)+'，向外传播的中心信号在外侧。':v>10?'始终相差 '+(v-10)+'，中心信号从起点就已在内侧。':'正好重合，有限大小的发射源仍需要另算。'))
});
