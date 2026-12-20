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
bind('age',(v,o)=>{
 let x=10**v
 label('10 的 '+v+' 次方',o)
 graph('pair',6,[0,1,2,3,4,5,6],-2,2,[-2,-1,0,1,2],[[t=>.3*t,green],[t=>-.2*t,gold]],v,
 '年龄尺度放大到 '+x+' 倍。按渐近幂律，占据数约为原来的 '+(x**.3).toFixed(2)+' 倍，平均激发能约为原来的 '+pct(x**(-.2))+'。',txt(171,16,'绿色 · 占据模式数',green)+txt(467,16,'橙色 · 剩余激发能',gold),y=>10**y)
})
bind('dim',(n,o)=>{
 label(n+' 态',o)
 let m=Math.floor(n*10/9),s=txt(6,42,'内部维数',blue,'start',17)+txt(6,122,'候选日期',green,'start',17)
 for(let i=1;i<=n;i++)s+=dot(88+21*i,36,blue,8.5)
 for(let i=1;i<=m;i++)s+=dot(88+21*i,116,green,8.5)
 s+=txt(578,42,n+' 态',blue)+txt(578,122,m+' 天',green)
 fig(s,'window','只有 '+n+' 维时，每个日期分别要求九成正确，至多支持 '+m+' 个答案范围互不相交的候选日期。上限未必能达到。')
})
bind('slope',(n,o)=>{
 let b=n/10;label('b = '+b.toFixed(1),o)
 let X=v=>58+(v-1.5)*258
 let s=''
 for(let [r,a,ok,desc] of [[0,2,n>20,'有限热量且越来越准'],[1,3,n>30,'还要求最终不倒退']]){
 let y=47+r*75
 s+=line(58,y,574,y,'#c5d6d6',8)+line(X(a),y,574,y,green,8)+dot(X(a),y,'white',4)+txt(58,y-21,desc,blue,'start',16)+txt(574,y-21,ok?'可以':'不行',ok?green:gold,'end',17)
 }
 for(let v of [1.5,2,2.5,3,3.5])s+=txt(X(v),154,v)
 s+=line(X(b),34,X(b),63,gold,2,'4 3')+line(X(b),109,X(b),136,gold,2,'4 3')+dot(X(b),47,gold,6)+dot(X(b),122,gold,6)
 fig(s,'heat','b = '+b.toFixed(1)+'。'+(n<=20?'温度仍趋零，但任何合格热阶梯都不能靠有限累计热量完成第一项。':n<=30?'可以用有限的热量越来越准。成功的路径几乎必然经历无穷次倒退。':'可把参数选到几乎必然只退有限次，且全程相对误差趋零。'))
})
bind('rate',(n,o)=>{
 let v=n/100;label('ℓ = '+v.toFixed(2),o)
 let X=x=>66+(x-.75)*680,s=''
 for(let [i,a,b,desc] of [[0,.8,1.5,'累计吸热有限'],[1,.75,1.3,'同一条历史越来越准']]){
 let y=46+i*71
 s+=line(X(.75),y,X(1.5),y,'#c5d6d6',9)+line(X(a),y,X(b),y,green,9)+txt(X(.75),y-19,desc,blue,'start',16)+dot(X(v),y,gold,6)
 }
 s+=line(X(v),38,X(v),56,gold,1.4,'4 3')+line(X(v),106,X(v),128,gold,1.4,'4 3')
 for(let x of [.8,1,1.15,1.3,1.5])s+=txt(X(x),153,x)
 fig(s,'exchange','ℓ = '+v.toFixed(2)+'。'+(n<=80?'能持续报准，但累计吸热发散。':n<130?'能持续报准，累计吸热、放热和改变能隙的功都有限。':n==130?'可能在单日抽查时很准，沿一生仍会反复报错。':'只经历有限次跳动，最后再也报不准年龄。'))
})
bind('antenna',(n,o)=>{
 let r=n/100;label('ρ = '+r.toFixed(2),o)
 let a=2*r-1,b=4*r-3
 let phrase=z=>Math.abs(z)<1e-9?'停在常数量级':z>0?'增长':'趋零'
 graph('photons',1,[0,.25,.5,.75,1],-3,1,[-3,-2,-1,0,1],[[x=>2*x-1,green],[x=>4*x-3,gold]],r,
 'ρ = '+r.toFixed(2)+'。无额外噪声的指标随尺度因子'+phrase(a)+'，固定正噪声下的指标'+phrase(b)+'。',txt(169,15,'绿色 · 无额外噪声',green)+txt(463,15,'橙色 · 固定正噪声',gold))
})
bind('time',(n,o)=>{
 let u=n/10;label('U = '+u.toFixed(1),o)
 graph('wall',4,[0,1,2,3,4],0,30,[0,10,20,30],[[t=>Math.sinh(t),gold]],u,
 'U = '+u.toFixed(1)+' 时，半径占视界半径的 '+pct(Math.tanh(u),2)+'。静止壁的固有加速度约为 '+Math.sinh(u).toFixed(2)+' 倍 cH。',txt(315,14,'纵轴 · 静止壁加速度与 cH 之比',gold))
})
