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



bind('delay',(v,o)=>{
 let gap=1+v/4,info=t=>-Math.log1p(-Math.exp(-t))/(6*Math.LN2);
 label('hU = '+gap.toFixed(2),o)
 const X=t=>58+532*(t-1)/11,Y=z=>133-107*(z+6)/6;
 let body=axis([1,2,4,6,8,10,12],[-6,-4,-2,0],X,Y,1,12,-6,0,p=>['10⁻⁶','10⁻⁴','10⁻²','1'][(p+6)/2])
 body+=path(seq(250,t=>[X(1+11*t),Y(Math.log10(info(1+11*t)))]),blue)
 body+=line(X(gap),133,X(gap),26,gray,1,'3 3')+dot(X(gap),Y(Math.log10(info(gap))),gold,5)
 fig(body,'wait','hU = '+(+gap.toFixed(2))+' 时，上界约为 '+info(gap).toFixed(8)+' 比特。纵轴每向下一格缩小 100 倍。hU 是无量纲数，不能把它当成秒数。')
})
const bits=r=>.5+Math.sqrt(.25*2*Math.log1p(Math.sinh(Math.log(r)/4)**2)/192)
bind('age',(v,o)=>{
 let t=10**v,a=x=>bits(1+1/(2+10**x)),b=x=>bits(1+10**x/(2+10**x));
 label('等待 '+t.toLocaleString('en-US')+' 单位',o)
 graph('ratio',6,[0,1,2,3,4,5,6],.50,.51,[.50,.505,.51],[[a,blue],[b,gold]],v,'只看后段，等 '+t.toLocaleString('en-US')+' 个单位再加一的正确率上界约 '+pct(a(v),5)+'，改成两倍约 '+pct(b(v),5)+'。两段合用时，橙线给出的极限上界约 '+pct(bits(2),4)+'。','',v=>pct(v,1))
})
bind('distance',(v,o)=>{
 let u=v/10,k=x=>1/(4*Math.sinh((x+1)/2)**2);
 label('hΔ = '+(1+u).toFixed(1),o)
 graph('field',5,[0,1,2,3,4,5],0,1,[0,.25,.5,.75,1],[[k,blue]],u,'hΔ = '+(u+1).toFixed(1)+'，两个模型都得到 '+k(u).toFixed(6)+'。画的是分离两点的核大小，已除去公共系数。实际读数要对小段时间积分。')
})
bind('decade',(v,o)=>{
 let a=x=>.2*x,b=x=>-.2*x
 label('z = 10^'+v,o)
 graph('power',10,[0,2,4,6,8,10],-2,2,[-2,-1,0,1,2],[[a,blue],[b,gold]],v,'年龄扩大到原来的 10^'+v+' 倍。平方积分变成原来的 '+(10**a(v)).toFixed(3)+' 倍，三次方积分变成 '+(10**b(v)).toFixed(3)+' 倍。纵轴显示各自相对初值的倍数。','',k=>(10**k).toString())
})
bind('older',(v,o)=>{
 let a=x=>1+Math.LN2/((1+x)*Math.LN10),b=x=>2
 label('z = 10^'+(1+v),o)
 graph('logratio',9,[0,1,3,5,7,9],1,2.05,[1,1.25,1.5,1.75,2],[[a,blue],[b,gold]],v,'z = 10^'+(v+1)+' 时，选 2z 得 '+a(v).toFixed(5)+'，选 z² 始终得 2。靠近 1 表示越来越难分，读数本身不代表概率。')
})
bind('duration',(v,o)=>{
 let a=x=>Math.pow(1+x,2/3),b=x=>1+Math.log(1+x)
 label('ln T = '+(1+v),o)
 graph('size',24,[0,4,8,12,16,20,24],0,9,[0,3,6,9],[[a,blue],[b,gold]],v,'ln T = '+(1+v)+'，两个尺度分别为 '+a(v).toFixed(2)+' 和 '+b(v).toFixed(2)+'。这是增长速度的示意，未知常数使曲线高度不能直接解释成候选数。')
})
