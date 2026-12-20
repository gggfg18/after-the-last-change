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



const electric=x=>Math.cos(x*Math.PI)**2, magnetic=x=>1-electric(x);
bind('phase',(x,o)=>{
 label(x+'°',o);const t=x/180;
 plot('waves',[0,.25,.5,.75,1],[0,.5,1],1,1.09,[[electric,blue],[magnetic,gold],[()=>1,green]],t,
 '电场占 '+pct(electric(t))+'，磁场占 '+pct(magnetic(t))+'。合计始终是 100%。',u=>100*u+'%')
})
const stress=x=>x*x*Math.exp(-x*x);
bind('L',(t,o)=>{
 label('L = '+t.toFixed(2),o)
 plot('bulk',[0,1,2,3,4],[0,.1,.2,.3,.4],4,.4,[[stress,blue]],t,
 'L 为 '+t.toFixed(2)+'，体应力除以振幅为 '+stress(t).toFixed(5)+'。'+(t===0?'这是无穷过去的极限。':2*t**3<2*t+1?'空间还在收缩。':'此时已在膨胀。'),String,line(214.6,23,214.6,139,gold,1.4,'4 4')+txt(121,30,'收缩',gold)+txt(409,54,'膨胀',green))
})
const rel=(z,t)=>1+.55*Math.cos(2*Math.PI*(z-t));
bind('shift',(x,o)=>{
 label(x+'°',o);const t=x/360;
 plot('same',[0,.25,.5,.75,1],[0,.5,1,1.5],1,1.65,[[z=>rel(z,0),blue],[z=>rel(z,t),gold]],0,
 '相位零处，静止谱为 '+rel(0,0).toFixed(2)+'，另一份为 '+rel(0,t).toFixed(2)+'。整张图的平均值都是 1。',String)
})
const deficit=s=>Math.exp(-s/3);
bind('late',(s,o)=>{
 label('s = '+s,o)
 plot('tail',[0,3,6,9,12,15,18],[0,.25,.5,.75,1],18,1.06,[[deficit,green]],s,'到第 '+s+' 个时间单位，还剩最初偏差的 '+pct(deficit(s),3)+'。气体的压力始终相同。',u=>100*u+'%')
})
const motion=(s,t)=>s<=t?0:Math.exp(-1/(s-t));
bind('wait',(t,o)=>{
 label(t+' 个单位',o);
 plot('branch',[0,2,4,6,8,10,12],[0,.5,1],12,1,[[s=>motion(s,t),gold],[()=>0,blue]],t,
 '选择等待 '+t+' 个单位的解。日期 12 时，变化分支的 x 为 '+motion(12,t).toFixed(4)+'，静止分支仍为 0。')
})
const gap=@@DATA@@;
function loss(t){
 const j=Math.min(299,Math.floor(t*100));
 return gap[j]+(t*100-j)*(gap[j+1]-gap[j])
}
bind('age',(t,o)=>{
 label('s = '+t.toFixed(2),o)
 plot('answer',[0,.5,1,1.5,2,2.5,3],[0,.02,.04,.06,.08],3,.09,[[loss,gold],[()=>0,blue]],t,
 '同相时半径平方减少 '+pct(loss(t),3)+'。错开相位时减少 0%。这两条曲线的初始场强不同。',u=>Math.round(100*u)+'%')
})
