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




bind('lag',(t,o)=>{
 let f=x=>(1-Math.exp(-2*x))/2;
 label(t.toFixed(1)+' 秒',o);
 plot('twice',[0,.5,1,1.5,2,2.5,3],[0,.25,.5],3,.55,[[f,green],[x=>.5,gold]],t,
 '间隔 '+t.toFixed(1)+' 秒，两次颜色不同的概率为 '+pct(f(t))+'。只看第二次，亮的概率仍是 50%。',p=>pct(p,0),
 txt(130,21,'单次亮起',gold,'middle',16)+txt(424,65,'两次不同',green,'middle',16))
})
bind('tail',(n,o)=>{
 let f=x=>.5+Math.sqrt(x/8),v=n/1000;
 label(v.toFixed(3)+' 纳特',o)
 plot('limit',[0,.02,.04,.06,.08,.1],[0,.04,.08,.12],.1,.12,[[x=>f(x)-.5,green]],v,
 '剩余 '+v.toFixed(3)+' 纳特，等先验猜对率最多 '+pct(f(v))+'。实际读头可能还要差。',p=>pct(p+.5,0))
})
bind('per',(n,o)=>{
 const d=Math.floor(n/(100-n))+1,j=d+1;
 label(n+'%',o)
 let s='';
 for(let [r,num,title,col] of [[0,d,'可随机读出',green],[1,j,'起点和读出固定',blue]]){
 let y=43+r*80;
 s+=txt(4,y+4,title,col,'start',16)
 for(let i=0;i<num;i++)s+=dot(157+i*19.5,y,col,9);
 s+=txt(610,y+5,num+' 态',col,'end',17)
 }
 fig(s,'cells','每侧要求 '+n+'%，允许随机读出最少 '+d+' 个状态。若早日为一个指定状态且读法确定，最少 '+j+' 个。')
})
bind('power',(n,o)=>{
 let a=n/10;
 label(a.toFixed(1)+' 次方',o)
 let f=x=>{let r=0;for(let i=1;i<=Math.floor(x+1e-9);i++)r+=i**(-a/2);return r}
 plot('cost',[0,20,40,60,80,100],[0,5,10,15,20],100,20,[[f,green]],100,
 '每档组数按档号的 '+a.toFixed(1)+' 次方增长。前 100 档累加到 '+f(100).toFixed(2)+'。'+(n>20?'无穷档的和有限，存在可行装置。':'无穷档的和发散，没有可行装置。'))
})
bind('goal',(n,o)=>{
 let k=Math.log2(n/(100-n)),count=Math.floor(k+1e-10)+1
 label(n+'%',o);
 let s='',x=t=>310+t*39
 for(let i=0;i<count;i++){
 let u=(1-k)+(2*k-2)*i/(count-1),y=42+i*12
 s+=line(x(u-1),y,x(u+1),y,green,5)+dot(x(u-1),y,green,3)+dot(x(u+1),y,green,3)
 }
 for(let u of [-k,k])s+=line(x(u),20,x(u),136,gold,1.7,'5 3')+txt(x(u),156,u.toFixed(2),gold);
 s+=line(x(-k),126,x(k),126,blue,2.5)+txt(310,151,'需要覆盖的范围',blue);
 fig(s,'evidence','每侧要求 '+n+'%，门槛 K 约为 '+k.toFixed(3)+'，至少要 '+count+' 个运行格。两个永久答案另计。')
})
bind('quit',(n,o)=>{
 let b=n/10,w=(1-b)*17/(27-(1-b)*10),e=(1-w)/9+w/17,T=7*(1-w)+180*w/17;
 label(n*10+'%',o)
 let s=line(54,76,566,76,grid,4)
 for(let i=-4;i<=4;i++){
 let x=310+64*i,c=Math.abs(i)==4?gold:Math.abs(i)==3?green:blue;
 s+=dot(x,76,c,18)+txt(x,82,(i>0?'+':'')+i,'white','middle',16);
 if(i==0)s+=txt(x,36,'从这里开始',c)
 if(Math.abs(i)==3)s+=txt(x,36,n*10+'% 停',c)
 if(Math.abs(i)==4)s+=txt(x,123,'必停',c)
 }
 s+=txt(310,147,'乙多　←　　　甲的次数 − 乙的次数　　　→　甲多',gray)
 fig(s,'fast','每逢相差三次，以 '+n*10+'% 的概率停。两边正确率均为 '+pct(1-e,2)+'，平均用 '+T.toFixed(4)+' 个标记。')
})
