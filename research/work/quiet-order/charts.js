"use strict";
const $=s=>document.getElementById(s), pi=Math.PI, ink='#163742', aqua='#09655e', red='#ab421f', muted='#789590', cream='#fffefa';
const label=(x,y,t,c=ink,a='middle',s=18)=>'<text x="'+x+'" y="'+y+'" font-size="'+s+'" fill="'+c+'" text-anchor="'+a+'">'+t+'</text>';
const dot=(x,y,r=5,c=red)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'"/>';
const line=(x,y,u,v,c=muted,w=2)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-linecap="round"/>';
const path=(d,c=aqua,w=3,fill="none")=>'<path d="'+d+'" fill="'+fill+'" stroke="'+c+'" stroke-width="'+w+'"/>';
function chart(id,key,fn){let e=$(key);function act(){const [value,art,info]=fn(+e.value);$(id).innerHTML=art;$(id+'info').textContent=info;$(key+'out').textContent=value}e.addEventListener('input',act);act()}
function fraction(t){return (t-Math.sin(t)*Math.cos(t))/pi}
function inverse(x){if(x===0||x===1)return x*pi;let l=0,r=pi;for(let i=0;i<60;i++){let m=(l+r)/2;if(fraction(m)<x)l=m;else r=m}return (l+r)/2}
function moved(x,r){return 2*Math.atan(Math.tan(x*pi/2)*Math.exp(-r))/pi}
chart('layer','t',v=>{
 let n=Math.floor(v/100),s='',f=v/100;
 for(let i=0;i<4;i++){
 let l=46+i*117,r=l+117,c=i<n?aqua:muted;
 s+=path('M'+l+' 84 Q'+(l+58)+' 3 '+r+' 84 M'+l+' 84 Q'+(l+58)+' 165 '+r+' 84',c,2.6);
 }
 for(let i=0;i<=4;i++)s+=dot(46+i*117,84,6,i<=n?aqua:muted)+label(46+i*117,157,i===0?'起点':'第 '+i+' 层');
 let x=46+f*117,y=84-162*(f-n)*(1-f+n);
 s+=line(x,29,x,y,red)+dot(x,y,7)+label(x,22,'此处',red);
 return [f.toFixed(2)+' 层',s,'已经跨过 '+n+' 个完整间隔。'+(v%100===0?'这个点恰在分层的边界。':'因果关系能认出它位于哪一层之间。图中层内的精确百分比还需要额外参照。')]
});
chart('boost','r',v=>{
 let r=v/10,s='';
 for(let j=0;j<2;j++){let y=45+84*j;s+=line(106,y,515,y,muted)+label(49,y+6,j?'变换后':'原表示');
 for(let i=0;i<=10;i++){let x=106+409*(i/10);s+=line(x,y-5,x,y+5,muted,1.4)}}
 for(let [i,x] of [.32,.68].entries()){let c=[aqua,red][i],z=moved(x,r);
 s+=line(106+409*x,45,106+409*z,129,c,1.7)+dot(106+409*x,45,6,c)+dot(106+409*z,129,6,c)+label(106+409*x,23,(x*100).toFixed(0)+'%',c)+label(106+409*z,157,(100*z).toFixed(0)+'%',c)}
 return [r.toFixed(1),s,'变换前后的层内占比分别相差 36 和 '+(100*(moved(.68,r)-moved(.32,r))).toFixed(1)+' 个百分点。两点的先后和下文的 u 值之差始终保持不变。']
});
chart('mark','n',v=>{
 let s=dot(135,83,70,aqua)+dot(135,83,67,cream);
 for(let i=0;i<4;i++){let q=[pi,0,-1.03,1.81][i],x=135+69*Math.cos(q),y=83+69*Math.sin(q);if(i<v)s+=line(135,83,x,y,muted,1.8)+dot(x,y,8,red)}
 let ok=v>=3;
 s+=label(383,50,v+' 个标记',muted)+label(383,93,ok?'能选出连续时标':'仍可沿轴拉伸',ok?aqua:red,'middle',24)+label(383,129,ok?'秒长还要另行确定':'可数层，层内无固定日期');
 return [v+' 个',s,ok?'达到了三点门槛。用三个标记对称地选一根时间轴。这只保证能选出一套时标。':'还有一种移动事件的办法，能固定这些标记却改变日期。这样的资料不足以选出全域连续时标。']
});
chart('cap','percent',v=>{
 let q=inverse(v/100),sx=112,sy=83,a=69;
 let x=sx+a*Math.cos(q),y=sy-a*Math.sin(q),y1=sy+a*Math.sin(q);
 let s=dot(sx,sy,a+2,muted)+dot(sx,sy,a,cream);
 if(v===100)s+=dot(sx,sy,a,aqua);else if(v>0)s+=path('M'+x+' '+y+' A69 69 0 '+(v>50?1:0)+' 1 '+x+' '+y1+' Z',aqua,1,'#69b8a9')
 s+=line(sx,sy,sx+a,sy,red)+line(sx,sy,x,y,red)+dot(sx,sy,4,red);
 s+=label(372,44,'覆盖 '+v+'% 的粒子')+label(372,93,(q/pi*100).toFixed(2)+'%',aqua,'middle',30)+label(372,129,'这一层已经过去的比例');
 return [v+'%',s,'根据三球面体积反算，层内半径角约为 '+(q*180/pi).toFixed(2)+'°。接近两端时，粒子份额的微小误差会带来更大的日期误差。']
});
function bars(titles,values,r){
 let s=line(349,10,349,154,muted,1.4);
 titles.forEach((t,i)=>{let y=31+i*51,x=349+values[i]*r,c=values[i]<0?red:aqua;
 s+=label(12,y+6,t,ink,'start')+line(349,y,x,y,c,13)+dot(x,y,4,cream)+label(548,y+6,values[i].toFixed(3),c,'end')});return s
}
chart('bias','phase',v=>{
 let a=v*pi/18,l=1/128,m=(1-l)*(.35+.008*Math.cos(a)),c=-(1-l)*m;
 return [v*10+'°',bars(['上次信号','旧值记录','差值记录'],[.35,m,c],302),'旧值误差 '+Math.abs(m-.35).toFixed(4)+'，差值误差 '+Math.abs(c+.35).toFixed(4)+'。下一次写入前，干扰角还会向前转动 '+((pi/3+.1*m)*180/pi).toFixed(2)+'°。']
});
chart('sample','mode',v=>{
 let s=label(308,24,'上次为正',aqua)+label(466,24,'上次为负',red);
 let k=[.35,.006,0][v];
 for(let [i,t] of ['当前信号','旧值记录','差值记录'].entries()){let y=57+i*44;
 s+=line(29,y+15,530,y+15,'#cddee0',1)+label(33,y+5,t,ink,'start');
 for(let j=0;j<2;j++){let z=[0,k,-k][i]*(1-2*j);s+=label(308+j*158,y+5,(z>0?'+':'')+z.toFixed(3),j?red:aqua)}}
 return [['有记录','弱记录','带误差'][v],s,['两个旧值方向相反，读数足以分清。这里用理想目标值演示。','旧值记录与差值都已靠近零。图中取 0.006 示意弱读数，实际两条路径不必正好对称。','当每个读数容许 0.01 的误差，两边都报零也合规。只拿到这三项报告，无法保证答对上次的符号。'][v]]
});
chart('end','stage',v=>{
 let s='',t=['度规','空间因果','先后','标签'];
 t.forEach((x,i)=>{let a=75+i*137,c=i<v?'#cbd5d4':i===v?red:aqua;
 s+=dot(a,62,31,c)+label(a,69,i<v?'×':i===v?'●':'✓',i<v?muted:cream)+label(a,129,x,i<v?muted:ink)});
 return [t[v],s,['留着度规与事件，可以沿指定的类时路径计算固有时。','留下完整的球面因果关系，可以认出层号。若改用自由非平凡球面商，还能选出无量纲日期。','只剩下一条线上的先后，任意严格递增的重标记都不会改动它。','如果任何标签都可以交换，无法从它们选出严格先后。'][v]]
});
