'use strict';
const by=id=>document.getElementById(id),pi=Math.PI,deg=pi/180;
const dark='#193b4d',mint='#08776e',fire='#b14016',grey='#9aafae',pale='#cee6df';
function line(x,y,w,z,c=grey,d=1.8,pattern=''){return '<line x1="'+x+'" y1="'+y+'" x2="'+w+'" y2="'+z+'" stroke="'+c+'" stroke-width="'+d+'" stroke-dasharray="'+pattern+'" stroke-linecap="round"/>'}
function dot(x,y,r=4,c=fire,stroke='none',w=2){return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="'+stroke+'" stroke-width="'+w+'"/>'}
function txt(x,y,str,c=dark,weight=500,size=17,anchor='middle'){return '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" font-size="'+size+'" font-weight="'+weight+'" fill="'+c+'">'+str+'</text>'}
function rec(x,y,w,h,c){return '<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="5" fill="'+c+'"/>'}
function path(d,fill,stroke='none',w=2){return '<path d="'+d+'" stroke="'+stroke+'" fill="'+fill+'" stroke-width="'+w+'"/>'}
function fan(x,y,r,a,color){const s=Math.sin(a*deg)*r,c=Math.cos(a*deg)*r;return path(['M',x,y,'L',x-s,y-c,'A',r,r,0,+(a>90),1,x+s,y-c,'Z'].join(' '),color,mint)}
function bind(id,key,cb,suffix='°'){
 const ctrl=by(id);
 function draw(){const v=Number(ctrl.value),[svg,report]=cb(v);by(id+'v').value=v+suffix;by(key).innerHTML=svg;by(key+'info').textContent=report}
 ctrl.addEventListener('input',draw);draw();
}
bind('t','date',t=>{
 const m=Math.floor(t/90)+1,r=90*m-t;
 let g=txt(185,23,'从起始面起算的日期',dark,650)+line(25,80,356,80);
 const X=n=>30+n*.59;
 for(let i=0;i<6;i++)g+=line(X(i*90),72,X(i*90),88)+txt(X(i*90),111,i*90+'°',dark,500,14);
 g+=line(X(0),80,X(t),80,mint,6)+dot(X(t),80,6,fire)+line(X(t),70,X(t),53,fire,1.5)+txt(X(t),46,t+'°',fire,700);
 g+=line(X(t),127,X(90*m),127,fire,4)+line(385,9,385,141);
 g+=dot(476,70,52,'none',grey)+fan(476,70,52,r,pale)+dot(476,70,3,mint)+txt(476,147,'半径 '+r+'°',fire,700);
 return [g,'至少 '+m+' 步。起始面上最后圈出的半径为 '+r+'°，日期是 '+m+' × 90° − '+r+'° = '+t+'°。']
});
bind('alpha','space',a=>{
 let theta=a*deg,k=(theta-Math.sin(theta)*Math.cos(theta))/pi;
 let g=dot(103,75,66,'none',grey)+fan(103,75,66,a,pale)+dot(103,75,3.5,mint)+txt(103,81,a+'°',fire,700);
 g+=txt(362,32,'起始面上球帽所占的份额',dark,600)+rec(209,58,308,20,'#d4dedd')+rec(209,58,k*308,20,mint)+txt(210,103,'0',dark)+txt(520,103,'1',dark)+txt(360,128,(100*k).toFixed(2)+'%',fire,700,26);
 return [g,'半径 '+a+'° 的球帽占整个三维球面的 '+(k*100).toFixed(3)+'%。份额随半径严格增加，若已知均匀体积份额，也能反算角度。']
});
function risk(e){const z=(e+Math.sqrt(4-3*e*e))/(2*(1-e)), r=Math.sqrt(z);return Math.atan((r-1)*Math.sqrt((r*r+r+1)/(2*r*(z+1))))/deg}
bind('err','error',v=>{
 const x=n=>53+n*4.72,y=n=>117-1.17*n;let g='';
 for(const n of [0,45,90])g+=line(x(0),y(n),x(100),y(n))+txt(25,y(n)+6,n+'°');
 for(let n=0;n<=100;n+=20)g+=txt(x(n),143,String(n/100));
 let q=[];for(let n=0;n<100;n+=.25)q.push(x(n)+' '+y(risk(n/100)));q.push(x(100)+' '+y(90));
 const a=risk(v/100);
 g+=path('M'+q.join(' L'),'none',mint,3)+line(x(v),y(0),x(v),y(a),fire,2,'5 5')+dot(x(v),y(a),5)+txt(x(v)+(v>60?-57:56),y(a)-13,a.toFixed(2)+'°',fire,700,21);
 return [g,'每项误差至多 '+(v/100).toFixed(2)+' 时，原日期的最优误差上界是 '+a.toFixed(3)+'°。这里对全部事件取最坏情形。']
},' / 100');
bind('ell','jet',l=>{
 let r=Math.floor(l/2),g=txt(280,26,'已知各处从零阶到下列阶数的内积',dark,600);
 for(let i=0;i<9;i++)g+=rec(20+59*i,44,51,48,i<r?'#ead4c9':mint)+txt(45+59*i,75,i+' 阶',i<r?fire:'white',600,16);
 g+=txt(20+59*r/2,126,'仍可遗漏',fire,600)+txt(20+59*(9+r)/2,126,'足够',mint,600);
 return [g,'谐次为 '+l+' 时至少需要 '+r+' 阶。一直到 '+(r-1)+' 阶，还有不同的合法空间图样与这些局部资料完全一致。']
},'');
bind('duration','tube',t=>{
 const x=v=>201+v*.94;let g='';
 const show=[t>50,t>=140,t>=320];['分辨本文实例','确定高斯态','确定一般态'].forEach((s,i)=>{
 let y=19+i*42,k=[50,140,320][i],c=show[i]?mint:fire;
 g+=txt(3,y+6,s,dark,600,16,'start')+txt(158,y+6,show[i]?'够':'未够',c,600)+line(201,y,540,y,grey,6)+line(201,y,x(t),y,c,6)+dot(x(k),y,6,i?'#193b4d':'#edf3f1',dark,2)+txt(x(k),y+25,k+'°',dark,600,15);
 });g+=line(x(t),6,x(t),114,fire,1.5,'3 4');
 return [g,'这个范围内，'+['两份实例仍给相同资料。','能分辨两份实例，还不能保证定出任意高斯态。','可确定指定高斯类的全局态，一般态仍可能有差别。','连一般正规态也能确定。'][show.filter(Boolean).length]]
});
bind('time','fold',t=>{
 const phase=t%180;let g=txt(181,25,'零表相同的事件',dark,650)+line(28,81,350,81);
 let candidates=[];for(let n=phase;n<=720;n+=180){const X=28+n*322/720; const alt=Math.abs((n-t)/180)%2;candidates.push(n+'°');g+=dot(X,81,7,alt?'#edf3f1':mint,mint,2.5)+txt(X,114,n+'°',n===t?fire:dark,600,14);if(n===t)g+=dot(X,81,13,'none',fire)+txt(X,59,'选中',fire,600,14)}
 let a=phase/180*2*pi;
 g+=line(390,5,390,146)+dot(483,69,50,'none',mint)+line(483,69,483+50*Math.sin(a),69-50*Math.cos(a),fire,3)+dot(483+50*Math.sin(a),69-50*Math.cos(a),6,fire)+txt(483,145,'相位 '+phase+'°',dark,600);
 return [g,'所选事件的等时片相位为 '+phase+'°。图中 '+candidates.join('、')+' 的所示位置都给出同一零表行。橙色只标示演示输入。']
});
bind('stage','scope',v=>{
 let g='',titles=['① 原拓扑和零表','② 只剩零表','③ 只有先后','④ 全无差别'],results=['起点后的日期','周期相位','次序','一个关系类'];
 for(let i=0;i<4;i++){const x=4+284*(i%2),y=6+72*Math.floor(i/2),active=i===v;g+=rec(x,y,274,64,active?dark:'#d9e6e1')+txt(x+137,y+23,titles[i],active?'#e2f7f2':dark,600)+txt(x+137,y+49,results[i],active?'#ffd19f':mint,650)}
 return [g,['给出原始邻域结构，又有时差敏感的零表，本例可以定位每个事件。','精确零表给出相位。把相隔整圈的副本互换，没有人能从这份资料里发现。','另看只给出没有刻度的连续先后关系。能分前后，不能给出不变的正有限可加时长。','若所有给出的物理关系都允许这样的替换，商描述里只剩一个时间等价类。'][v]]
},' / 3');
