const get=id=>document.getElementById(id), green="#17635e", rust="#af4a1c",grid="#c3d7d1";
const line=(x,y,u,v,col=grid,w=1,dash=0)=>'<path d="M'+x+' '+y+' L'+u+' '+v+'" stroke="'+col+'" fill="none" stroke-width="'+w+'" stroke-dasharray="'+dash+'"/>';
const txt=(x,y,s,anchor="middle",col="#20464b")=>'<text x="'+x+'" y="'+y+'" fill="'+col+'" text-anchor="'+anchor+'" font-size="18">'+s+'</text>';
const dot=(x,y,c)=>'<circle cx="'+x+'" cy="'+y+'" r="6" fill="'+c+'" stroke="#fff" stroke-width="2"/>';
const svg=(h,title,paths)=>'<svg viewBox="0 0 560 '+h+'" role="img" aria-label="'+title+'">'+paths+'</svg>';
const rect=(x,y,w,h,c)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="3" fill="'+c+'"/>';
function change(){
 const g=+get('gain').value,m=+get('size').value,f=g<=100?0:Math.floor(200/(g-100))+1;
 const cost=200+(100-g)*m;
 get('gainval').textContent=(g/100).toFixed(2);get('sizeval').textContent=m;
 let s=line(8,58,552,58,'#628785',2);
 for(let i=0;i<24;i++){
  let x=27+i*22;s+=line(x,58,x,i%2?95:21,'#628785',1.8)+dot(x,i%2?95:21,grid);
  s+=dot(x,58,i<m?rust:green);
 }
 s+=txt(280,128,'填入 '+m+' 个点，横向边界有 '+(m+2)+' 条');
 get('tree').innerHTML=svg(144,'树上的相邻一段与侧枝',s);
 get('cost').textContent='代价变化　'+(cost/100).toFixed(2);
 get('first').textContent=f?'最少联合改动　'+f:'没有有限改动能降低代价';
 get('outcome').textContent=cost<0?'代价降低，空解被排除':cost===0?'代价相同，还差一步':'这组改动没有降低代价';
 get('interpret').textContent=!f?'不管一次填多大的连通块，代价都不会降到零以下。其他有限形状也不能。':cost<0?'这组点已足以证明只留下过去不能通过检验。即使更远的地方已经有占点，也只会让这组的填补更有利。':('把相连的点增至 '+f+' 个就能降低代价。只检查眼前这一小块，会漏掉更大范围的共同作用。');
}
function quantum(){
 const g=+get('force').value;
 get('forceval').textContent=(g/100).toFixed(2);
 let s='';
 for(let j=0;j<2;j++){
   const a=j*280,ok=g<=(j?100:200);
   s+=txt(a+140,23,j?'乙　临界值 1':'甲　临界值 2');
   for(let k=0;k<4;k++){
    let y=38+k*36;
    s+=line(a+45,y+13,a+251,y+13)+txt(a+31,y+19,k+1);
    for(let l=0;l<j+1;l++){
     const i=k*(j+1)+l;
     if(i<4)s+=rect(a+65+l*92,y,72,26,ok?green:rust)+txt(a+101+l*92,y+19,'组 '+(i+1),'middle','#fff');
    }
   }
   get(j?'resB':'resA').textContent=(j?'乙　':'甲　')+(ok?'可有正空概率':'空概率为零');
 }
 get('ladder').innerHTML=svg(186,'同一批耦合分成每层一组和每层两组',s);
}
function histories(){
 const r=+get('radius').value,L=151,m=2*r+1,p=.9*(L-m)/(L-1);
 get('radiusval').textContent=r;
 get('forever').textContent='乙永续概率　'+(100*p).toFixed(1)+'%';
 const w=400;
 let s=txt(280,22,'看得见的窗口长度　'+m);
 s+=rect(80,38,w,18,'#ccd8d5')+rect(280-w*m/L/2,38,w*m/L,18,rust);
 s+=line(280,31,280,65,'#193740',2);
 s+=txt(280,87,'整个世界里，有限与无限历史各占多少？');
 for(let i=0;i<2;i++){
  const y=100+40*i,v=i?p:0;
  s+=txt(45,y+20,i?'乙':'甲')+rect(80,y,w,25,grid)+rect(80,y,w*(1-v),25,green)+rect(80+w*(1-v),y,w*v,25,rust)+txt(496,y+20,(v*100).toFixed(1)+'%','start');
 }
 s+=txt(225,194,'有限','middle',green)+txt(333,194,'无限','middle',rust);
 get('words').innerHTML=svg(209,'相同有限窗口下的永续概率比较',s);
}
for(const id of ['gain','size'])get(id).addEventListener("input",change);
get('force').addEventListener("input",quantum);get('radius').addEventListener("input",histories);
change();quantum();histories();
