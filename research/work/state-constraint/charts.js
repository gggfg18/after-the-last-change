const get=id=>document.getElementById(id), green="#17635e", rust="#af4a1c",grid="#c3d7d1";
const line=(x,y,u,v,col=grid,w=1,dash=0)=>'<path d="M'+x+' '+y+' L'+u+' '+v+'" stroke="'+col+'" fill="none" stroke-width="'+w+'" stroke-dasharray="'+dash+'"/>';
const txt=(x,y,s,anchor="middle",col="#20464b")=>'<text x="'+x+'" y="'+y+'" fill="'+col+'" text-anchor="'+anchor+'" font-size="18">'+s+'</text>';
const dot=(x,y,c)=>'<circle cx="'+x+'" cy="'+y+'" r="6" fill="'+c+'" stroke="#fff" stroke-width="2"/>';
const svg=(h,title,paths)=>'<svg viewBox="0 0 560 '+h+'" role="img" aria-label="'+title+'">'+paths+'</svg>';
function distances(){
 const q=+get("q").value, x=t=>42+41*t, y=t=>207-15.5*t;
 let d="";
 for(let k=0;k<=12;k+=3){
   d+=line(x(0),y(k),x(12),y(k))+txt(29,y(k)+6,k,"end")+txt(x(k),233,k);
 }
 d+=line(x(0),y(Math.PI/2),x(12),y(Math.PI/2),rust,1.5,5)+txt(x(11.9),y(Math.PI/2)-11,"π/2","end",rust);
 d+=line(x(0),y(0),x(12),y(12),green,3.6);
 const wave=Array.from({length:301},(_,i)=>x(i/25)+","+y(Math.atan(i/25))).join(" ");
 d+='<polyline points="'+wave+'" stroke="'+rust+'" stroke-width="3.5" fill="none"/>';
 d+=line(x(q),y(0),x(q),y(12),"#45636a",1.5,4)+dot(x(q),y(q),green)+dot(x(q),y(Math.atan(q)),rust);
 get('qval').textContent=q.toFixed(1);
 get('l1').textContent="甲的长度　"+q.toFixed(4);
 get('l2').textContent="乙的长度　"+Math.atan(q).toFixed(4);
 get('length').innerHTML=svg(248,"两套规则下的长度，一条直线上升，一条靠近上限 π/2",d);
}
function poles(){
 const a=+get("latitude").value,t=a*Math.PI/180;
 let s='';
 for (let j=0;j<2;j++){
  const k=j?0.8:1, c=j?rust:green, mid=140+280*j,R=110;
  const h=t=>Math.sqrt(1-k*k*Math.sin(t)**2);
  const r=t=>R*k*Math.cos(t);
  const y=t=>{let v=0;for(let i=0;i<100;i++)v+=h((i+.5)*t/100);return 186-R*v*t/100};
  const part=Array.from({length:151},(_,i)=>Math.PI*i/300);
  for(const sign of [-1,1]){
   const d=part.map(z=>(mid+sign*r(z))+","+y(z)).join(" ");
   s+='<polyline points="'+d+'" fill="none" stroke-width="3.2" stroke="'+c+'"/>';
  }
  s+=line(mid,y(Math.PI/2),mid,186,"#96bcb5",1.3,4)+line(mid-r(0),186,mid+r(0),186);
  s+=line(mid,y(t),mid+r(t),y(t),c,2.4)+dot(mid+r(t),y(t),c);
  s+=txt(mid,26,j?"缩小横向尺寸":"球面", "middle",c)+txt(mid,216,j?"不能平滑填补":"光滑的极点");
 }
 get('angle').textContent=a+"°";
 get('ka').textContent="左侧曲率　1.000";
 get('kb').textContent="右侧曲率　"+(1+.5625/Math.cos(t)**2).toFixed(3);
 get('poles').innerHTML=svg(230,'圆弧与同弧长的尖端曲线',s);
}
get("q").addEventListener("input",distances);get("latitude").addEventListener("input",poles);
distances();poles();
function histories(mode=get('bounded').getAttribute("aria-pressed")==="true"){
 const N=Number(get("n").value);
 get('group').textContent=N;
 get('bounded').setAttribute("aria-pressed",String(mode));get('linear').setAttribute("aria-pressed",String(!mode));
 let L=0,A=0;
 const px=t=>89+220*t;
 let s=line(px(1),10,px(1),169,"#ad9272",1,3);
 for(let k=1;k<=N;k++){
  const row=k-N+4,y=row*27+19;
  if(row>=0)s+=txt(72,y+6,"k="+k,"end")+line(px(0),y,px(2),y);
  for(let j=0;j<(mode?k:Math.min(k*k,2*k));j++){
    const x=mode?(2*j+1)/(2*k-2*j-1):(j+.5)/k;
    if(x>=2)continue;
    if(x<1)L++;else A++;
    if(row>=0)s+='<circle cx="'+px(x)+'" cy="'+y+'" r="'+Math.min(4,76/N)+'" fill="'+(x<1?green:rust)+'"/>';
  }
 }
 s+=txt(72,163,"实际","end")+line(px(0),157,px(2),157,"#315164",4)+txt(px(.5),189,"左段")+txt(px(1.5),189,"右段");
 get("histories").innerHTML=svg(202,'五组相邻历史的入点分布与中心历史',s);
 get("left").textContent='左段入点　'+L;get("right").textContent='右段入点　'+A;
}
get('n').addEventListener('input',()=>histories());
get('bounded').addEventListener('click',()=>histories(true));
get('linear').addEventListener('click',()=>histories(false));histories();
function printBoth(){
 const old=get('bounded').getAttribute('aria-pressed')==="true";
 const view=b=>{histories(b);return '<div><b>'+(b?'向左集中':'均匀分布')+'</b>'+get('histories').innerHTML+'<span>'+get('left').textContent+'　'+get('right').textContent+'</span></div>'};
 get('compare').innerHTML=view(false)+view(true);histories(old);
}
printBoth();window.addEventListener("beforeprint",printBoth);
