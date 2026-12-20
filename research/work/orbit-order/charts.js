const $=n=>document.getElementById(n);
const teal='#11635e',rust='#b14d22',ink='#193740',gray='#b6ceca';
function svg(title,content){return '<svg viewBox="0 0 600 272" role="img" aria-label="'+title+'" fill="'+ink+'" font-family="Microsoft YaHei, sans-serif" font-size="18" text-anchor="middle">'+content+'</svg>'}
function line(x,y,x2,y2,c=gray,w=1){return '<path d="M'+x+' '+y+'L'+x2+' '+y2+'" fill="none" stroke="'+c+'" stroke-width="'+w+'"/>'}
function label(x,y,val,c=ink,size=18){return '<text x="'+x+'" y="'+y+'" fill="'+c+'" font-size="'+size+'">'+val+'</text>'}
function circ(x,y,c,r=6){return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="white" stroke-width="2.5"/>'}
function row(y,capt,arr,t1,t2,c){
  const x0=48,x1=x0+504*t1/(t1+t2),x2=x0+504;
  return label(300,y-41,capt,c,21)+line(x0,y,x2,y,c,5)+[x0,x1,x2].map((x,i)=>circ(x,y,c,i===1?9:6)+label(x,y-13,'ABC'[i])).join('')+label((x0+x1)/2,y+29,arr[0],c)+label((x1+x2)/2,y+29,arr[1],c)
}
function compare(){
 const r=Number($('factor').value);
 $('ratio').textContent=r.toFixed(1);
 const fmt=x=>String(+x.toFixed(4));
 let a=r-1,b=r*a,d=1-1/r,e=d/r;
 $('intervals').innerHTML=svg('膨胀和收缩锥的两段固有时',row(75,'膨胀宇宙　·　后一段更长',[fmt(a),fmt(b)],a,b,teal)+line(16,132,584,132)+row(212,'收缩宇宙　·　后一段更短',[fmt(d),fmt(e)],d,e,rust));
 $('up').textContent='BC / AB　'+fmt(b/a);
 $('down').textContent='BC / AB　'+fmt(e/d);
}
function V(u){return Math.sqrt(1-16*u**4)}
function H(u){let p=1+4*u*u,m=1-4*u*u;return -32*u**3*Math.sqrt(m/p)/(p*m)}
function show(){
 const u=Number($('moment').value),x=r=>314+620*r,y=v=>18+800*(1-v);
 $('ur').textContent=u.toFixed(3);$('vol').textContent='V / V₀　'+V(u).toFixed(7);$('curv').textContent='H　'+H(u).toFixed(6);
 let s='';
 for(let j=0;j<=4;j++){let v=1-j*.05,sx=y(v);s+=line(66,sx,562,sx)+label(32,sx+6,v.toFixed(2),ink,16)}
 for(let t of [-.4,-.2,0,.2,.4])s+=label(x(t),231,String(t));
 s+=line(66,211,562,211)+label(314,262,'解析解的参数 u');
 s+='<path d="'+Array.from({length:321},(_,i)=>{let v=(i-160)/400;return (i?'L':'M')+x(v)+' '+y(V(v))}).join(' ')+'" fill="none" stroke="'+teal+'" stroke-width="4"/>';
 s+=line(x(u),y(V(u)),x(u),211,rust,1.6)+circ(x(u),y(V(u)),rust,8);
 $('volume').innerHTML=svg('体积在起点附近从四次项开始变化',s);
}
$('factor').oninput=compare;$('moment').oninput=show;compare();show()
