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
function pass(a,j){return ((1+2*Math.cos((a-120*j)*deg))/3)**2}
bind('angle','copy',a=>{
 let g=txt(71,62,'整机',dark,650)+txt(71,121,'起初双空白',dark,650);
 let p=[];
 for(let j=0;j<3;j++){
   const x=141+141*j,v=pass(a,j);p.push(v);
   g+=txt(x+66,22,['两枚空白','写好一份','写好两份'][j],dark,650);
   for(let i=0;i<2;i++){
    let y=35+57*i,vv=i?v:1/3;
    g+=rec(x,y,130,41,'#ffffff')+rec(x,y+33,vv*130,8,i?fire:mint)+txt(x+65,y+24,(100*vv).toFixed(1)+'%',i?fire:mint,700,19);
   }
 }
 return [g,'整机各阶段始终各占三分之一。只看从双空白出发的分支，两份都写好的概率是 '+(p[2]*100).toFixed(1)+'%。']
});
bind('t','stop',v=>{
 const x=t=>282+2.64*t,m=Math.max(0,Math.min(1,(80-v)/60));
 let g=rec(10,37,272,64,'#eadad2')+rec(282,37,272,64,'#d7e4df')+txt(146,24,'已离开的部分',fire,650)+txt(418,24,'仍可见的部分',mint,650);
 g+=rec(x(20-v),53,x(80)-x(20),32,'#274e5b')+line(282,32,282,108,fire,3)+txt(146,133,(100-100*m).toFixed(1)+'%',fire,700,19)+txt(418,133,(100*m).toFixed(1)+'%',mint,700,19);
 return [g,'波包在右半轴的权重为 '+(100*m).toFixed(1)+'%。'+(v>=80?'在原来那组物理量上已精确冻结。':'波包还没有完全离开。')]
},' / 100');
function tailMass(t){return t===0?.5:Math.atan(1/t)/pi}
bind('age','tail',a=>{
 const t=Math.pow(10,a/10)-1;let x=k=>59+4.75*k, y=k=>18-9.75*Math.log10(tailMass(Math.pow(10,k/10)-1)),g='';
 for(let i=0;i<12;i+=5)g+=line(59,18+i*9.75,534,18+i*9.75)+txt(28,23+i*9.75,i?'−'+i:'0');
 for(let i=0;i<=100;i+=20)g+=txt(x(i),144,i/10);
 const pts=Array.from({length:301},(_,i)=>x(i/3)+' '+y(i/3));
 g+=path('M'+pts.join(' L'),'none',mint,3)+dot(x(a),y(a),6)+txt(x(a)+(a<65?76:-76),y(a)+(a<50?44:-39),Math.log10(tailMass(t)).toFixed(3),fire,700,20)
 return [g,'t = '+t.toLocaleString('zh-CN',{maximumFractionDigits:2})+' 时，剩余权重为 '+tailMass(t).toExponential(3)+'。横轴是 log₁₀(1 + t)，曲线不会给出精确零。']
},' / 100');
bind('duration','local',v=>{
 const angle=20+v/2,frac=Math.min(angle/180,1),x=k=>48+k*2.36;
 let g=txt(282,23,'扩大后的半径　'+angle+'°',dark,700,20)+rec(48,60,472,22,'#d4dfdb')+rec(48,60,47.2,22,dark)+rec(95.2,60,Math.max(0,(angle-20)*2.36),22,mint)+line(x(180),36,x(180),96,fire,3)+txt(x(180),117,'180°',fire,700)+dot(x(angle),71,6,fire);
 g+=txt(x(20),117,'20°',dark,600)+txt(280,145,frac<1?'仍有一块开区域未被覆盖':'代数上已能生成全局操作',frac<1?fire:mint,650);
 return [g,'半径参数为 20° + '+v+'° ÷ 2 = '+angle+'°。'+(v<320?'只要还要求严格保住原场态，局域仪器就读不到新信息。':'已到达覆盖界限。实际装置能否完成测量还要另查。')]
});
bind('eta','signal',v=>{
 const s=v/100,x=k=>60+4.6*k,y=k=>116-k*.94;
 let g='';
 for(let i=0;i<3;i++)g+=line(60,116-94*i/2.1425,520,116-94*i/2.1425)+txt(32,122-94*i/2.1425,i);
 for(let i=0;i<=100;i+=25)g+=txt(x(i),144,i+'%');
 g+=line(60,116,520,22,mint,3)+dot(x(v),y(v),6)+txt(x(v)+(v<65?70:-70),y(v)+(v<65?-29:32),(2.1425*s).toFixed(4),fire,700,20)
 return [g,'全圈相位的扰动至多为 '+((1-Math.sqrt(1-s*s))/2).toFixed(5)+'。这一读法的半圈判别优势至少为百万分之 '+(2.1425*s).toFixed(4)+'。']
},'%');
function capCount(w){return Math.ceil(Math.log(.01)/Math.log1p(-4.91435718e-7*Math.sin(deg*w/2)**2))-1}
bind('width','rare',w=>{
 let x=k=>65+5.15*(k-1),y=k=>118-24*(Math.log10(capCount(k))-7.1),g='';
 for(let i=8;i<=11;i++)g+=line(65,118-24*(i-7.1),524,118-24*(i-7.1))+txt(29,124-24*(i-7.1),'10^'+i,dark,500,14)
 for(let i of [1,20,40,60,90])g+=txt(x(i),144,i+'°');
 const pts=Array.from({length:357},(_,i)=>x(1+i/4)+' '+y(1+i/4))
 g+=path('M'+pts.join(' L'),'none',mint,3)+dot(x(w),y(w),6)+txt(358,30,'需要选取的量子数（对数刻度）',dark,600,16);
 return [g,'容许 '+w+'° 偏差时，选中约 '+capCount(w).toExponential(3)+' 个量子的分支即可。越要求准确，满足筛选条件的分支越罕见。']
});
bind('stage','law',v=>{
 let g='';
 const p=['单时态不变','关联冻结','干预后也冻结','时空终止'],q=['仍可能有条件写入','这一套量不再报时','许可操作也唤不回','另需不可延拓证明'];
 for(let i=0;i<4;i++){const x=4+284*(i%2),y=5+72*Math.floor(i/2),a=i===v;g+=rec(x,y,274,64,a?dark:'#d9e6e1')+txt(x+137,y+23,p[i],a?'#e2f7f2':dark,650)+txt(x+137,y+48,q[i],a?'#ffd19f':mint,550)}
 return [g,'选定条件下，'+['整个态平稳。用双空白条件筛出的内部进程仍能出现变化。','所有指定两时关联都与当场相同。还须说明干预是否能把系统重新送入活动状态。','在规定的全部可达分支里，插入等待或删去等待都不会改变报告。','判断是否存在未来类时路径必须另查几何。前面三项都没有直接给出答案。'][v]]
},' / 3');
