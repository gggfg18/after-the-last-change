'use strict';
const $=s=>document.getElementById(s);
function show(){
  const n=+$('size').value,side=181/n;
  let graph='';
  for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
    graph+='<rect x="'+(76+j*side)+'" y="'+(14+i*side)+'" width="'+(.91*side)+'" height="'+(.91*side)+'" rx="'+(.07*side)+'" fill="'+(j===i?'#99401e':'#146862')+'"/>';
  }
  const lower=Math.ceil(Math.sqrt(n));
  const label=(x,y,t,c='#173a42',fs=19)=>'<text x="'+x+'" y="'+y+'" font-size="'+fs+'" fill="'+c+'">'+t+'</text>';
  $('rank').innerHTML=graph+label(288,44,'主对角线严格为正','#99401e')+label(288,83,'左下方各项为正','#146862')+label(288,120,'右上方为零')+label(288,177,'矩阵秩 = '+n,'#173a42',28);
  $('count').textContent=n;
  $('result').textContent='精确下界为至少 '+lower+' 维。图中只标正值与零，并未按数值大小着色。下界不一定是这个 N 的最小可用维数。';
}
$('size').oninput=show;show();
