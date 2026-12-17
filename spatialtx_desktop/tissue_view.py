"""Local offline viewer, embeds only the selected section."""
import base64
import io
import json
from PIL import Image


def render(spots, edges, meta, image, title):
    buf=io.BytesIO()
    if image is not None:
        Image.fromarray(image).save(buf,format="PNG")
    source=base64.b64encode(buf.getvalue()).decode()
    fields=edges.drop(columns=['barcode_i','barcode_j'])
    data=json.dumps(dict(meta=meta, title=title, spots=json.loads(spots.to_json(orient='records',double_precision=6)),
                         edges=json.loads(fields.to_json(orient='records',double_precision=15))),allow_nan=False)
    return TEMPLATE.replace("IMAGE_SOURCE",source).replace("REVIEW_DATA",data.replace("<","\\u003c"))


TEMPLATE=r"""<!DOCTYPE html><html lang="ko"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>SpatialTX · Tissue Review</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f2f5f5;color:#102f39;font:15px/1.65 "Malgun Gothic",Arial,sans-serif;word-break:keep-all}
main{max-width:1250px;margin:auto;padding:22px}header{border-top:4px solid #105e5e;padding:16px 0}h1{font-size:26px;margin:6px 0}h2{font-size:18px;margin:10px 0}small{font-weight:700;letter-spacing:1.5px;color:#126960}
section{display:grid;grid-template-columns:1.72fr 1fr;background:white;border:1px solid #cddbdd;border-radius:12px;overflow:hidden}
figure{background:#d5dfe1;margin:0;display:grid;place-items:center;min-width:0}
canvas{width:100%;max-height:82vh;object-fit:contain;cursor:crosshair}aside,article{padding:20px}
button,select{font:inherit;border:1px solid #acbfc2;padding:6px 9px;border-radius:6px;background:white;color:#153a44;max-width:100%;cursor:pointer}
select{width:100%}button[aria-pressed=true]{background:#11595b;color:white}label{display:block;margin:10px 0}
#detail,#qc{background:#eef6f4;border-radius:6px;padding:11px;font-size:14px;overflow-wrap:anywhere}
#key{margin:12px 0}b{font-weight:bold}i{display:inline-block;height:12px;width:12px;border:1px solid #345;border-radius:50%;margin-right:4px}
article{background:white;margin-top:14px;border-radius:10px}p{margin:8px 0}
@media(max-width:800px){section{display:block}main{padding:10px}canvas{max-height:60vh}aside{padding:14px}}
</style>
<main><header><small>SPATIALTX STUDIO　/　TISSUE REVIEW　·　RESEARCH PREVIEW</small>
<h1 id="title"></h1><div id="subtitle"></div></header>
<section><figure><canvas width="1700" height="1700" id="map"></canvas></figure><aside>
<small>01　/　LAYERS</small><h2>조직과 나란히 점검하기</h2>
<select id="mode" aria-label="표시 레이어"></select>
<label id="budget">연결 선택 범위 · Top edges
<select id="fraction"><option value="0.05">5%</option><option value="0.10">10%</option></select></label>
<label id="sharedBox"><input type="checkbox" id="shared"> W 계산 가능 연결만 비교 · Common support</label>
<label id="refbox" hidden><input id="ref" type="checkbox"> 병리 주석과 대조 · HER2ST</label>
<div><button id="fit">조직 전체</button> <button id="all">모든 좌표</button> <button id="zoom">선택 확대</button></div>
<label>표시 강도 <input id="alpha" type="range" min="0" max="100" value="90"></label>
<div id="key"></div><p id="desc"></p>
<div id="detail">스폿을 누르면 신호와 검출 여부가 표시됩니다. 위치를 선택하고 확대할 수 있습니다.</div>
<h2>분석 범위</h2><div id="qc"></div></aside></section>
<article><small>02　/　INTERPRETATION</small>
<p>기존 Main Mapper 기본값을 유지하고 별도 경로에서 비교합니다. 조직 밖으로 표시된 스폿, 영상 범위 밖 중심점과 총 카운트 0은 새 계산에서 제외합니다. 배율이나 조직의 일부 촬영 여부를 확인하세요. 영상 안에 들어와도 정합은 따로 확인해야 합니다.</p>
<p>새 C와 S는 스폿별 총 카운트 1만 환산 후 log1p와 유전자별 표준화를 거칩니다. 신호가 없는 쪽을 우세로 해석하지 않도록 R을 보류합니다. G는 방향값이 유효한 격자 직접 이웃과의 절대 차이 평균입니다. 연결이 없으면 G를 보류합니다. C와 S가 각각 80백분위 이상이고 G가 60백분위 이상인 양쪽 검출 위치를 후보로 표시합니다.</p>
<p>W는 실험용 점수입니다. 기존 Main Mapper의 기본 유전자 평균(중심화 전)에서 A와 D를 계산하고 두 지점의 활동량으로 방향 차이에 가중치를 줍니다. 1만 카운트 환산 분기와 구분합니다. W가 없으면 해당 연결은 표시하지 않습니다.</p>
<p>Experimental W weights |ΔD| by the harmonic mean of endpoint activity. Missing direction leaves W undefined. The ranking uses the selected fraction of eligible edges, rounded up. Only positive scores are drawn. Ties follow file order. Common support restricts every ranking to edges with a defined W.</p>
<p>주석은 순위 계산에 쓰이지 않습니다. 병리 주석이 있는 경우에만 대조 표시가 가능합니다. 회색은 판독 보류 또는 미주석입니다. C·S는 면역과 기질의 상대 신호이며 E는 상피 대리 신호입니다. 실제 세포 접촉이나 악성 여부는 판정할 수 없습니다.</p>
<p id="model"></p><p id="genes"></p></article></main>
<script>
const data=REVIEW_DATA, s=data.spots,e=data.edges,m=data.meta,$=id=>document.getElementById(id), c=$('map'),ctx=c.getContext('2d'),img=new Image();
const hasRef='pathology' in s[0], hasImg=m.image_scale!==null;
$('title').textContent=data.title;
$('subtitle').textContent=m.platform+'  /  '+s.length+' spots  /  기존 '+m.legacy_candidates+'곳 · 재계산 '+m.review_candidates+'곳 · 공통 '+m.shared+'곳';
$('qc').textContent='분석 포함 '+m.usable+' / '+s.length+' · 영상 밖 '+(m.outside??'확인 불가')+' · C/S 동시 미검출 '+m.both_undetected+' · R 보류 '+(s.length-m.R_supported)+' · G 보류 '+m.no_G+' · 유효 연결 '+m.direct_edges+'개';
$('genes').textContent='누락 유전자　'+Object.entries(m.missing_genes).map(([k,v])=>k+' '+(v.join(', ')||'없음')).join('　');
$('model').textContent=m.reference_training?'HER2ST 연구용 모델 학습 절편　'+m.reference_training.join(', ')+' · 다른 조직으로 일반화되지 않았습니다.':'';
const modes={compare:'기존 후보와 재계산 비교',raw:'원본 보기',support:'미검출 및 좌표 점검',R:'검출을 확인한 R',G:'직접 이웃 G',grid:'격자 이웃 연결',legacy_first:'기존 후보 우선 순위',legacy_delta:'기존 R 차이',CS:'면역·기질 대조 점수'};
if('W' in e[0]){
 modes.W='W · 활동량 가중 경계 / Experimental';
 modes.direction_delta='|ΔD| · 방향 차이 / Direction contrast';
 $('qc').textContent+=' · W 계산 가능 '+m.W_defined+'쌍 · 보류 '+m.W_unavailable+'쌍';
}
if('ES' in e[0])modes.ES='상피·기질 대조 점수';
if('reference_CS' in e[0]){modes.reference_CS='HER2ST 모델 · 면역 침윤과 결합조직';modes.reference_ES='HER2ST 모델 · 침윤암과 결합조직'}
if(hasRef)modes.labels='병리의 구역 주석';
for(let [k,v] of Object.entries(modes))$('mode').add(new Option(v,k));
let view=hasImg?'fit':'all',p=null,L,T,Z;
const dots=['#24f0c6','#ff942f','#ffe450','#89969d','#f04689','#48afff','#da85ff'];
const labelColors={'invasive cancer':4,'connective tissue':0,'immune infiltrate':2,'cancer in situ':6,'adipose tissue':1,'breast glands':5};
const key=xs=>$('key').innerHTML=xs.map(([i,l])=>'<i style="background:'+dots[i]+'"></i>'+l).join('　');
const num=v=>v===null?'보류':v.toFixed(2);
const xs=s.map(a=>a.x),ys=s.map(a=>a.y),min=a=>a.reduce((u,v)=>Math.min(u,v)),max=a=>a.reduce((u,v)=>Math.max(u,v));
let span=Math.max(max(xs)-min(xs),max(ys)-min(ys),1);
const lengths=e.map(t=>Math.hypot(s[t.i].x-s[t.j].x,s[t.i].y-s[t.j].y)).sort((a,b)=>a-b);
const radius=m.diameter/2||lengths[Math.floor(lengths.length/2)]*.24;
function draw(){
let mode=$('mode').value,rank=mode in e[0],ref=hasRef&&rank&&$('ref').checked;
$('budget').style.display=rank?'block':'none';
$('sharedBox').style.display=rank&&'W' in e[0]?'block':'none';
$('refbox').style.display=hasRef&&rank?'block':'none';
let w=img.width,h=img.height;L=0;T=0;
if(view=='all'||!hasImg){L=Math.min(0,min(xs))-span*.03;T=Math.min(0,min(ys))-span*.03;w=Math.max(w,max(xs))-L+span*.03;h=Math.max(h,max(ys))-T+span*.03}
if(view=='zoom'){let q=p||s.find(v=>v.interface)||s[Math.floor(s.length/2)];w=h=Math.max(radius*18,span*.14);L=q.x-w/2;T=q.y-w/2}
Z=1800/Math.max(w,h);c.width=Math.max(1,w*Z);c.height=Math.max(1,h*Z);
ctx.setTransform(Z,0,0,Z,-L*Z,-T*Z);
if(hasImg)ctx.drawImage(img,0,0);
ctx.globalAlpha=$('alpha').value/100;
for(let a of ['all','fit','zoom'])$(a).setAttribute('aria-pressed',a===view);
function ring(v,k,r=radius){
ctx.beginPath();ctx.arc(v.x,v.y,r,0,Math.PI*2);ctx.fillStyle=dots[k]+'66';ctx.fill();
ctx.strokeStyle='#122432';ctx.lineWidth=Math.max(3/Z,r*.28);ctx.stroke();ctx.strokeStyle=dots[k];ctx.lineWidth=Math.max(1.8/Z,r*.17);ctx.stroke()}
function line(t,k,width){ctx.beginPath();ctx.moveTo(s[t.i].x,s[t.i].y);ctx.lineTo(s[t.j].x,s[t.j].y);
ctx.strokeStyle='#112831';ctx.lineWidth=width*1.55;ctx.stroke();ctx.strokeStyle=dots[k];ctx.lineWidth=width;ctx.stroke()}
let desc='';key([]);
if(mode==='compare'){key([[0,'공통'],[1,'기존만'],[2,'새 후보만']]);for(let v of s)if(v.interface||v.legacy_interface)ring(v,v.interface?v.legacy_interface?0:2:1)}
if(mode==='labels'){key(Object.entries(labelColors).map(([k,v])=>[v,k]));for(let v of s)ring(v,labelColors[v.pathology]??3)}
if(mode==='support'){key([[4,'범위 제외'],[1,'두 축 미검출'],[3,'방향 보류'],[0,'방향 유효']]);for(let v of s)ring(v,!v.valid?4:!v.C_detected&&!v.S_detected?1:v.R_supported?0:3)}
if(mode==='grid'){key([[0,'유효 연결']]);for(let t of e)if(t.eligible)line(t,0,Math.max(2/Z,radius*.11))}
if(mode==='R'||mode==='G'){key(mode==='R'?[[5,'S 우세'],[4,'C 우세'],[3,'보류 또는 0']]:[[2,'상위 40%'],[0,'나머지'],[3,'보류']]);
let g=s.map(v=>v.G).filter(v=>v!==null).sort((a,b)=>a-b),j=.6*(g.length-1),cut=g[Math.floor(j)]+(j%1)*(g[Math.ceil(j)]-g[Math.floor(j)]);
for(let v of s)ring(v,v[mode]===null?3:mode==='R'?v.R>0?4:v.R<0?5:3:v.G>=cut?2:0)}
if(rank){let pool=e.filter(t=>t.eligible&&(!$('shared').checked||t.W!=null));
let a=pool.filter(t=>t[mode]!==null).sort((u,v)=>v[mode]-u[mode]),n=Math.ceil(Number($('fraction').value)*pool.length);
let sel=a.slice(0,n).filter(t=>t[mode]>0),es=mode.endsWith('ES'),k=es?'ES_ref':'CS_ref';
if(ref){key([[0,'주석과 일치'],[1,'같은 구역'],[3,'두 구역 외'],[2,'놓친 경계']]);let set=new Set(sel);
for(let t of a)if(t[k]===1&&!set.has(t))line(t,2,Math.max(4/Z,.28*radius));
desc=(es?'침윤암':'면역 침윤')+' ↔ 결합조직 · 선택 '+sel.length+'쌍 중 두 구역 내 '+sel.filter(t=>t[k]!==null).length+'쌍, 일치 '+sel.filter(t=>t[k]===1).length+'쌍';
}else{key([[0,'상위 연결']]);desc=sel.length+' / '+pool.length+'쌍 표시'}
if(mode==='W'||mode==='direction_delta')desc+=' · '+(pool.length-a.length)+'쌍 보류 · '+m.W_source;
for(let t of sel)line(t,!ref?0:t[k]===null?3:t[k]===1?0:1,Math.max(6/Z,.42*radius))}
$('desc').textContent=desc;
if(p&&mode!=='raw')ring(p,2,radius*1.35);
if(p)$('detail').textContent=p.barcode+' · 카운트 '+p.depth+' · C '+num(p.C)+' · S '+num(p.S)+' · R '+num(p.R)+' · G '+num(p.G)+' · C 검출 '+(p.C_detected?'O':'X')+' · S 검출 '+(p.S_detected?'O':'X')+' · G 이웃 '+p.G_neighbors+(hasRef?' · '+p.pathology:'');
if(p&&'activity_A' in p){
 $('detail').textContent+=' · A '+num(p.activity_A)+' · D '+num(p.direction_D)+' · Q '+num(p.coactivation_Q);
 if(mode==='W'){
  const links=e.filter(t=>t.eligible&&(s[t.i]===p||s[t.j]===p));
  $('detail').textContent+=' · W '+links.map(t=>num(t.W)).join(' / ');
 }
}
}
c.onclick=ev=>{let r=c.getBoundingClientRect(),z=Math.min(r.width/c.width,r.height/c.height),x=L+(ev.clientX-r.left-(r.width-c.width*z)/2)/z/Z,y=T+(ev.clientY-r.top-(r.height-c.height*z)/2)/z/Z;
let best=Infinity;for(let v of s){let d=Math.hypot(x-v.x,y-v.y);if(d<best){best=d;p=v}}draw()};
$('fit').disabled=!hasImg;for(let k of ['fit','all','zoom'])$(k).onclick=()=>{view=k;draw()};
$('alpha').oninput=$('ref').onchange=$('mode').onchange=$('shared').onchange=$('fraction').onchange=draw;
if(hasImg){img.onload=draw;img.src='data:image/png;base64,IMAGE_SOURCE'}else draw();
</script></html>"""
