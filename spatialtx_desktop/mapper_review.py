"""Audit the exact Main Mapper run. Never recompute or change its scores."""
import base64
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

from .tissue_review import geometry


def audit(adata, fields, options):
    _, xy, inside, img, diameter, scale = geometry(adata)
    df = pd.DataFrame({"barcode": adata.obs_names, "x": xy[:, 0], "y": xy[:, 1]})
    for name in ("C", "S", "R", "G", "interface", "diffuse"):
        df[name] = fields[name]
    df["in_frame"] = inside if img is not None else pd.NA
    df["in_tissue"] = pd.NA
    if "in_tissue" in adata.obs:
        tissue = pd.to_numeric(adata.obs["in_tissue"], errors="coerce")
        df["in_tissue"] = tissue.where(tissue.isin([0, 1])).to_numpy()
    c, s = fields["C_activity"], fields["S_activity"]
    # A zero in centered or batch-corrected data need not mean no detection.
    checkable = (options.input_scale != "processed" and fields.get("activity_source_check", False)
                 and np.isfinite(c).all() and np.isfinite(s).all())
    reason = np.full(len(df), "supported" if checkable else "unknown_scale", dtype=object)
    if checkable:
        reason[(fields["R"] > 0) & (c == 0)] = "positive_without_C"
        reason[(fields["R"] < 0) & (s == 0)] = "negative_without_S"
        reason[(c == 0) & (s == 0)] = "both_zero"
    else:
        reason[:] = "unknown_scale"
    df["signal_check"] = reason
    outside = ~inside
    off = df["in_tissue"].eq(0).fillna(False).to_numpy(dtype=bool)
    df["R_review"] = df.R.where((reason == "supported") & inside & ~off)
    df["C_input_mean"] = c
    df["S_input_mean"] = s
    df["candidate_check"] = np.where(df.interface & (outside | off), "check_location",
        np.where(df.interface & df.R_review.isna(), "check_signal", ""))
    meta = dict(
        frame_outside=int(outside.sum()) if img is not None else None,
        frame_status="no_image" if img is None else ("check_bounds" if outside.any() else "in_bounds"),
        frame_scale=scale if img is not None else None,
        off_tissue=int(off.sum()) if df["in_tissue"].notna().any() else None,
        both_zero=int(((c==0)&(s==0)).sum()) if checkable else None,
        positive_without_C=int(((fields["R"]>0)&(c==0)).sum()) if checkable else None,
        negative_without_S=int(((fields["R"]<0)&(s==0)).sum()) if checkable else None,
        signal_status=("unknown" if not checkable else
                       "provisional" if options.input_scale=="legacy_auto" else "declared"),
        R_held=int(df.R_review.isna().sum()),
        flagged_candidates=int(df.candidate_check.ne("").sum()),
        diameter=float(diameter) if np.isfinite(diameter) and diameter>0 else None,
    )
    return df, meta, img


def export(adata, fields, metrics, options, folder, c_genes, s_genes, quantiles, embed):
    df, meta, img = audit(adata, fields, options)
    folder = Path(folder)
    csv_path = folder/"mapper_review.csv"
    if not embed:
        df = df.drop(columns="barcode")
        df.insert(0, "input_row_0based", np.arange(len(df)))
    df.to_csv(csv_path, index=False)
    html_path = folder/"mapper_review.html"
    result = {"mapper_"+k:v for k,v in meta.items()}
    result.update(mapper_review_csv=str(csv_path),mapper_review_html="",mapper_review_error="")
    if embed:
        encoded=""
        if img is not None:
            buf=io.BytesIO()
            Image.fromarray(img).save(buf, format="PNG")
            encoded=base64.b64encode(buf.getvalue()).decode("ascii")
        config=dict(sample=metrics["sample"], C=c_genes, S=s_genes,
                    input=options.input_layer or "X", scale=options.input_scale,
                    smoothing=options.smoothing_mode, normalization=options.normalization_mode,
                    quantiles=quantiles, **meta)
        data=json.dumps(config,ensure_ascii=False,allow_nan=False).replace("<","\\u003c")
        records=df.to_json(orient="records",double_precision=10).replace("<","\\u003c")
        html=VIEW.replace("IMAGE_BASE64",encoded).replace("PAYLOAD","["+data+","+records+"]")
        html_path.write_text(html,encoding="utf-8")
        result["mapper_review_html"]=str(html_path)
    return result


def summary(metrics):
    if pd.notna(metrics.get("mapper_review_error")) and metrics.get("mapper_review_error"):
        return "Tissue check unavailable · "+str(metrics["mapper_review_error"])
    if pd.isna(metrics.get("mapper_frame_status")):
        return ""
    def number(key):
        value=metrics.get("mapper_"+key)
        return "N/A" if pd.isna(value) else str(int(value))
    return ("Tissue check · "+str(metrics["mapper_frame_status"])+
            "  |  Outside image "+number("frame_outside")+"  |  Off tissue "+number("off_tissue")+
            "\nR held "+number("R_held")+"  |  R > 0 without C "+number("positive_without_C")+
            "  |  R < 0 without S "+number("negative_without_S")+
            "\nCandidates to review "+number("flagged_candidates")+"  |  Signal check "+str(metrics["mapper_signal_status"])+
            "\nBounds alone cannot verify registration. Original scores are preserved.")


VIEW=r"""<!doctype html><html lang="ko"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>SpatialTX Studio · Main Mapper</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#eef3f2;color:#153745;font:15px/1.65 "Malgun Gothic",sans-serif;word-break:keep-all}main{max-width:1240px;margin:auto;padding:22px}header{border-top:4px solid #116761;padding:16px 0}small{font-weight:700;color:#136b62;letter-spacing:1px}h1{margin:5px 0;font-size:26px;overflow-wrap:anywhere}section{display:grid;grid-template-columns:1.8fr 1fr;background:white;border:1px solid #c7d7d7;border-radius:10px;overflow:hidden}figure{margin:0;background:#d4dfdf;display:grid;place-items:center;min-width:0}canvas{display:block;width:100%;max-height:82vh;object-fit:contain;cursor:crosshair}aside,article{padding:18px}article{background:white;border-radius:10px;margin:15px 0}button,select{font:inherit;color:inherit;padding:6px 9px;background:white;border:1px solid #adbfbf;border-radius:6px;margin:4px 0;cursor:pointer}select{width:100%}button.active{background:#145e61;color:white}#detail,#qc{background:#edf5f4;padding:11px;border-radius:7px;font-size:14px;margin:12px 0;white-space:pre-line;overflow-wrap:anywhere}#config{overflow-wrap:anywhere}#key{margin-top:12px}i{display:inline-block;width:12px;height:12px;border-radius:50%;border:1px solid #445;margin-right:4px}p{margin:8px 0}input{vertical-align:middle}#warning{color:#904211} @media(max-width:760px){main{padding:10px}section{display:block}canvas{max-height:58vh}aside{padding:13px}}
</style>
<main><header><small>SPATIALTX STUDIO　/　MAIN MAPPER　·　조직 대조</small><h1 id="title"></h1><div id="warning"></div></header>
<section><figure><canvas id="map"></canvas></figure><aside>
<small>분석 결과</small>
<select aria-label="표시할 결과" id="layer"><option value="interface">Interface · 원래 후보</option><option value="R_review">R · 방향 판단 보류 적용</option><option value="R">R · 원래 점수</option><option value="C">C · 면역 프로그램</option><option value="S">S · 기질 프로그램</option><option value="G">G · 공간 변화</option><option value="diffuse">Diffuse · 분산 후보</option><option value="qc">좌표 및 신호 점검</option><option value="raw">조직 원본</option></select>
<div><button id="fit">영상 전체</button> <button id="all">모든 좌표</button> <button id="zoom">선택 확대</button></div>
<label>표시 강도 <input type="range" id="alpha" min="0" max="100" value="85"></label>
<div id="key"></div><div id="qc"></div>
<small>스폿 상세</small><div id="detail">조직에서 확인할 스폿을 누르세요. ‘선택 확대’로 주변을 확인할 수 있습니다.</div>
<button id="next">다음 점검 위치 →</button>
</aside></section>
<article><small>이번 실행의 설정</small><div id="config"></div>
<p>원래 점수와 후보는 그대로 보존합니다. 검토용 R은 양쪽 입력이 모두 0이거나 우세한 쪽의 입력이 0인 경우, 영상 밖이거나 조직 밖으로 표시된 경우에 보류합니다. 처리된 값에서 0의 의미를 확인할 수 없으면 방향 해석을 보류합니다. 미검출은 세포가 없다는 뜻이 아닙니다.</p>
<p>조직의 일부만 촬영한 경우에도 영상 밖 좌표가 있을 수 있습니다. 이 화면은 위치를 자동 보정하지 않습니다. 원의 지름 정보가 없으면 표시용 크기로 그립니다. R은 상대 점수이고 G는 기존 이웃 계산값입니다. 별도 Tissue Review의 격자 재계산과 구분하세요. 연구용이며 임상 판독에 사용할 수 없습니다.</p></article></main>
<script>
const [m,s]=PAYLOAD,$=id=>document.getElementById(id),canvas=$('map'),ctx=canvas.getContext('2d'),img=new Image(),has=m.frame_scale!==null;
let view=has?'fit':'all',sel=null,idx=-1,x0,y0,z;
const issues=s.filter(v=>v.R_review===null).sort((a,b)=>Number(b.interface)-Number(a.interface));
const no=v=>v===null?'미확인':v, num=v=>v===null?'보류':v.toFixed(3);
$('title').textContent=m.sample+'  ·  '+s.length+' spots';
$('warning').textContent=(has?'영상 범위와 실제 정합을 따로 확인하세요.':'조직 영상이 없어 좌표만 표시합니다.')+(m.signal_status==='provisional'?' 자동 입력 판별에 따른 잠정 점검입니다.':m.signal_status==='unknown'?' 입력 척도에서 미검출 여부를 확인할 수 없습니다.':'');
$('config').textContent='C  '+m.C.join(', ')+'　/　S  '+m.S.join(', ')+'　/　'+m.input+' · '+m.scale+' · '+m.normalization+' · '+m.smoothing+'　/　C·S·G 분위수 '+m.quantiles.join(' · ');
$('qc').textContent='후보 '+s.filter(v=>v.interface).length+'곳 중 점검 필요 '+m.flagged_candidates+'곳\n영상 밖 '+no(m.frame_outside)+' · 조직 밖 '+no(m.off_tissue)+'\n양쪽 모두 0인 스폿 '+no(m.both_zero)+' · R 보류 '+m.R_held+'\nC가 0인데 R 양수 '+no(m.positive_without_C)+'\nS가 0인데 R 음수 '+no(m.negative_without_S);
let bounds=s.reduce((a,v)=>[Math.min(a[0],v.x),Math.min(a[1],v.y),Math.max(a[2],v.x),Math.max(a[3],v.y)],[Infinity,Infinity,-Infinity,-Infinity]);
const span=Math.max(1,bounds[2]-bounds[0],bounds[3]-bounds[1]),r=m.diameter/2||span/Math.max(18,Math.sqrt(s.length)*5);
const colors=['#16f1cb','#ff9a3b','#ffdf51','#9eaeb5','#ff5174','#46adff'];
function reason(v){if(v.in_frame===false)return '영상 밖';if(v.in_tissue===0)return '조직 밖';return ({supported:'방향 표시 가능',both_zero:'C와 S 모두 0',unknown_scale:'입력 척도 확인 필요',positive_without_C:'C 입력 0 · R 양수',negative_without_S:'S 입력 0 · R 음수'})[v.signal_check]}
function draw(){
let w=img.width,h=img.height;x0=y0=0;
if(view==='all'){x0=Math.min(has?0:Infinity,bounds[0])-span*.035;y0=Math.min(has?0:Infinity,bounds[1])-span*.035;w=Math.max(has?w:-Infinity,bounds[2])-x0+span*.035;h=Math.max(has?h:-Infinity,bounds[3])-y0+span*.035}
if(view==='zoom'){let v=sel||s.find(a=>a.interface)||s[0];w=h=Math.max(20*r,span*.14);x0=v.x-w/2;y0=v.y-h/2}
z=1800/Math.max(w,h);canvas.width=Math.max(1,Math.round(w*z));canvas.height=Math.max(1,Math.round(h*z));ctx.setTransform(z,0,0,z,-x0*z,-y0*z);if(has)ctx.drawImage(img,0,0);
for(let id of ['fit','all','zoom'])$(id).classList.toggle('active',view===id);
const mode=$('layer').value,isMask=['interface','diffuse'].includes(mode),isScore=['C','S','G','R','R_review'].includes(mode);
let legend=isMask?[[0,'기존 후보'],[1,'점검 필요']]:mode==='qc'?[[4,'위치 확인'],[1,'방향 보류'],[0,'표시 가능']]:isScore?[[4,'양수'],[5,'음수'],[3,'0 또는 보류']]:[];
$('key').innerHTML=legend.map(([i,t])=>'<i style="background:'+colors[i]+'"></i>'+t).join('　')+(isScore?'<br>색이 진할수록 절댓값이 큽니다.':'');
let vmax=isScore?s.reduce((mx,v)=>Math.max(mx,Math.abs(v[mode]||0)),1e-10):1;
function circle(a,col,opacity,radius){ctx.globalAlpha=opacity;ctx.beginPath();ctx.arc(a.x,a.y,radius,0,2*Math.PI);ctx.fillStyle=colors[col]+'75';ctx.fill();ctx.strokeStyle='#162f3b';ctx.lineWidth=Math.max(3/z,.27*radius);ctx.stroke();ctx.strokeStyle=colors[col];ctx.lineWidth=Math.max(2/z,.17*radius);ctx.stroke()}
if(mode!=='raw')for(let v of s){if(isMask&&!v[mode])continue;
let value=v[mode],col=isMask?(v.R_review===null?1:0):mode==='qc'?(v.in_frame===false||v.in_tissue===0?4:v.R_review===null?1:0):value>0?4:value<0?5:3;
circle(v,col,$('alpha').value/100*(isScore&&value!==null ? .25+.75*Math.abs(value)/vmax:1),r)}
if(sel){if(mode!=='raw')circle(sel,2,1,r*1.4);$('detail').textContent=sel.barcode+' · '+reason(sel)+'\nC '+num(sel.C)+' · S '+num(sel.S)+'\nR '+num(sel.R)+' → '+num(sel.R_review)+' · G '+num(sel.G)+'\n입력 평균 C '+num(sel.C_input_mean)+' · S '+num(sel.S_input_mean)+'\n'+(sel.interface?'Interface 후보':'Interface 후보 외')+' · x '+sel.x.toFixed(1)+' · y '+sel.y.toFixed(1)}
}
canvas.onclick=ev=>{const b=canvas.getBoundingClientRect(),a=Math.min(b.width/canvas.width,b.height/canvas.height),x=x0+(ev.clientX-b.left-(b.width-canvas.width*a)/2)/a/z,y=y0+(ev.clientY-b.top-(b.height-canvas.height*a)/2)/a/z;
let d=Infinity;for(let v of s){let dist=Math.hypot(v.x-x,v.y-y);if(dist<d){d=dist;sel=v}}draw()};
for(let id of ['fit','all','zoom'])$(id).onclick=()=>{view=id;draw()};
$('fit').disabled=!has;$('next').disabled=!issues.length;
$('next').onclick=()=>{sel=issues[++idx%issues.length];view='zoom';$('layer').value='qc';draw()};
$('alpha').oninput=$('layer').onchange=draw;
if(has){img.onload=draw;img.src='data:image/png;base64,IMAGE_BASE64'}else draw();
</script></html>"""
