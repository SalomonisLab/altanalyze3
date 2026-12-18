"""Export a self-contained, offline browser for the full frozen interaction screen."""

import argparse, base64, gzip, json
from pathlib import Path
import numpy as np
import pandas as pd

if __package__:
    from .isoComm_report import validate, core
else:
    from isoComm_report import validate, core

HTML = r"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>isoComm · functional isoform explorer</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f4f7f7;color:#172e40;font:14px/1.47 system-ui,sans-serif}header{padding:19px 4%;background:#142e40;color:white;display:flex;align-items:center;justify-content:space-between}strong{font-weight:650}header strong{font-size:21px}header span{color:#c0e8e0;font-size:13px}main{margin:24px auto;width:92%;max-width:1600px}h1{font-size:26px;letter-spacing:-.6px;margin:0}p{margin:5px 0 13px}small,.muted{color:#496374}section{background:white;border:1px solid #d8e3e5;border-radius:8px;padding:17px;margin-top:14px}.tools,.row{display:flex;gap:13px;flex-wrap:wrap;align-items:end}.tools label{flex:1;font-size:12px;font-weight:600}.tools label:first-child{flex:2}input,select,button{font:inherit;background:white;border:1px solid #b9ced1;padding:9px;border-radius:5px;width:100%;color:inherit;margin-top:4px}button{cursor:pointer;font-weight:600;width:auto}button:disabled{opacity:.4}button:hover{background:#edf5f3}label{min-width:114px}.table{overflow:auto;max-height:54vh}table{border-collapse:collapse;white-space:nowrap;width:100%;font-size:13px;font-variant-numeric:tabular-nums}th,td{text-align:left;border-bottom:1px solid #e3e9ec;padding:9px 11px}th{position:sticky;top:0;background:#ecf2f3;z-index:1}tr.sel{background:#ddf3ee}tbody tr:hover{cursor:pointer;background:#eaf6f5}.plus{color:#ae392c}.minus{color:#2459b3}#status{margin-right:auto}.row{align-items:center;margin:9px 0}h2{font-size:18px;margin:0 0 6px}.badges{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px;margin-top:10px}.badges div{border-left:3px solid #087f71;padding:0 12px}.badges b{font-size:17px;display:block}#info{border-left:5px solid #087f71}#note{background:#fff5de;padding:9px 14px;border-radius:5px;color:#654118}footer{margin:15px 0 40px;color:#455e70;font-size:12px}
</style>
<header><strong>isoComm</strong><span>FUNCTIONAL ISOFORM DISCOVERY &nbsp; / &nbsp; OFFLINE</span></header><main>
<h1>Ligand, receptor and response evidence</h1>
<p id="subtitle"></p><div id="note"></div>
<section><div class="tools">
<label>Gene, state, pathway or target<input type="search" id="term" placeholder="Search all tested interactions"></label>
<label>Prior<select id="source"><option value="">Both sources</option></select></label>
<label>Minimum reads per subunit<input id="depth" type="number" min="0" value="0"></label>
<label>Sign<select id="sign"><option value="0">All changes</option><option value="1">Increase</option><option value="-1">Decrease</option></select></label>
<label>State pairs<select id="kind"><option value="all">All</option><option value="cross">Between states</option><option value="self">Within state</option></select></label>
<button id="reset">Reset</button></div>
<div class="row"><strong id="status">Loading local evidence…</strong><button id="back">Previous</button><button id="more">Next</button><button id="download">Save filtered TSV</button></div>
<div class="table"><table><thead><tr><th>Rank</th><th>Sender → receiver</th><th>Ligand → receptor</th><th>Prior</th><th>Program</th><th>Δ product</th><th>Min reads</th><th>n R/C</th><th>Exact P</th><th>BH q</th><th>Response target</th></tr></thead><tbody id="rows"></tbody></table></div></section>
<section id="info"></section>
<footer>Rank is fixed across all assessed combinations, including self interactions. Search uses literal substrings. Read filters affect only this view. Minimum reads refers to the least supported required subunit in any included donor. Δ is the difference between group means of within-donor products. Each endpoint is the geometric mean of reference-retaining, predicted non-NMD fractions. A database association does not establish physical binding or signaling. P values use exact two-sided label permutations. BH correction covers the complete edge family. Response genes have a separate correction family. No external requests or telemetry.</footer>
</main>
<script>
const meta=__META__, $=id=>document.getElementById(id), fmt=n=>Number(n).toLocaleString('en-US'), num=x=>x===''?'—':Number(x).toFixed(3), esc=x=>String(x).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const [C,R]=meta.contrast;
$('subtitle').textContent=C+' minus '+R+'  ·  '+fmt(meta.assessed)+' tested combinations out of '+fmt(meta.total)+'  ·  R/C = '+R+'/'+C+' donors.';
$('note').textContent=fmt(meta.edge_q05)+' edges at BH q ≤ 0.05. Sparse observations can generate extreme estimates. Interpret ranked changes as hypotheses.';
let entries=[],hits=[],at=0,pick=-1,head='',timer;
function show(i){
pick=i;const a=entries[i].split('\t').map(esc);
$('info').innerHTML='<h2>'+a[1]+' → '+a[2]+' &nbsp; / &nbsp; '+a[3]+' → '+a[4]+'</h2><p>Global rank '+fmt(i+1)+' · '+a[5]+' · '+a[6]+'</p><div class="badges">'+
[['Mean product · '+esc(R)+' → '+esc(C),num(a[14])+' → '+num(a[15])],['Ligand / receptor terms',num(a[16])+' / '+num(a[17])],['Covariation term',num(a[18])],['Omit-one range',num(a[19])+' to '+num(a[20])],['Median reads · ligand / receptor',a[21]+' / '+a[22]],['Assessed response targets',a[23]+'/'+a[24]],['Largest target change · separate test',a[13]?a[13]+'  '+num(a[25]):'Unavailable'],['Target BH q',num(a[26])]].map(x=>'<div><small>'+x[0]+'</small><b>'+x[1]+'</b></div>').join('')+'</div>';
document.querySelectorAll('tbody tr').forEach(t=>t.classList.toggle('sel',Number(t.dataset.id)===i))
}
function page(){
$('status').textContent=fmt(hits.length)+' matches'+(hits.length?'    ·    '+fmt(at+1)+'–'+fmt(Math.min(at+60,hits.length)):'');$('back').disabled=!at;$('more').disabled=at+60>=hits.length;
$('rows').innerHTML=hits.slice(at,at+60).map(i=>{let a=entries[i].split('\t').map(esc);return '<tr tabindex="0" data-id="'+i+'"><td>'+fmt(i+1)+'</td><td>'+a[1]+' → '+a[2]+'</td><td><strong>'+a[3]+' → '+a[4]+'</strong></td><td>'+a[5]+'</td><td>'+a[6]+'</td><td class="'+(+a[7]>0?'plus':'minus')+'"><strong>'+num(a[7])+'</strong></td><td>'+a[8]+'</td><td>'+a[9]+'/'+a[10]+'</td><td>'+num(a[11])+'</td><td>'+num(a[12])+'</td><td>'+(a[13]||'—')+'</td></tr>'}).join('');
document.querySelectorAll('tbody tr').forEach(t=>{t.onclick=()=>show(+t.dataset.id);t.onkeydown=e=>{if(e.key==='Enter')t.click()}});
if(hits.length)show(hits[at]);else $('info').textContent='No tested interaction matches. Reset filters to restore the full screen.';
document.querySelector('.table').scrollTop=0;
}
function filter(){
let term=$('term').value.toLowerCase().trim(),source=$('source').value,d=+$('depth').value,s=+$('sign').value,k=$('kind').value;
hits=[];at=0;for(let i=0;i<entries.length;i++){let line=entries[i];if(term&&!line.toLowerCase().includes(term))continue;
if(source||d||s||k!=='all'){const a=line.split('\t',11);if((source&&a[5]!==source)||+a[8]<d||(s&&s*Number(a[7])<=0)||(k==='self'&&a[1]!==a[2])||(k==='cross'&&a[1]===a[2]))continue}hits.push(i)}
page()
}
async function init(){
let bytes=Uint8Array.from(atob(document.getElementById('compressed').textContent.trim()),c=>c.charCodeAt(0));
const raw=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
entries=raw.trimEnd().split('\n');head=entries.shift();if(entries.length!==meta.assessed)throw Error('Invalid data length');
for(let f of meta.sources)$('source').add(new Option(f,f));
for(let id of ['term','source','depth','sign','kind'])$(id).oninput=()=>{clearTimeout(timer);timer=setTimeout(filter,160)};
$('reset').onclick=()=>{for(let id of ['source','sign','kind'])$(id).selectedIndex=0;$('term').value='';$('depth').value=0;filter()};
$('more').onclick=()=>{at+=60;page()};$('back').onclick=()=>{at=Math.max(0,at-60);page()};
$('download').onclick=()=>{let link=document.createElement('a');link.href=URL.createObjectURL(new Blob([[head,...hits.map(i=>entries[i])].join('\n')],{type:'text/tab-separated-values'}));link.download='isoComm-selection.tsv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),5000)};
filter()
}
window.onload=()=>init().catch(err=>{$('status').textContent='Could not open local data. Use a current browser supporting gzip decompression. '+err})
</script><script id="compressed" type="application/octet-stream">__PAYLOAD__</script></html>"""


def export(root):
    meta = validate(root)
    report = core.read(root / "figures/report.json")
    core.require(
        report["frozen"] == core.sha(root / "discovery/frozen.json")
        and report["files"]["support.tsv.gz"]
        == core.sha(root / "figures/support.tsv.gz"),
        "Support mismatch",
    )
    df = core.table(root / "discovery/integrated.tsv.gz").merge(
        core.table(root / "figures/support.tsv.gz"), on="edge", validate="1:1"
    )
    meta["sources"] = sorted(df.source.unique())
    keys = "edge sender receiver ligand receptor source program delta min_depth n_reference n_case p q leading_response mean_reference mean_case ligand_term receptor_term covariation_term omit_min omit_max ligand_median receptor_median assessed targets response_delta response_q".split()
    tsv = df[keys].to_csv(sep="\t", index=False, float_format="%.8g")
    payload = base64.b64encode(
        gzip.compress(tsv.encode(), compresslevel=3, mtime=0)
    ).decode()
    text = HTML.replace("__META__", json.dumps(meta).replace("<", "\\u003c")).replace(
        "__PAYLOAD__", payload
    )
    (root / "isoComm.html").write_text(text)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    export(p.parse_args().root)
