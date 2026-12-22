"""Generate an offline detector report from a payload-neutronics fixed-source statepoint."""
import argparse
import json
import math
from pathlib import Path
import warnings

import openmc

if __package__:
    from .source import DEFAULT_PU240_MASS_G, DEFAULT_SOURCE_RATE, PU240_N_PER_S_PER_G
else:  # Direct invocation of python/visualize_statepoint.py
    from source import DEFAULT_PU240_MASS_G, DEFAULT_SOURCE_RATE, PU240_N_PER_S_PER_G

DETECTOR_TALLY = "Detector face current and flux"
LEGACY_TALLY = "Neutrons entering detector front"


def read_results(path, *, include_geometry=True):
    with openmc.StatePoint(path, autolink=False) as sp:
        if sp.run_mode != "fixed source":
            raise ValueError("Expected a fixed-source statepoint.")
        for name in (DETECTOR_TALLY, LEGACY_TALLY):
            try:
                t = sp.get_tally(name=name, scores=["current"])
                break
            except LookupError:
                continue
        else:
            raise LookupError(f"No detector current tally found in {path}")

        mean = t.get_values(scores=["current"], value="mean")
        if mean.size != 1 or t.num_realizations < 2:
            raise ValueError("Expected one detector bin with at least two realizations.")
        data = dict(file=path.name, date=str(sp.date_and_time),
                    version=".".join(map(str, sp.version)), batches=int(sp.current_batch),
                    particles=int(sp.n_particles), runtime=sp.runtime["total"],
                    mean=mean.item(), se=t.get_values(scores=["current"], value="std_dev").item(),
                    area=None, boxes={})
        if "flux" in t.scores:
            data["flux"] = t.get_values(scores=["flux"], value="mean").item()
            data["flux_se"] = t.get_values(scores=["flux"], value="std_dev").item()
        if not include_geometry:
            return data
        detector_id = int(t.find_filter(openmc.CellFilter).bins.item())

    summary = path.with_name("summary.h5")
    if summary.exists():
        try:
            cells = openmc.Summary(summary).geometry.get_all_cells()
            if cells[detector_id].name != "Detector":
                raise ValueError("Detector cell ID mismatch")
            boxes = {c.name: [v.tolist() for v in c.bounding_box]
                     for c in cells.values() if c.name in ("Detector", "Shield")}
            lo, hi = boxes["Detector"]
            area = (hi[1] - lo[1]) * (hi[2] - lo[2])
            if not 0 < area < math.inf:
                raise ValueError("Invalid detector area")
            data.update(area=area, boxes=boxes)
        except (OSError, KeyError, ValueError, RuntimeError) as exc:
            warnings.warn(f"Skipping summary geometry: {exc}")
    return data


PAGE = """<!doctype html>
<html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>payload-neutronics | Detector current and flux</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f5f5;color:#142f37;font:15px/1.5 Arial,sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1040px;margin:auto;padding:32px 20px}
header,.row{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:10px}
header{border-bottom:1px solid #cad5d7;padding-bottom:16px}
strong{letter-spacing:2px;font-size:13px}strong:before{content:'◉';color:#087b72;margin-right:9px}
small,p,footer,label{color:#50666e;font-size:14px}p{margin:5px 0}
h1{font-size:clamp(28px,4vw,40px);letter-spacing:-.04em;margin:26px 0 16px}
h2{font-size:18px;margin:0 0 10px}
section{background:white;border:1px solid #d8e1e2;border-radius:15px;padding:24px;min-width:0}
.hero{background:#12343d;color:white;border:none}
.hero p,.hero small{color:#c9dddd}
.big{font-size:clamp(28px,4vw,42px);font-weight:600;letter-spacing:-.04em;overflow-wrap:anywhere}
.err{font-size:21px;color:#83e1d2;letter-spacing:normal}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:16px;margin:16px 0}
input,select{font:inherit;border:1px solid #bdced0;border-radius:7px;padding:8px;background:white;color:#142f37}
select{background:#214851;color:white;border-color:#68848a}
input{width:100%;margin:5px 0 12px}
dl{margin:0}dl div{display:flex;justify-content:space-between;gap:10px;border-top:1px solid #dde5e5;padding:12px 0}
dd{margin:0;font-weight:600;text-align:right;overflow-wrap:anywhere}
svg{width:100%;display:block}footer{margin-top:18px;overflow-wrap:anywhere}
.chart{margin:25px 9% 40px;height:2px;background:#759196;position:relative}
.band{position:absolute;top:-5px;height:12px;border-radius:6px;background:#60cfbd}
.chart:after{content:'';position:absolute;left:50%;top:-11px;width:3px;background:white;height:24px}
.chart span{position:absolute;top:12px;transform:translateX(-50%);font-size:13px}
@media(max-width:700px){.grid{grid-template-columns:1fr}section{padding:17px}main{padding:16px 12px}}
</style>
<main>
<header><strong>payload-neutronics</strong><small id="run"></small></header>
<div class="row"><h1>Detector current and flux</h1>
<select aria-label="Uncertainty interval" id="interval"><option value="1">±1 standard error</option><option value="1.96">Approx. 95% interval</option></select></div>
<div class="grid" id="scores" aria-live="polite"></div>
<template id="score">
<section class="hero">
<h2></h2>
<div class="big"><span class="estimate"></span> <span class="err"></span></div>
<div class="chart"><div class="band"></div><span class="low"></span><span class="high"></span></div>
<p class="normalized"></p>
<p class="relative"></p>
</section>
</template>
<div class="grid">
<section><h2>Source scaling</h2>
<label>Pu-240 mass (g)<input type="number" min="0" step="any" id="mass"></label>
<label>Source rate (neutrons/s)<input type="number" min="0" step="any" id="rate" value="__RATE__"></label>
<p>Pu-240 spontaneous fission only · __YIELD__ n/s per gram
(<a href="https://cdn.lanl.gov/files/m-app-to-neutron-multiplicity-counting_9ea55.pdf#page=51">LANL, Table 5.1</a>).</p>
<dl aria-live="polite">
<div><dt>Entries per hour</dt><dd id="hour"></dd></div>
<div><dt>Current density (n/cm²/s)</dt><dd id="density"></dd></div>
</dl><p>Uncertainty reflects Monte Carlo sampling only. Scaling assumes unchanged source geometry and spectrum.</p></section>
<section><h2>Detector geometry</h2><div id="layout"></div>
<dl id="face" hidden>
<div><dt id="lengthLabel">Front face side length</dt><dd id="length"></dd></div>
<div><dt>Front face surface area</dt><dd id="area"></dd></div>
</dl>
<p id="geometryNote"></p>
<p>Current counts inward crossings of the front face. A neutron can enter more than once.</p>
<p>Flux shows the OpenMC flux score scaled by source rate, without area normalization.</p></section>
</div>
<section><h2>Run details</h2><div class="row" id="details"></div></section>
<footer id="file"></footer>
</main>
<script>
const d=__DATA__, el=id=>document.getElementById(id);
const fmt=x=>Number(x.toPrecision(5)).toLocaleString('en-US',
  Math.abs(x)>0 && (Math.abs(x)<0.0001 || Math.abs(x)>=1e8)
  ? {notation:'scientific',maximumSignificantDigits:5} : {maximumSignificantDigits:5});
el('run').textContent='OpenMC '+d.version+'  /  Fixed source';
el('file').textContent=d.file+'  ·  '+d.date;
el('details').textContent=[d.batches+' batches',d.particles.toLocaleString('en-US')+' particles per batch',
  (d.batches*d.particles).toLocaleString('en-US')+' histories',fmt(d.runtime)+' s total'].join('   ·   ');
const scores=[
  {id:'current',title:'Front-face current (n/s)',mean:d.mean,se:d.se},
  {id:'flux',title:'Flux score per second',mean:d.flux,se:d.flux_se}
];
for(const score of scores){
  const card=el('score').content.firstElementChild.cloneNode(true);
  card.querySelector('h2').textContent=score.title;
  card.querySelector('.estimate').id=score.id;
  const {mean,se}=score;
  card.querySelector('.normalized').textContent=mean==null ? 'No flux tally in this statepoint.' :
    fmt(mean)+' per source neutron · '+fmt(mean*1e6)+' per million';
  card.querySelector('.relative').textContent=mean==null ? '' : mean===0 ?
    'Zero score · relative error undefined' : (100*se/Math.abs(mean)).toFixed(2)+'% relative standard error';
  el('scores').append(card);
  score.card=card;
}
function update(){
  const k=Number(el('interval').value), rate=el('rate').valueAsNumber;
  for(const {id,mean,se,card} of scores){
    const value=mean*rate, error=k*se*rate;
    const valid=mean!=null && rate>=0 && Number.isFinite(value) && Number.isFinite(error);
    el(id).textContent=valid?fmt(value):'—';
    card.querySelector('.err').textContent=valid && error?'± '+fmt(error):'';
    card.querySelector('.chart').hidden=!valid || !error;
    if(!valid || !error) continue;
    const width=k*40;
    const band=card.querySelector('.band');
    band.style.left=(50-width/2)+'%';
    band.style.width=width+'%';
    for(const [name,sign] of [['low',-1],['high',1]]){
      const bound=card.querySelector('.'+name);
      bound.style.left=(50+sign*width/2)+'%';
      bound.textContent=fmt(value+sign*error);
    }
  }
  function scaled(f){
    if(!(rate>=0) || !Number.isFinite(rate*f))return '—';
    return fmt(d.mean*rate*f)+(d.se?' ± '+fmt(k*d.se*rate*f):'');
  }
  el('hour').textContent=scaled(3600);
  el('density').textContent=d.area?scaled(1/d.area):'—';
}
el('interval').onchange=update;
function convert(input, output, factor){
  const value=input.valueAsNumber*factor;
  output.value=value>=0 && Number.isFinite(value) ? Number(value.toPrecision(12)) : '';
  update();
}
const mass=el('mass'), rateInput=el('rate'), yieldPerGram=__YIELD__;
mass.oninput=()=>convert(mass, rateInput, yieldPerGram);
rateInput.oninput=()=>convert(rateInput, mass, 1/yieldPerGram);
rateInput.oninput();
if(d.boxes.Detector){
  const [lo,hi]=d.boxes.Detector;
  const width=hi[1]-lo[1], height=hi[2]-lo[2];
  if(width!==height) el('lengthLabel').textContent='Front face dimensions';
  el('length').textContent=width===height ? fmt(width)+' cm' : fmt(width)+' × '+fmt(height)+' cm';
  el('area').textContent=fmt(d.area)+' cm²';
  el('face').hidden=false;
}else{
  el('geometryNote').textContent='Place the matching summary.h5 beside the statepoint and regenerate to include geometry.';
}
if(d.boxes.Shield){
  const [a,b]=d.boxes.Shield, x=d.boxes.Detector[0][0], s=310/x;
  const labels=['Source','B–poly','Detector'], colors=['#69429b','#087b72','#c44d23'];
  const dims=[a[0],b[0]-a[0],x-b[0]];
  el('layout').innerHTML=`<svg viewBox="0 0 400 174" role="img" aria-label="Axial layout in centimeters">
  <path d="M45 74H355" stroke="#90a8aa" stroke-dasharray="4 4"/>
  <circle cx="45" cy="74" r="7" fill="${colors[0]}"/>
  <rect x="${45+a[0]*s}" y="33" width="${dims[1]*s}" height="82" fill="${colors[1]}"/>
  <path d="M355 54V94" stroke="${colors[2]}" stroke-width="5"/>
  ${labels.map((label,i)=>`<text x="${[45,200,355][i]}" y="19" font-size="14" text-anchor="middle" fill="${colors[i]}">${label}</text>
  <text x="${[62,200,338][i]}" y="150" font-size="13" text-anchor="middle" fill="#29454c">${['R<tspan baseline-shift="sub" font-size="10">1</tspan>','D','R<tspan baseline-shift="sub" font-size="10">2</tspan>'][i]} · ${fmt(dims[i])} cm</text>`).join('')}
  </svg>`;
  el('geometryNote').textContent='Axial schematic from summary.h5';
}
</script></html>"""


def write_report(statepoint, source_rate=DEFAULT_SOURCE_RATE, output=None):
    """Write the interactive report and return the results used to render it."""
    output = output or statepoint.with_suffix(".html")
    if output.suffix.lower() != ".html":
        raise ValueError("Output must end in .html")
    if not math.isfinite(source_rate) or source_rate < 0:
        raise ValueError("Specify a finite nonnegative rate.")
    data = read_results(statepoint)
    payload = json.dumps(data, allow_nan=False).replace("<", r"\u003c")
    page = PAGE.replace('__RATE__', str(source_rate)).replace('__YIELD__', str(PU240_N_PER_S_PER_G))
    output.write_text(page.replace("__DATA__", payload), encoding="utf-8")
    print(f"Assumed Pu-240 spontaneous fission yield: {PU240_N_PER_S_PER_G} n/s per g of Pu-240")
    print(f"HTML report: {output.resolve()}")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("statepoint", type=Path)
    parser.add_argument("-o", "--output", type=Path, help="Output .html file")
    parser.add_argument("--source-rate", type=float, default=DEFAULT_SOURCE_RATE,
                        help=f"Neutrons/s (default %(default)s for {DEFAULT_PU240_MASS_G} g Pu-240)")
    args = parser.parse_args()
    try:
        write_report(args.statepoint, args.source_rate, args.output)
    except (OSError, ValueError, LookupError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
