"use strict";
const el = id => document.getElementById(id);
const {cases, headers, version} = JSON.parse(el("data").textContent);
const types = {
  taxonomy: ["Mock taxonomy", "Confusion matrix", "macro_f1", "Rows are reference labels. Columns are predictions. Darker squares mean more reads.",
    "Macro F1 weights every observed label equally, including ? for unassigned reads. Abundance TV measures the share of mass assigned differently."],
  peaks: ["Genomic peaks", "Interval matches", "f1", "Grey bars are reference intervals. Colour shows matched calls. Outlined calls are unmatched. Each contig has its own scale.",
    "One-to-one matches require the selected fraction of both intervals to overlap on the same contig. Coordinates are zero-based and half-open."],
  expression: ["Expression", "Estimated vs. reference", "mae", "Reference on the horizontal axis, estimate on the vertical. The diagonal is exact agreement. Both axes use log₂(1 + value).",
    "MAE measures absolute error in the original units. RMSE gives more weight to large errors. Bias is the mean signed residual."],
  mixture: ["Cell mixtures", "Composition by sample", "mean_tv", "Each sample shows reference above estimate. Segments follow the same component order in both methods.",
    "Total variation (TV) is half the sum of absolute fraction errors per sample. Each sample counts equally in mean TV."],
};
const fields = ["reference","A","B"];
const labels = ["Reference","Baseline A","Candidate B"];
const names = {macro_f1:"Macro F1", f1:"F1", mean_tv:"Mean TV", worst_tv:"Worst TV", mae:"MAE",
  rmse:"RMSE", log2_mae:"Log₂ MAE", max_error:"Max error", abundance_tv:"Abundance TV"};
const nameOf = k => names[k] || k[0].toUpperCase()+k.slice(1);
const sum = a => a.reduce((n,x)=>n+x,0);
const avg = a => sum(a)/a.length;
const fmt = x => Number.isInteger(x) && Math.abs(x)<1e6 ? String(x) :
  Math.abs(x)<0.0001 || Math.abs(x)>=1e6 ? x.toExponential(3) : String(+x.toFixed(5));
let current, values, report, custom=false;
const text = (id, value) => {el(id).textContent = value;};
function node(tag, value) {
  const n=document.createElement(tag);
  if (value!==undefined) n.textContent=value;
  return n;
}
function save(name, data, type) {
  const link=node("a");
  link.download=name;
  link.href=URL.createObjectURL(new Blob([data],{type}));
  link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),1000);
}
function tsv(rows) {
  return [headers[current.family],...rows].map(r=>r.join("\t")).join("\n")+"\n";
}
function parse(raw, type, isCall) {
  const lines=raw.replace(/^\uFEFF/,"").replace(/\r\n?/g,"\n").replace(/\n$/,"").split("\n");
  const header=headers[type];
  if (lines.shift()!==header.join("\t")) throw Error("Expected TSV header: "+header.join(", "));
  if (!lines.length && !(type==="peaks" && isCall)) throw Error("Empty table");
  if (lines.length>(type==="peaks"?500:100000)) throw Error("Too many rows");
  const keys=new Set(), totals=new Map();
  const rows=lines.map((line,i)=>{
    const r=line.split("\t"), fail=msg=>{throw Error("Line "+(i+2)+": "+msg);};
    if (r.length!==header.length || r.some(v=>!v || v.trim()!==v)) fail("Missing, padded or extra fields");
    if (type==="peaks") {
      if (!r.slice(1).every(v=>/^\d{1,12}$/.test(v)) || +r[1]>=+r[2]) fail("Invalid start or end");
      r[1]=+r[1]; r[2]=+r[2];
    } else if (type!=="taxonomy") {
      const v=r.at(-1);
      if (!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(v) || +v<0 || +v>1e100) fail("Invalid value");
      r[r.length-1]=+v;
      if (type==="mixture") {
        if (+v>1) fail("Fraction exceeds 1");
        totals.set(r[0],(totals.get(r[0])||0)+Number(v));
      }
    }
    const key=JSON.stringify(type==="peaks"?r:r.slice(0,-1));
    if (keys.has(key)) fail("Duplicate key");
    keys.add(key);
    return r;
  });
  for (const t of totals.values()) if(Math.abs(t-1)>1e-8) throw Error("Fractions must sum to one per sample");
  return rows.sort((a,b)=>{
    for(let i=0;i<a.length;i++) if(a[i]!==b[i]) return a[i]<b[i]?-1:1;
    return 0;
  });
}
function peaks(ref, pred, cutoff) {
  const adj=ref.map(([chr,s,e])=>pred.map(([c,x,y],j)=>
    [chr===c?(Math.min(e,y)-Math.max(s,x))/Math.max(e-s,y-x):0,j])
    .filter(([v])=>v>=cutoff).sort((a,b)=>b[0]-a[0]).map(([,j])=>j));
  const owner=new Map(), match=new Map();
  for (let root=0;root<ref.length;root++) {
    const queue=[root], prev=new Map();
    search: for(const i of queue) for(let j of adj[i]) {
      if(prev.has(j)) continue;
      prev.set(j,i);
      if(owner.has(j)) {queue.push(owner.get(j)); continue;}
      while(j!==undefined) {
        const k=prev.get(j), old=match.get(k);
        match.set(k,j); owner.set(j,k); j=old;
      }
      break search;
    }
  }
  const n=match.size;
  const misses=ref.filter((_,i)=>!match.has(i)).map(r=>["missed",...r]);
  const extra=pred.filter((_,i)=>!owner.has(i)).map(r=>["extra",...r]);
  return {metrics:{f1:2*n/(ref.length+pred.length),precision:pred.length?n/pred.length:0,
    recall:n/ref.length,matched:n,missed:misses.length,extra:extra.length},errors:[...misses,...extra],
    pairs:[...match].sort((a,b)=>a[0]-b[0]).map(([i,j])=>[ref[i],pred[j]])};
}
function score(type, ref, pred, cutoff) {
  if(type==="peaks") return peaks(ref,pred,cutoff);
  if(ref.length!==pred.length || ref.some((r,i)=>r.slice(0,-1).some((k,j)=>k!==pred[i][j])))
    throw Error("Prediction keys must match the reference exactly");
  const errors=[];
  if(type==="taxonomy") {
    const classes=new Map();
    function get(k) {
      if(!classes.has(k)) classes.set(k,{label:k,expected:0,called:0,correct:0});
      return classes.get(k);
    }
    ref.forEach(([id,x],i)=>{
      const y=pred[i][1];
      get(x).expected++; get(y).called++;
      if(x===y) get(x).correct++; else errors.push([id,x,y]);
    });
    const rows=[...classes.values()];
    return {metrics:{macro_f1:avg(rows.map(r=>2*r.correct/(r.expected+r.called))),
      accuracy:(ref.length-errors.length)/ref.length,
      abundance_tv:sum(rows.map(r=>Math.abs(r.expected-r.called)))/(2*ref.length),
      unassigned:(classes.get("?")?.called||0)/ref.length},errors,classes:rows};
  }
  const d=ref.map((r,i)=>pred[i].at(-1)-r.at(-1));
  d.forEach((v,i)=>{if(v!==0) errors.push([...ref[i],pred[i].at(-1),v]);});
  errors.sort((a,b)=>Math.abs(b.at(-1))-Math.abs(a.at(-1)));
  const metrics={mae:avg(d.map(Math.abs)),rmse:Math.sqrt(avg(d.map(x=>x*x))),
    max_error:d.reduce((n,v)=>Math.max(n,Math.abs(v)),0)};
  if(type==="expression"){
    metrics.bias=avg(d);
    metrics.log2_mae=avg(ref.map((r,i)=>Math.abs(Math.log2(r[1]+1)-Math.log2(pred[i][1]+1))));
  } else {
    const groups=new Map();
    ref.forEach(([s],i)=>groups.set(s,(groups.get(s)||0)+Math.abs(d[i])/2));
    metrics.mean_tv=avg([...groups.values()]);
    metrics.worst_tv=[...groups.values()].reduce((a,b)=>Math.max(a,b));
  }
  return {metrics,errors};
}
function compareTables(type, data, cutoff) {
  const [reference,a,b]=data, primary=types[type][2];
  const A=score(type,reference,a,cutoff), B=score(type,reference,b,cutoff);
  const higher=type==="taxonomy" || type==="peaks";
  return {version, family:type, source:custom?"local tables":current.id, primary,
    cutoff:type==="peaks"?cutoff:null, direction:higher?"higher":"lower",
    improvement:(B.metrics[primary]-A.metrics[primary])*(higher?1:-1),A,B};
}
function plot(key) {
  const type=current.family, [ref,a,b]=values, pred=key==="A"?a:b;
  const svg=document.createElementNS("http://www.w3.org/2000/svg","svg");
  function shape(tag,attrs,value) {
    const n=document.createElementNS(svg.namespaceURI,tag);
    for(const [k,v] of Object.entries(attrs)) n.setAttribute(k,v);
    if(value!==undefined) n.textContent=value;
    svg.append(n);
    return n;
  }
  const label=(x,y,s,anchor="middle",cls="")=>shape("text",{x,y,"text-anchor":anchor,class:cls},s);
  const bar=(x,y,w,h,fill,extra={})=>shape("rect",{x,y,width:w,height:h,fill,rx:2,...extra});
  const tint="var(--tone)", muted="#dce5df";
  svg.setAttribute("viewBox","0 0 336 220");
  svg.setAttribute("role","img");
  svg.setAttribute("aria-label",key+" · "+types[type][1]);
  let note="";
  if(type==="taxonomy") {
    const all=[...new Set(values.flatMap(rows=>rows.map(r=>r[1])))].sort();
    const keys=all.slice(0,7), n=keys.length, w=189/n;
    const counts=keys.map(()=>Array(n).fill(0));
    ref.forEach((r,i)=>{
      const x=keys.indexOf(r[1]),y=keys.indexOf(pred[i][1]);
      if(x>=0 && y>=0) counts[x][y]++;
    });
    const max=Math.max(1,...counts.flat());
    keys.forEach((k,i)=>{
      const name=k.length>4?k.slice(0,3)+"…":k;
      label(84+(i+.5)*w,15,name);
      label(75,28+(i+.5)*w,name,"end");
      counts[i].forEach((v,j)=>{
        const x=84+w*j,y=24+w*i,d=Math.sqrt(v/max);
        bar(x,y,w-3,w-3,v?tint:"#eff3ef",{opacity:v?d:1});
        if(w>36 || v<100) label(x+w/2-1,y+w/2+3,String(v),"middle",d>.64?"inverse":"");
      });
    });
    if(all.length>7) note="Chart limited to the first seven labels.";
  } else if(type==="peaks") {
    const all=values.flat(), names=[...new Set(all.map(r=>r[0]))].sort();
    const matched=new Set(report[key].pairs.map(p=>p[1]));
    const tracks=names.slice(0,4);
    tracks.forEach((chr,i)=>{
      const rows=all.filter(r=>r[0]===chr), max=Math.max(...rows.map(r=>r[2]));
      const y=9+i*210/tracks.length;
      label(4,y+9,chr.slice(0,18),"start");
      label(330,y+9,"0 – "+max,"end");
      [ref,pred].forEach((items,j)=>{
        const top=y+15+j*13;
        bar(4,top+4,326,1,muted);
        items.filter(r=>r[0]===chr).forEach(r=>{
          const extra=j&&!matched.has(r);
          bar(4+326*r[1]/max,top,Math.max(1,326*(r[2]-r[1])/max),10,
            extra?"white":j?tint:"#9db3aa",extra?{stroke:tint,"stroke-dasharray":"3 2"}:{});
        });
      });
    });
    if(names.length>4) note="Chart limited to four contigs.";
  } else if(type==="expression") {
    const top=Math.max(1,...values.map(rows=>rows.reduce((m,r)=>Math.max(r[1],m),0)));
    const scale=x=>Math.log2(1+x)/Math.log2(1+top);
    for(let i=0;i<5;i++){
      bar(53,192-i*44,258,1,muted);bar(53+i*64.5,16,1,176,muted);
    }
    shape("line",{x1:53,y1:192,x2:311,y2:16,stroke:"#759e90","stroke-dasharray":"5 4"});
    ref.slice(0,1000).forEach(([id,x],i)=>{
      const point=shape("circle",{cx:53+258*scale(x),cy:192-176*scale(pred[i][1]),r:5,fill:tint,opacity:.78});
      const title=document.createElementNS(svg.namespaceURI,"title");
      title.textContent=id+" · "+x+" → "+pred[i][1];point.append(title);
    });
    label(50,210,"0");label(312,210,fmt(top),"end");label(49,21,fmt(top),"end");
    if(ref.length>1000) note="Showing the first 1,000 features.";
  } else {
    const samples=[...new Set(ref.map(r=>r[0]))], keys=[...new Set(ref.map(r=>r[1]))].sort();
    const rank=new Map(keys.map((k,i)=>[k,i/keys.length]));
    samples.slice(0,5).forEach((s,i)=>{
      const y=6+i*209/Math.min(samples.length,5);
      label(0,y+18,s.slice(0,9),"start");
      [ref,pred].forEach((rows,j)=>{
        let start=82;
        rows.filter(r=>r[0]===s && r[2]>0).forEach(([,k,v])=>{
          const w=v*247;
          const part=bar(start,y+17*j,w,15,tint,{opacity:.22+.78*(1-rank.get(k))});
          const title=document.createElementNS(svg.namespaceURI,"title");title.textContent=k+" · "+fmt(v);part.append(title);
          if(w>32) label(start+w/2,y+12+17*j,k.slice(0,4),"middle",rank.get(k)<.5?"inverse":"");
          start+=w;
        });
      });
    });
    if(samples.length>5) note="Showing the first five samples.";
  }
  el("plot"+key).replaceChildren(svg);
  return note;
}
function grid(id,columns,rows) {
  const table=node("table");
  [columns,...rows].forEach((r,i)=>{
    const row=node("tr");
    for(const v of r) row.append(node(i?"td":"th",typeof v==="number"?fmt(v):v));
    table.append(row);
  });
  el(id).replaceChildren(table);
}
function render() {
  const type=current.family;
  const [family,heading,metric,caption,explain]=types[type];
  report=compareTables(type,values,+el("threshold").value/100);
  text("family",family+" / "+(custom?"Custom comparison":current.id));
  text("title",custom?"Your comparison":current.title);
  text("question",custom?"Compare baseline A and candidate B against your reference.":current.question);
  text("source",custom?"Local tables":"Synthetic data");
  text("chartTitle",heading);
  text("percent",el("threshold").value+"%");
  el("cutoffs").hidden=type!=="peaks";
  let note="";
  for(const k of ["A","B"]) {
    text("metric"+k,k+" · "+nameOf(metric));
    text("value"+k,fmt(report[k].metrics[metric]));
    note=plot(k);
  }
  text("caption",caption+" "+note);
  text("explain",explain);
  const d=report.improvement;
  text("verdict",(Math.abs(d)<1e-12?"Tie within rounding tolerance":(d>0?"B":"A")+" leads by "+fmt(Math.abs(d)))+
    " on "+nameOf(metric)+" · "+report.direction+" is better");
  grid("metrics",["Metric","A","B","B − A"],metricRows());
  const errors=["A","B"].flatMap(k=>report[k].errors.map(row=>[k,...row]));
  text("errorTitle","Inspect differences ("+errors.length+")");
  text("errorNote",errors.length>150?"Showing the first 150 differences. Download the report for all rows.":errors.length?"One row per discrepancy.":"No discrepancies.");
  const cols={taxonomy:["Read","Reference","Call"],peaks:["Error","Contig","Start","End"],
    expression:["Feature","Reference","Estimate","Residual"],mixture:["Sample","Component","Reference","Estimate","Residual"]};
  grid("errors",["Method",...cols[type]],errors.slice(0,150));
  text("format","Paste or load tab-separated tables with the header shown. "+(type==="peaks"?
    "Up to 500 intervals per table. Header-only predictions are allowed.":"Use the same keys in all tables. Up to 100,000 rows each.")+
    (type==="mixture"?" Each sample must sum to 1.":"")+" Only applied edits affect the report.");
}
function metricRows() {
  return Object.entries(report.A.metrics).map(([k,v])=>[nameOf(k),v,report.B.metrics[k],report.B.metrics[k]-v]);
}
function editing(open) {
  el("editor").hidden=!open;
  el("edit").setAttribute("aria-expanded",String(open));
  text("error","");
  if(open) fields.forEach((k,i)=>{el("raw"+i).value=tsv(values[i]);el("file"+i).value="";});
}
function select(id) {
  current=cases.find(c=>c.id===id)||cases[0];
  values=fields.map((k,i)=>parse(tsv(current[k]),current.family,i>0));
  custom=false;editing(false);
  el("picker").value=current.id;
  const overlap=Number(new URLSearchParams(location.search).get("overlap"));
  el("threshold").value=current.id==="peak-shift" && Number.isInteger(overlap) && overlap>0 && overlap<=100?overlap:50;
  for(const btn of document.querySelectorAll("aside button")) btn.setAttribute("aria-current",String(btn.dataset.id===current.id));
  render();
}
function choose(id) {
  location.hash=id;
  select(id);
}
text("count",cases.length+" cases");
for(const [key,[name]] of Object.entries(types)){
  const group=node("optgroup");group.label=name;
  const title=node("h3",name);title.className="kicker";el("library").append(title);
  cases.filter(c=>c.family===key).forEach((c,i)=>{
    const btn=node("button"),num=node("span",String(i+1).padStart(2,"0"));
    num.className="index";btn.append(num,c.title);btn.dataset.id=c.id;
    btn.onclick=()=>choose(c.id);el("library").append(btn);
    const opt=node("option",c.title);opt.value=c.id;group.append(opt);
  });
  el("picker").append(group);
}
fields.forEach((key,i)=>{
  const block=node("div"), label=node("label",labels[i]), area=node("textarea"), file=node("input");
  area.id="raw"+i;area.rows=7;area.spellcheck=false;label.htmlFor=area.id;
  file.id="file"+i;file.type="file";file.accept=".tsv,.txt";file.setAttribute("aria-label","Load "+labels[i]);
  file.onchange=async()=>{
    const picked=file.files[0];if(!picked)return;
    try {
      if(picked.size>8000000) throw Error("File exceeds 8 MB");
      const contents=await picked.text();
      if(file.files[0]===picked) area.value=contents;
    } catch(err){text("error",err.message);}
  };
  block.append(label,area,file);el("inputs").append(block);
  const btn=node("button",labels[i]+" ↓");
  btn.onclick=()=>save(key+".tsv",tsv(values[i]),"text/tab-separated-values");
  el("tables").append(btn);
});
el("picker").onchange=e=>choose(e.target.value);
el("reset").onclick=()=>select(current.id);
el("threshold").oninput=render;
el("edit").onclick=()=>editing(el("editor").hidden);
el("cancel").onclick=()=>editing(false);
el("apply").onclick=()=>{
  try {
    const next=fields.map((k,i)=>{
      try{return parse(el("raw"+i).value,current.family,i>0);}
      catch(err){throw Error(labels[i]+" · "+err.message);}
    });
    compareTables(current.family,next,+el("threshold").value/100);
    values=next;custom=true;render();editing(false);
  } catch(err){text("error",err.message);}
};
el("download").onclick=()=>save("comparison.json",JSON.stringify(report,null,2)+"\n","application/json");
el("csv").onclick=()=>save("metrics.csv",["metric,A,B,B_minus_A",...metricRows().map(r=>r.join(","))].join("\n")+"\n","text/csv");
window.onhashchange=()=>{if(location.hash.slice(1)!==current.id) select(location.hash.slice(1));};
select(location.hash.slice(1));
