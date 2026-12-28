"use strict";
// Shared by the UTE folder and MRD volume forms. Bin labels follow sorted TE.
function temporalControls(el,joint,n){
  const mode=el("basis").value, rank=el("basis-rank"), bins=el("bins");
  el("basis").disabled=el("basis").parentElement.hidden=!joint;
  rank.disabled=rank.parentElement.hidden=!joint || mode!=="poly";
  bins.disabled=bins.parentElement.hidden=!joint || mode!=="bins";
  el("beta").min=mode==="full"?"0.00000001":"0";
  rank.max=String(Math.max(1,n-1));
  const ids=bins.value.split(",").map(s=>Number(s.trim()));
  const error=!joint ? "" : mode==="poly" && !(Number.isInteger(+rank.value) && +rank.value>=1 && +rank.value<n) ?
    "Choose a rank from 1 to one less than the echo count." :
    mode==="bins" && (ids.length!==n || ids[0]!==1 || ids.at(-1)>=n || ids.some((v,i)=>!Number.isInteger(v) || (i && ![0,1].includes(v-ids[i-1])))) ?
    "Enter one bin per echo, starting at 1. Repeat or advance by one and group at least two echoes." : "";
  el("basis-note").textContent=!joint?"":error || ({
    full:"Each echo has its own image. Positive coupling links adjacent echo times.",
    poly:"Rank 1 forces a constant complex signal. Rank 2 allows linear changes. Higher ranks retain more variation.",
    bins:"Echoes in one bin share the same complex image. Only group echoes whose signals should match."
  })[mode];
  return {error,model:mode==="poly"?"poly-"+Number(rank.value):mode==="bins"?"bins-"+ids.join("."):"full"};
}
const volumeSense=(()=>{
  const el=k=>document.getElementById("v8-"+k);
  const value=k=>el(k).value;
  let current,id;
  const panel=el("panel");
  function configure(){
    const series=value("mode")!=="single",joint=value("mode")==="joint";
    const opt=current.sense.opt;
    el("pair").disabled=el("pair").hidden=!series;
    el("method").disabled=series;
    el("white").disabled=series || !opt.noise;
    el("correct").disabled=series || !(opt.dwell>0 && opt.dwell<=1000);
    if(series){
      el("method").value="cg";
      el("white").checked=el("correct").checked=false;
    }
    temporalControls(el,joint,[...el("times").querySelectorAll("input")].filter(t=>t.value).length);
    el("beta").parentElement.hidden=el("beta").disabled=!joint;
    el("help").textContent=joint?"Adjacent complex echoes are penalized for differences, more strongly at short TE gaps. Higher coupling can bias decay. Compare with independent mode.":"Each echo has its own solve. No temporal penalty is applied.";
    const o=current.sense.opt,tv=value("method")==="tv",rss=value("method")==="rss",csv=value("source")==="csv";
    el("memory").textContent="Estimated working buffers "+Math.ceil((o.fixed+o.percoil*Number(value("rank")))/1048576)+" MiB. "+
      (o.limit<o.nc?"This volume requires compression. Choose 2 to "+o.limit+" channels to stay within the 5 GiB planning budget.":"Keep all channels to skip compression.");
    const stream=o.stream && Number(value("rank"))===o.nc && !rss && !series && !el("white").checked && !el("correct").checked;
    const rank=el("rank");
    rank.setCustomValidity(!stream && Number(value("rank"))>o.limit?"Choose a compressed rank or disable unsupported options.":"");
    if(o.stream){
      el("memory").textContent=stream ? "All "+o.nc+" receivers · one coil at a time · no compression. Maps stay in host memory. Estimated working buffers "+Math.ceil((o.fixed+2*o.percoil)/1048576)+" MiB." :
        "Choose 2 to "+o.limit+" compressed channels, or "+o.nc+" for full Cartesian CG-SENSE or CS-TV without B0 or whitening in single volume mode.";
    }
    if(series){
      const rows=[...el("times").querySelectorAll("input")].filter(t=>t.value);
      rows.sort((a,b)=>a.valueAsNumber-b.valueAsNumber);
      const invalid=rows.length<2 || rows.length>8 || !rows.some(t=>t.required) ||
        rows.some((t,i)=>!t.validity.valid || (i>0 && t.valueAsNumber-rows[i-1].valueAsNumber<1e-6));
      el("order").textContent=invalid ? "Enter 2–8 distinct TE values, including the reference. Use the measured echo time for each contrast." :
        "Reconstruction order · "+rows.map(t=>"Contrast "+t.dataset.contrast+" ("+t.valueAsNumber+" ms)").join(" → ");
      const extra=rows.reduce((n,t)=>n+Number(t.dataset.bytes)+o.nx*o.ny*o.nz*(128+40*o.nc),0);
      el("memory").textContent="Estimated series buffers "+Math.ceil((extra+o.fixed+o.percoil*Number(value("rank")))/1048576)+" MiB / 5120 MiB";
    }
    el("tv").hidden=!tv;
    el("solver").hidden=rss;
    el("nufft").hidden=o.cart;
    el("diters").disabled=o.cart || value("density")==="geometry";
    for(const group of ["tv","solver","nufft"]) {
      for(const input of el(group).querySelectorAll("input,select")) input.disabled=el(group).hidden || (input.id==="v8-diters" && value("density")==="geometry");
    }
    el("it").min=tv?2:1;
    el("it").max=tv?20:50;
    el("weight").min=tv?1e-12:0;
    el("field").hidden=el("field").disabled=!el("correct").checked;
    el("accuracy").disabled=!csv;
    el("csv").required=csv;
    el("csv").parentElement.hidden=!csv;
    for(const name of ["offset","rate"]) el(name).disabled=el(name).parentElement.hidden=csv;
    el("header").textContent=csv?"Header "+[o.nx,o.ny,o.nz,"XYZ",value("unit"),"1/s"].join(",")+
      ". Rows x,y,z,frequency,rate. Zero-based indices, X varies fastest. Max 7 MiB.":"";
  }
  function update(data){
    const c=data.sense,o=c.opt;
    current=data;
    el("open").hidden=o?.block!=="volume";
    const budget=o?.block==="volumeBudget";
    el("notice").hidden=!budget && el("open").hidden;
    if(el("open").hidden){
      id=null;panel.close();
      if(budget) el("notice").textContent="Advanced reconstruction exceeds the 3D coil memory budget. The direct result remains available.";
      return;
    }
    if(id!==data.demo.id){
      id=data.demo.id;
      el("form").reset();
      el("series").hidden=o.contrasts.length<2;
      el("times").replaceChildren(...o.contrasts.map(c=>{
        const label=document.createElement("label"),input=document.createElement("input");
        label.textContent="Contrast "+c.contrast+(c.reference?" (reference)":"")+" · TE (ms)";
        Object.assign(input,{type:"number",min:"0.000001",max:"10000",step:"any",required:c.reference});
        input.dataset.group=c.i;
        input.dataset.contrast=c.contrast;
        input.dataset.bytes=c.bytes;
        label.append(input);
        return label;
      }));
      el("rank").max=o.stream?o.nc:o.limit;
      el("rank").value=o.stream || o.limit===o.nc?o.nc:"";
      el("grid").textContent=[o.nx,o.ny,o.nz].join(" × ")+" / "+o.nc+" channels / "+(o.cart?"Cartesian FFT":"3D NUFFT")+(data.demo.file.example?" / Practice preview":" / Uses local output settings");
      el("density").options[0].disabled=!o.radial;
      el("density").value=o.radial?"geometry":"iterative";
      el("white").disabled=!o.noise;
      el("noise").textContent=o.noise?"Noise must match the measurement, channel mask and dwell. Maps are estimated after whitening and optional compression.":"Prewhitening needs matching noise profiles in the selected MRD.";
      el("correct").disabled=!(o.dwell>0 && o.dwell<=1000);
      el("timing").textContent=el("correct").disabled?"B0 requires verified uniform ADC timing without ambiguous readout placement.":"ADC dwell "+o.dwell+" µs / "+o.samples+" samples per readout";
      el("echo").value="";
      el("echo").max=o.samples-1;
      configure();
    }
    const running=c.state==="running",r=c.summary;
    el("controls").disabled=el("run").disabled=running || !data.control;
    el("stop").hidden=!running || !data.control;
    el("view").hidden=!r;
    el("history").hidden=!r?.stats.residuals;
    let status=running?"Reconstructing volume · iteration "+c.step:c.state==="failed"?
      (c.settings?.echoes?"Series reconstruction failed. Check coil masks, measurement identity, spatial pose and available memory.":"Reconstruction failed. Check memory, noise covariance and the selected encoding. No correction was dropped."):"";
    if(r){
      const a=r.stats,x=c.settings;
      status={cg:"CG-SENSE",tv:"CS-TV",rss:"Calibrated RSS"}[x.method]+" / "+r.device+" / "+x.rank+" channels / "+
        (100*a.energy).toFixed(2)+"% retained energy / B0 "+a.encoding+" / "+a.steps+" steps / "+a.stop+
        (a.effective==null?"":" / Effective weight "+a.effective.toPrecision(5));
      if(a.route) status+=" / "+a.route;
      if(x.field && r.device==="CPU fallback") status+=" / CUDA could not complete this volume. The CPU repeated the reconstruction with field correction.";
      if(a.te) status+=(a.beta || (a.model && a.model!=="full")?" / Joint "+(a.model||"full")+" / β "+a.beta:" / Independent")+" / TE (ms) "+a.te.join(", ")+" / Shared display scale";
      if(a.finals) status+=" / Relative residuals "+a.finals.map(r=>r.toExponential(2)).join(", ");
      if(x.rank<o.nc) status+=" / Compression discarded "+(100*(1-a.energy)).toFixed(2)+"% of calibration energy. Compare with the original RSS before using this result.";
      if(a.residuals) el("steps").textContent=(a.dual?"Step   Primal   Dual":"Step   Relative normal residual")+"\n"+
        a.residuals.map((v,i)=>[i+(a.dual?1:0),v.toExponential(4),a.dual?.[i].toExponential(4)].join("   ")).join("\n");
    }
    el("notice").textContent=status;
    if(c.invalid) el("status").textContent="Check map shape, order, units, phase range and solver controls.";
    else if(el("status").dataset.rev!==String(c.revision) || running || el("status").dataset.running==="true"){
      el("status").textContent=status;
      el("status").dataset.rev=c.revision;
      el("status").dataset.running=String(running);
    }
  }
  el("open").onclick=()=>panel.showModal();
  el("controls").oninput=e=>{
    if(e.target!==el("match")) el("match").checked=false;
    if(e.target!==el("confirm")) el("confirm").checked=false;
    configure();
  };
  el("view").onclick=()=>{panel.close();document.getElementById("mpr-open").click();};
  el("stop").onclick=()=>send(["cgclear",id,current.sense.revision].join(":"));
  el("form").onsubmit=async e=>{
    e.preventDefault();
    let series="";
    if(value("mode")!=="single"){
      const rows=[...el("times").querySelectorAll("input")].filter(t=>t.value);
      const times=rows.map(t=>Number(t.value)).sort((a,b)=>a-b);
      if(rows.length<2 || rows.length>8 || times.some((t,i)=>i && t-times[i-1]<1e-6)){
        el("status").textContent="Enter 2–8 distinct echo times, including the reference.";return;
      }
      const o=current.sense.opt;
      if(rows.reduce((n,t)=>n+Number(t.dataset.bytes)+o.nx*o.ny*o.nz*(128+40*o.nc),o.fixed+o.percoil*Number(value("rank")))>5*1024**3){
        el("status").textContent="Series exceeds the memory budget. Select fewer echoes or retain fewer channels.";return;
      }
      const joint=value("mode")==="joint", basis=temporalControls(el,joint,rows.length);
      if(basis.error){el("status").textContent=basis.error;return;}
      series="~confirmed,"+(joint?value("beta")+"/"+basis.model:"0")+","+rows.map(t=>t.dataset.group+"="+t.value).join(",");
    }
    const run=id,rev=current.sense.revision;
    const args=["method","rank","passes","cutoff","white","it","weight","cg","inner","density","diters","kernel"]
      .map(k=>k==="white"?Number(el(k).checked):el(k).disabled && el(k).type==="number"?el(k).defaultValue:value(k));
    const controls=["tol","rho","innerTol","absTol"].map(k=>el(k).disabled?el(k).defaultValue:value(k));
    if(el("correct").checked){
      const csv=value("source")==="csv",file=el("csv").files[0];
      if(csv && (!file || file.size>7*1024*1024)){
        el("status").textContent="Choose a registered CSV map up to 7 MiB.";return;
      }
      controls.push(value("source"),value("unit"),value("sign"),value("echo"),"registered",value("factor"),
        csv?await file.text():value("offset")+","+value("rate"));
    }
    if(id===run && current.sense.revision===rev && (!el("correct").checked || el("confirm").checked))
      send("model:vol:"+run+":"+rev+"|"+args.join(",")+";"+value("os")+","+value("accuracy")+";"+controls.join("|")+series);
  };
  return {update};
})();

const sense = (() => {
  const el=id=>document.getElementById("cg-"+id);
  const panel=el("panel"), limit=el("limit"), weight=el("l2"), map=el("map"), mode=el("mode");
  const names={espirit:"ESPIRiT calibration",smooth:"Estimate from coil images",estimated:"Practice estimate",reference:"Known practice maps",imported:"Validated practice maps"};
  const notes={
    espirit:"Use the maps and matching output signals from the latest calibration.",
    smooth:"Four smoothing passes and RSS normalization estimate the maps. These include object phase and can inherit artifacts. Check the result against RSS.",
    estimated:"Use the smoothed maps from coil practice.",
    reference:"Use the known receive profiles of the simulated array.",
    imported:"Use the maps checked against this practice array."
  };
  const cg=el("cgsteps"), inner=el("tvsteps");
  let data, tv=false, direct=false, previous=null;
  const field=fieldControls(el,check);
  const pnp=()=>tv && el("pair").value==="pnp";
  const wave=()=>tv && el("pair").value==="wavelet";
  const name=()=>direct ? "Corrected RSS" : pnp() ? "PnP" : wave() ? "CS-Wavelet" : tv ? "CS-TV" : "CG-SENSE";
  function describePlan(o,busy){
    for(const k of ["pair","weighting","normalization"]) el(k).disabled=busy || !data.control;
    const even=[o.nx,o.ny].every(n=>n>=8 && n%2===0);
    el("pair").options[2].disabled=!even;
    const uniform=el("weighting").value==="uniform";
    const absolute=el("normalization").value==="absolute";
    const engine=data.engine;
    const planned=engine?.presets.includes("multiCoil");
    el("plan-info").textContent=[
      planned?"multiCoil / MultiCoilReconstruction":"MRIReco operator route",
      o.nx+" x "+o.ny+" / ComplexF32", names[map.value]||"Select maps",
      tv?"ADMM":"CGNR",pnp()?"PnPRegularization / neighbor v1":wave()?"L1Regularization / db2 wavelet":tv?"TVRegularization / image":"L2Regularization / image",
      absolute?"NoNormalization":"MeasurementBasedNormalization",
      uniform?"Uniform 1/sqrt("+o.nx*o.ny+")":"Density weighting",
      limit.value+" iterations","weight "+weight.value,"relative tolerance "+el("tol").value,
      el("source").value==="off"?"B0 off":"Field "+el("source").value
    ].join(" / ");
    el("plan-note").textContent=[
      o.source==="cartesian"?"Both weightings agree on a full Cartesian grid.":uniform?"Uniform weighting can emphasize dense regions of k-space.":"Density compensation accounts for nonuniform sampling.",
      absolute?"The entered regularization weight is used directly.":"The solver scales the penalty using the measured signal.",
      even?"":"Wavelet L1 requires even sides of at least 8 pixels."
    ].join(" ");
    el("pnp-note").hidden=!pnp();
    el("normalization").disabled=busy || !data.control || pnp();
    el("wave-note").hidden=!wave();
    el("advice").hidden=tv || absolute;
    el("tv-note").hidden=inner.parentElement.hidden=wave() || pnp();
    el("penalty").textContent=pnp()?"Neighbor filter weight":wave()?"Wavelet L1 strength":tv?"TV strength":"L2 weight";
    el("title").textContent=name();
    for(const k of ["run","cancel","close"]) el(k).textContent=k[0].toUpperCase()+k.slice(1)+" "+name();
  }
  function preset() {
    field.preset();
    el("weighting").value="density";
    el("normalization").value="measurement";
    limit.value=tv ? "6" : "10";
    weight.value=tv ? "0.002" : "0.001";
    cg.value="5";
    inner.value="10";
  }
  function restore(x) {
    field.preset(x.controls);
    el("pair").value=x.options?.penalty || (x.tv?"tv":"l2");
    el("weighting").value=x.options?.weighting || "density";
    el("normalization").value=x.options?.normalization || "measurement";
    limit.value=x.iterations;
    weight.value=x.l2;
    map.value=x.method;
    if (x.tv) {cg.value=x.tv.cg;inner.value=x.tv.inner;}
  }
  function configure(useTV,useRSS=false) {
    direct=useRSS;
    el("limits").hidden=el("maps").hidden=direct;
    if (direct) el("field").open=true;
    tv=useTV;
    el("pair").value=tv?"tv":"l2";
    limit.min=tv ? "2" : "1";
    limit.max=tv ? "20" : "50";
    el("outer").textContent=tv ? "ADMM iterations" : "Maximum iterations";
    el("inner").hidden=!tv;
    el("advice").hidden=tv;
    preset();
    const x=data.sense.settings;
    if (!direct && x && !!x.tv===tv && x.method!=="raw") restore(x);
  }
  function reset() {
    panel.close();
    data=null;
    previous=null;
    field.reset(null);
    el("rss").hidden=true;
    el("tv").hidden=el("open").hidden=el("hint").hidden=el("result").hidden=true;
    el("plane").width=1;
    el("history").replaceChildren();
    el("stats").textContent="";
  }
  function check() {
    const c=data.sense;
    describePlan(c.opt,c.state==="running");
    const modelIssue=field.inspect(direct,tv,c.state==="running" || !data.control);
    const issue=modelIssue || (!direct && !map.value ? "Select maps or choose the explicit smoothing estimate." :
      !limit.value || !limit.validity.valid ? "Enter a whole number from "+limit.min+" to "+limit.max+"." :
      tv && (!cg.value || !cg.validity.valid || (!wave() && !pnp() && (!inner.value || !inner.validity.valid))) ? "Use 1–20 CG steps and 1–50 TV steps." :
      pnp() && (el("normalization").value!=="absolute" || weight.valueAsNumber>2*el("rho").valueAsNumber) ? "Use absolute scaling and a weight no greater than twice rho." :
      tv && !(weight.valueAsNumber>0 && weight.valueAsNumber<=1) ? "Choose regularization strength above zero and at most 1." :
      !weight.value || !weight.validity.valid ? "Enter a finite L2 weight from 0 to 1." :
      data.calibration.state==="running" ? "Wait for calibration to finish." : "");
    el("guide").textContent=notes[map.value] || "Calibrate coils first, or use the smoothing estimate.";
    const busy=c.state==="running";
    cg.disabled=inner.disabled=map.disabled=limit.disabled=weight.disabled=el("default").disabled=busy || !data.control;
    el("run").disabled=busy || !data.control || !!issue;
    el("calibrate").hidden=data.calibration.opt?.block!==null;
    el("calibrate").disabled=busy;
    el("check").textContent=issue || "The original RSS stays available. Two free comparison slots are recommended.";
    el("cancel").hidden=!busy || !data.control;
    el("replay").hidden=!c.settings || c.settings.method==="raw" || !!c.settings.tv!==tv || busy || !data.control;
    el("previous").hidden=!tv || !previous || busy || !data.control;
  }
  function preview() {
    if (!panel.open || data?.sense.state!=="ready" || !!data.sense.settings.tv!==tv ||
        (data.sense.settings.method==="raw")!==direct) return;
    el("plane").hidden=true;
    send(["cgview",data.demo.id,data.sense.revision,mode.value].join(":"));
  }
  function draw(t) {
    if (!panel.open || t.mode!==mode.value) return;
    const canvas=el("plane"), {nx,ny}=data.sense.opt;
    canvas.width=nx;
    canvas.height=ny;
    const ctx=canvas.getContext("2d"), frame=ctx.createImageData(nx,ny);
    for (let i=0;i<t.pixels.length;i+=4) {
      const code=parseInt(t.pixels.slice(i,i+4),16);
      if (t.mode==="magnitude") frame.data.fill(code/257,i,i+3);
      else if (code) {
        const v=(code-32768)/32767;
        frame.data[i]=248-Math.abs(v)*(v<0 ? 216 : 48);
        frame.data[i+1]=248-Math.abs(v)*(v<0 ? 165 : 197);
        frame.data[i+2]=248-Math.abs(v)*(v<0 ? 50 : 210);
      }
      frame.data[i+3]=255;
    }
    ctx.putImageData(frame,0,0);
    canvas.hidden=false;
    el("caption").textContent=t.mode==="phase" ? "Blue to red · −π to π radians relative to the chosen maps. Weak signal is masked." :
      "Relative to this result’s peak. Use Compare for a shared window.";
  }
  function update(next) {
    const c=next.sense, o=c.opt;
    if (!o || o.block) {
      if (data) reset();
      el("hint").hidden=!o || o.block==="volume" || o.block==="volumeBudget";
      if (o) el("hint").textContent=o.block==="volume" ? "CG-SENSE and CS-TV require a 2D group." : "This group exceeds the iterative memory limit.";
      return;
    }
    const fresh=data?.demo.id!==next.demo.id;
    const changed=fresh || data.sense.state!==c.state || data.sense.revision!==c.revision;
    const mapsChanged=fresh || data.calibration.state!==next.calibration.state || data.calibration.revision!==next.calibration.revision;
    data=next;
    el("rss").hidden=el("tv").hidden=el("open").hidden=el("hint").hidden=false;
    if (mapsChanged) previous=null;
    if (fresh) {preset();field.reset(o);}
    if (c.invalid) MRIRecoAlert.show("warning","Settings were rejected",{detail:"Check the map grid, units, sample timing and solver limits."});
    if (mapsChanged) {
      map.replaceChildren(...o.choices.map(k=>new Option(names[k],k)));
      if (o.choices[0]==="smooth") {
        map.prepend(new Option("Select a map source",""));
        map.value="";
      }
      el("input").textContent=o.nx+" × "+o.ny+" · "+o.nc+" input channels · "+
        (o.source==="cartesian" ? "Full Cartesian grid" : "Non-Cartesian samples");
    }
    const busy=c.state==="running";
    const rss=c.settings?.method==="raw";
    if (busy && (!!c.settings.tv!==tv || rss!==direct || (c.settings.options?.penalty==="wavelet")!==wave())) configure(!!c.settings.tv,rss);
    check();
    const active=rss ? "Corrected RSS" : c.settings?.options?.penalty==="pnp" ? "PnP" : c.settings?.options?.penalty==="wavelet" ? "CS-Wavelet" : c.settings?.tv ? "CS-TV" : "CG-SENSE";
    const same=active===name();
    el("hint").textContent=busy ? active+" is running." : c.summary ? active+" result available." : "Combine channels with sensitivity maps.";
    el("state").textContent=busy ? (c.step ? (tv ? "ADMM" : "CGNR")+" iteration "+c.step+" of "+c.settings.iterations :
      "Preparing the solver. Julia may take several minutes to compile.") :
      same && c.state==="failed" ? active+" could not finish. Check signal, maps and source files before retrying." :
      same && c.summary ? active+" ready · "+c.summary.device : direct ? "Select a verified field and review the readout timing." : "Choose a map source and run the preset.";
    el("result").hidden=!same || !c.summary;
    el("compare").hidden=!next.board.items.length;
    if (changed) {
      el("plane").width=1;
      if (c.summary) {
        const r=c.summary, s=r.stats;
        mode.value="magnitude";
        mode.parentElement.hidden=rss;
        el("history").parentElement.hidden=rss;
        el("plane").setAttribute("aria-label",active+" result");
        el("residual").textContent=s.dual ? "Primal and dual residuals" : "Normal equation residuals";
        el("history").start=s.dual ? 1 : 0;
        el("stats").textContent=(rss ? "Density-weighted adjoint · "+c.settings.nc+" channels" :
          (s.dual ? "ADMM" : "CGNR")+" · "+names[c.settings.method]+" · "+c.settings.nc+" channels"+
          (c.settings.white ? " · Whitened" : "")+" · "+s.steps+" / "+s.iterations+" iterations · "+s.stop+
          (c.settings.options?.penalty==="pnp" ? " / CG steps "+s.cg+" / Neighbor v1 weight "+s.weight+" / Effective weight " :
          c.settings.options?.penalty==="wavelet" ? " / CG steps "+s.cg+" / db2 L1 "+s.weight+" / Effective L1 " :
          s.dual ? " · CG steps "+s.cg+" · TV steps "+s.inner+" · TV "+s.weight+" · Effective TV " :
          " · Relative residual "+s.residuals.at(-1).toExponential(3)+" · Tolerance "+s.tolerance+
          " · L2 "+s.l2+" · Effective L2 ")+s.effective.toExponential(4))+
          " · Solve "+s.seconds.toFixed(3)+" s · Total "+r.elapsed.toFixed(2)+" s";
        if(!rss && c.settings.options){
          const opt=c.settings.options;
          el("stats").textContent+=" / "+[s.solver,s.regularizer,s.storage,opt.weighting,opt.normalization].join(" / ");
        }
        const f=c.settings.field;
        if (s.route) el("stats").textContent+=" · "+s.route;
        if (f && r.device==="CPU fallback") el("stats").textContent+=s.seriesLimit ?
          " · The spatial field exceeded the CUDA series limit. The CPU used time segmentation with your map." :
          " · CUDA could not complete this run. The CPU repeated the reconstruction with field correction.";
        if (f) el("stats").textContent+=" · "+s.encoding+" · "+f.unit+" × "+(f.sign*f.factor);
        if (s.dual) el("stats").textContent+=" · ρ "+s.rho+" · Relative "+s.tolerance+" · Absolute "+s.absTol+" · Inner CG "+s.innerTol;
        el("stats").textContent+=f ? " · "+f.source+" · "+f.hz.map(v=>v.toPrecision(5)).join(" to ")+" Hz · R₂* "+f.rate.join(" to ")+" /s · Echo sample "+f.echo+" · Dwell "+f.dwell+" µs" : " · B₀ off";
        el("history").replaceChildren(...(s.residuals||[]).map((v,i)=>{
          const row=document.createElement("li");
          row.textContent=v.toExponential(5)+(s.dual ? " / "+s.dual[i].toExponential(5) : "");
          return row;
        }));
        el("pins").textContent=r.pinned ? "RSS and "+active+" were pinned at completion." :
          "Comparison is full. Remove pins before rerunning to keep this pair.";
        preview();
      }
    }
    if (next.cgtile) draw(next.cgtile);
  }
  function open(useTV,useRSS=false) {
    configure(useTV,useRSS);
    update(data);
    panel.showModal();
    preview();
  }
  el("open").onclick=()=>open(false);
  el("tv").onclick=()=>open(true);
  el("rss").onclick=()=>open(false,true);
  el("close").onclick=()=>panel.close();
  el("calibrate").onclick=()=>{panel.close();document.getElementById("cal-open").click();};
  el("compare").onclick=()=>{panel.close();document.getElementById("compare-open").click();};
  el("default").onclick=()=>{preset();check();};
  el("replay").onclick=()=>{restore(data.sense.settings);update(data);preview();};
  el("previous").onclick=()=>{restore(previous);update(data);preview();};
  el("pair").onchange=()=>{
    const pair=el("pair").value;
    configure(pair!=="l2");
    preset();
    el("pair").value=pair;
    if(pair==="pnp") el("normalization").value="absolute";
    update(data);
  };
  el("weighting").onchange=el("normalization").onchange=check;
  mode.onchange=preview;
  cg.oninput=inner.oninput=limit.oninput=weight.oninput=map.onchange=check;
  el("run").onclick=()=>{
    check();
    if (el("run").disabled) return;
    if (tv && data.sense.settings?.tv && data.sense.summary) previous=data.sense.settings;
    const plan=direct?"":["plan",el("weighting").value,el("normalization").value,el("pair").value].join("/")+"|";
    send("model:"+[direct ? "rss" : tv ? "tv" : "cg",data.demo.id,data.sense.revision,data.calibration.revision,
      direct ? "raw" : map.value,limit.valueAsNumber,weight.valueAsNumber,...(tv ? [cg.valueAsNumber,(wave() || pnp())?1:inner.valueAsNumber] : [])].join(":")+"|"+plan+field.encode());
  };
  el("cancel").onclick=()=>send(["cgclear",data.demo.id,data.sense.revision].join(":"));
  return {update,reset};
})();
