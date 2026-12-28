"use strict";
const calibration = (() => {
  const get = id => document.getElementById("cal-"+id);
  const panel=get("panel"), rank=get("rank"), white=get("white");
  const channel=get("channel"), kind=get("kind"), mode=get("mode");
  const labels = {
    radial:"ESPIRiT needs Cartesian calibration samples. Radial and UTE data are not regridded here.",
    volume:"For 3D coil maps, use Advanced 3D reconstruction when available.",
    grid:"Use an even Cartesian grid of at least 24 × 24 with 2–24 channels within the calibration memory limit.",
    noise:"Noise profiles need matching receiver masks, measurement and dwell, with enough valid samples.",
    covariance:"The noise covariance is singular or unreliable. Check the noise scan or turn off whitening.",
    signal:"The calibration region has insufficient finite signal.",
    rank:"No reliable signal subspace was found. Check the data or change the output channel count.",
    support:"No supported ESPIRiT region was found. Review the calibration signal.",
    worker:"Calibration could not finish. Reinspect the input or try fewer channels."
  };
  let current, run, control;
  function reset() {
    panel.close();
    current=null;
    get("open").hidden=get("block").hidden=get("result").hidden=true;
    get("plane").width=1;
    get("spectrum").width=440;
    get("statistics").textContent="";
  }
  function options(input,n) {
    input.replaceChildren(...Array.from({length:n},(_,i)=>new Option(String(i+1),String(i+1))));
  }
  function preview() {
    if (!panel.open || current?.state!=="ready") return;
    channel.disabled=mode.disabled=kind.value==="value";
    if (mode.disabled) mode.value="magnitude";
    get("plane").hidden=true;
    send(["calview",run,current.revision,channel.value,kind.value,mode.value].join(":"));
  }
  function draw(t) {
    if (!panel.open || t.i!==+channel.value || t.kind!==kind.value || t.mode!==mode.value) return;
    const canvas=get("plane"), {nx,ny}=current.opt;
    canvas.width=nx;
    canvas.height=ny;
    const ctx=canvas.getContext("2d"), frame=ctx.createImageData(nx,ny);
    for (let i=0;i<t.pixels.length;i+=4) {
      const code=parseInt(t.pixels.slice(i,i+4),16);
      if (t.mode!=="phase") frame.data.fill(code/257,i,i+3);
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
    get("caption").textContent=t.mode==="phase" ? "Blue to red · −π to π radians. Black masks weak signal." :
      t.kind==="image" ? "Magnitude relative to the peak of all output channels." :
      t.kind==="map" ? "Sensitivity magnitude · 0 to 1. Black outside the accepted support." :
      "Leading eigenvalue · 0 to 1. Maps retain pixels above 0.95.";
  }
  function spectrum(values) {
    const c=get("spectrum"), ctx=c.getContext("2d");
    const y=v=>5-25*Math.log10(Math.max(v,0.0001));
    ctx.clearRect(0,0,c.width,c.height);
    ctx.fillStyle="#b34c08";
    ctx.fillRect(0,y(0.02),c.width,2);
    ctx.beginPath();
    values.forEach((v,i)=>ctx.lineTo(i*(c.width-1)/(values.length-1),y(v)));
    ctx.lineWidth=2;
    ctx.strokeStyle="#006b63";
    ctx.stroke();
  }
  function update(data) {
    const c=data.calibration, o=c.opt;
    if (!o || o.block) {
      if (current) reset();
      get("open").hidden=true;
      get("block").hidden=!o;
      get("block").textContent=o ? labels[o.block] : "";
      return;
    }
    const fresh=run!==data.demo.id || !current;
    const changed=fresh || current.state!==c.state || current.revision!==c.revision;
    current=c;
    control=data.control;
    run=data.demo.id;
    get("block").hidden=false;
    get("block").textContent=c.state==="ready" ? "ESPIRiT maps ready for inspection." :
        c.state==="running" ? "Calibrating coils…" : "Inspect a separate set of ESPIRiT maps.";
    get("open").hidden=false;
    if (fresh) {
      rank.replaceChildren(...Array.from({length:o.nc-1},(_,i)=>new Option(i ? String(o.nc-i) : "All "+o.nc,String(o.nc-i))));
      white.checked=false;
      get("input").textContent=o.nx+" × "+o.ny+" · "+o.nc+" acquired columns. The original reconstruction stays unchanged.";
      get("noise").textContent=o.noise ? "Use matching MRD noise to remove channel correlations before estimating maps. The same transform applies to the signal once." :
          "No noise profiles available. Whitening is disabled.";
    }
    const busy=c.state==="running";
    rank.disabled=get("run").disabled=busy || !control;
    white.disabled=!o.noise || busy || !control;
    get("reset").hidden=c.state==="idle" || !control;
    get("reset").textContent=busy ? "Cancel calibration" : "Clear calibration";
    get("result").hidden=!c.summary;
    if (changed) {
      get("plane").width=1;
      get("state").textContent=busy ? "Calibrating… Julia may take a few minutes on the first run." :
        c.error ? labels[c.error] || labels.worker : "Estimate maps to inspect channel sensitivity and calibration quality.";
      if (c.summary) {
        const {stats:s,device}=c.summary;
        const basis=s.rank<o.nc ? "virtual" : s.whitened ? "whitened" : "original";
        get("state").textContent="ESPIRiT ready · "+device+" · "+s.rank+" "+basis+" channels";
        get("statistics").textContent="Retained energy "+(100*s.energy).toFixed(2)+"% "+
          (s.whitened ? "after whitening" : "without whitening")+" · "+s.retained+" / "+s.spectrum.length+
          " kernels · Support "+s.support+" / "+o.nx*o.ny+" pixels.";
        rank.value=String(s.rank);
        white.checked=s.whitened;
        options(channel,s.rank);
        kind.value="map";
        mode.value="magnitude";
        spectrum(s.spectrum);
        preview();
      }
    }
    if (data.caltile) draw(data.caltile);
  }
  get("open").onclick=()=>{panel.showModal();preview();};
  get("close").onclick=()=>panel.close();
  get("run").onclick=()=>{
    if (control) send(["espirit",run,current.revision,rank.value,+white.checked].join(":"));
  };
  get("reset").onclick=()=>send(["calclear",run,current.revision].join(":"));
  kind.onchange=mode.onchange=channel.onchange=preview;
  return {update,reset};
})();
