"use strict";
function fieldControls(el,check) {
  const source=el("source"), verify=el("verify"), echo=el("echo"), file=el("file");
  const defaults={tol:1e-5,rho:0.1,innerTol:1e-5,absTol:0};
  const keys=Object.keys(defaults);
  let grid, csv="", error="", range=null, serial=0;
  function preset(values=defaults) {
    for (const k of keys) el(k).value=values[k];
  }
  function clear() {
    serial++;
    csv=error=file.value=el("range").textContent="";
    range=null;
    el("chart").hidden=true;
    verify.checked=false;
  }
  function reset(o) {
    clear();
    grid=o;
    source.value="off";
    el("field").open=false;
    el("unit").value="Hz";
    el("sign").value=el("factor").value="1";
    el("offset").value=el("rate").value="0";
    echo.value=o?.practice ? String(Math.floor(o.nx/2)) : "";
    if (!o) return;
    echo.max=o.samples-1;
    el("timing").textContent=validTiming() ?
      (o.practice ? "Practice timing only · " : "Acquisition · ")+o.dwell+" µs per sample · "+o.samples+" samples per profile. Confirm the echo position independently." :
      "Unavailable. A consistent positive ADC dwell and forward sample order are required.";
  }
  const validTiming=()=>grid && grid.dwell>0 && grid.dwell<=1000 && grid.samples>1;
  const header=()=>[grid.nx,grid.ny,"X-right","Y-down",el("unit").value,"1/s"].join(",");
  el("template").onclick=()=>{
    const rows=[header()];
    for(let y=0;y<grid.ny;y++) for(let x=0;x<grid.nx;x++) rows.push([x,y,0,0].join(","));
    const link=document.createElement("a");
    link.href=URL.createObjectURL(new Blob([rows.join("\n")],{type:"text/csv"}));
    link.download="field-template.csv";
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),1000);
  };
  file.onchange=async()=>{
    const token=++serial, f=file.files[0];
    csv=error=el("range").textContent="";
    range=null;
    el("chart").hidden=true;
    verify.checked=false;
    check();
    if (!f) return;
    try {
      if (f.size>8000000) throw Error("Choose a CSV under 8 MB.");
      const text=await f.text();
      if (token!==serial) return;
      const lines=text.trim().split(/\r?\n/);
      const {nx,ny}=grid;
      if (lines.shift()!==header() || lines.length!==nx*ny) throw Error("Grid, axes, units or row count differ from the template.");
      let lo=Infinity,hi=-Infinity,rate=0;
      const values=new Float32Array(nx*ny);
      for(let i=0;i<lines.length;i++) {
        const parts=lines[i].split(",");
        const [x,y,v,r]=parts.map(Number);
        if (parts.length!==4 || parts.some(s=>!s.trim() || !Number.isFinite(Number(s))) ||
            x!==i%nx || y!==Math.floor(i/nx) || r<0 || r>2000) throw Error("Check CSV row "+(i+2)+" and its coordinates.");
        values[i]=v;
        lo=Math.min(lo,v);hi=Math.max(hi,v);rate=Math.max(rate,r);
      }
      const canvas=el("chart"), ctx=canvas.getContext("2d");
      canvas.width=nx;canvas.height=ny;
      const image=ctx.createImageData(nx,ny), peak=Math.max(Math.abs(lo),Math.abs(hi)) || 1;
      values.forEach((value,i)=>{
        const v=value/peak;
        image.data.set([255+Math.min(v,0)*220,255-Math.abs(v)*220,255-Math.max(v,0)*220,255],4*i);
      });
      ctx.putImageData(image,0,0);
      canvas.hidden=false;
      el("range").textContent="Input · "+lo+" to "+hi+" "+el("unit").value+" · peak R₂* "+rate+" /s";
      range={lo,hi,rate};
      csv=lines.length ? text.trim() : "";
    } catch(e) {error=e.message;}
    check();
  };
  for(const input of document.querySelectorAll("#cg-field input:not([type=file]),#cg-field select,#cg-advanced input")) {
    input.oninput=()=>{
      if (input===el("unit") || input===source) clear();
      if (input!==verify && input.closest("#cg-field")) verify.checked=false;
      check();
    };
  }
  function inspect(direct,tv,locked) {
    const enabled=source.value!=="off", local=source.value==="csv";
    el("field").querySelector("summary").textContent="B₀ and R₂* correction · "+(local?"CSV":enabled?"Uniform":"Off");
    el("model").hidden=!enabled;
    el("upload").hidden=!local;
    el("uniform").hidden=local;
    el("admm").hidden=!tv;
    el("effective").textContent="";
    for(const x of document.querySelectorAll("#cg-field input,#cg-field select,#cg-advanced input")) x.disabled=locked;
    source.disabled=locked || !validTiming();
    if (!direct && keys.slice(0,tv?4:1).some(k=>!el(k).value || !el(k).validity.valid))
      return "Check the advanced solver limits.";
    if (!enabled) return direct ? "Choose a field source for corrected RSS." : "";
    if (!validTiming()) return "Missing or inconsistent timing.";
    if (local && !csv) return error || "Select a registered CSV map.";
    if (!echo.value || !echo.validity.valid) return "Enter an echo position from 0 to "+echo.max+".";
    const mult=el("factor").valueAsNumber, f=el("offset").valueAsNumber,r=el("rate").valueAsNumber;
    if (!(mult>0 && mult<=10) || (!local && (!Number.isFinite(f) || !(r>=0 && r<=2000)))) return "Check frequency, multiplier and R₂*.";
    const vals=local ? range : {lo:f,hi:f,rate:r};
    const factor=mult*Number(el("sign").value)/(el("unit").value==="Hz" ? 1 : 2*Math.PI);
    const hz=[vals.lo*factor,vals.hi*factor].sort((a,b)=>a-b);
    const peak=Math.max(...hz.map(Math.abs));
    const dt=grid.dwell, start=-echo.valueAsNumber*dt, end=(grid.samples-1)*dt+start;
    const bound=Math.max(-start,end)*1e-6*Math.hypot(2*Math.PI*peak,vals.rate);
    if (peak>5000 || bound>8) return "Field or decay exceeds the supported readout range.";
    el("effective").textContent=hz.map(v=>v.toPrecision(5)).join(" to ")+" Hz · "+start.toFixed(2)+" to "+end.toFixed(2)+" µs relative to echo"+(local && bound>1 ? " · Spatial fields above the CUDA limit use CPU time segmentation." : "");
    return verify.checked ? "" : "Confirm timing and registration before running.";
  }
  function encode() {
    const args=keys.map(k=>el(k).value);
    if (source.value!=="off") args.push(source.value,el("unit").value,el("sign").value,echo.value,
      verify.checked?"registered":"",el("factor").value,source.value==="csv"?csv:[el("offset").value,el("rate").value].join(","));
    return args.join("|");
  }
  return {reset,preset,inspect,encode};
}
