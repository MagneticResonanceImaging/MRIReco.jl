const outputIds = ["save-julia","save-png","save-numpy"];
let pendingPicker = false;
function pick(action) {
  pendingPicker = /^(file|folder|open|prepare)/.test(action);
  send("pick:"+snapshot.workspace.revision+":"+action);
}

function setupWorkspace() {
  byId("cancel-picker").onclick = () => pick("cancel");
  byId("choose-file").onclick = () => pick("file:"+byId("siemens-reader").value);
  byId("choose-folder").onclick = () => pick("folder:"+byId("siemens-reader").value);
  for (const id of outputIds) byId(id).onchange = () =>
    pick("formats:"+outputIds.map(k => Number(byId(k).checked)).join(""));
  byId("save-volume-mrd").onchange=()=>pick("keepmrd:"+Number(byId("save-volume-mrd").checked));
  const axes = {s:"Sample",p:"Profile",c:"Channel"};
  for (const order of ["spc","scp","psc","pcs","csp","cps"])
    byId("array-order").add(new Option([...order].map(k=>axes[k]).join(" / "),order));
  const labels = ["Samples","Profiles","Channels","Matrix X","Matrix Y","FOV X (mm)","FOV Y (mm)","Slice (mm)","Dwell (µs)","Frequency (Hz)"];
  labels.forEach((text,i)=>{
    const label = document.createElement("label"), input = document.createElement("input");
    label.textContent = text;
    Object.assign(input,{id:"dim-"+i,type:"number",required:true,min:["2","2","1","8","8"][i] || (i===9?"1":"0.000001"),
      max:[65535,65535,64,1024,1024,10000,10000,10000,1000,4294967295][i],step:i>=5 && i<=8?"any":"1"});
    label.append(input);
    document.querySelector("#array-form .array-grid").append(label);
  });
  rawOrders=[...byId("array-order").options];
  byId("array-cancel").onclick = ()=>byId("array-panel").close();
}

function describeArray(row,index) {
  const form = byId("array-form"), layout = byId("array-layout"), order = byId("array-order");
  form.reset();
  const fields = Array.from({length:10},(_,i)=>byId("dim-"+i));
  byId("ks-error").textContent="";
  const numeric=row.kind==="K-space";
  byId("ks-review").hidden=!numeric;
  for(const id of ["ks-dataset","ks-space"]) {
    byId(id+"-label").hidden=!numeric;
    byId(id).disabled=!numeric;
    byId(id).required=numeric;
  }
  for(const k of ["spiral","xyz","stars","spirals"]) layout.querySelector('[value="'+k+'"]').disabled=!numeric;
  byId("ks-depth-label").hidden=byId("ks-depth").disabled=true;
  byId("ks-coordinates").disabled=byId("ks-coordinates").hidden=true;
  byId("ks-prepare").disabled=false;
  fields.forEach((f,i)=>{f.readOnly=false;f.setCustomValidity("");if(i===1) f.min=2;});
  if(numeric) return describeSignal(row,index,form,layout,order,fields);
  order.replaceChildren(...rawOrders.map(o=>o.cloneNode(true)));
  const dims = row.info.match(/\d+/g) || [];
  layout.value = row.kind==="DF" ? "radial" : "cartesian";
  order.disabled = layout.disabled = row.kind!=="Array";
  if (layout.disabled) [fields[0].value,fields[1].value,fields[2].value] =
    [dims[0]||"",dims[1]||"",row.kind==="DF" ? 1 : dims[3]||1];
  if(row.kind==="Bruker") {
    order.value="spc";
    fields.slice(0,3).forEach(f=>f.readOnly=true);
  }else fields[2].readOnly = row.kind==="DF";
  byId("array-info").textContent = row.kind+" "+row.number+" · "+row.info+" · "+fileSize(row.bytes)+(row.kind==="Bruker"?" · Cartesian FLASH, padded signed Int32. Verify FOV, timing and frequency.":" · Complex Float32, real then imaginary.");
  form.oninput = () => {
    const cart = layout.value==="cartesian";
    for (let i=0;i<2;i++) {
      fields[i+3].readOnly = cart;
      if (cart) fields[i+3].value=fields[i].value;
    }
    const expected = row.kind==="Bruker"?row.bytes:8*fields[0].value*fields[1].value*fields[2].value+(row.kind==="DF"?16:0);
    byId("array-preview").textContent = (cart ? "Centered full grid." : "XY coordinates in cycles per pixel required.")+
      " Signal bytes "+expected+" / "+row.bytes+".";
    fields[0].setCustomValidity(expected===row.bytes ? "" : "Check sample, profile and channel counts against file size.");
  };
  form.oninput();
  form.onsubmit = event => {
    event.preventDefault();
    byId("array-panel").close();
    pick(["prepare",index,layout.value,order.value,...fields.map(el=>el.value)].join(":"));
  };
  byId("array-panel").showModal();
}

function renderWorkspace(data,prior) {
  const rows=data.workspace.series.rows;
  renderEchoes(data,prior);
  renderDicom(data,prior);
  if(byId("array-panel").open && !byId("ks-dataset").disabled) updateSignal?.();
  if (JSON.stringify(rows)!==JSON.stringify(prior?.series?.rows))
    reviewTable(byId("series-overview"),["File","Measurement","Echo","Setting","Trajectory","Status"],
      rows.length<2 ? [] : rows.map(r=>[r.number,r.measurement,r.echo,r.axis ? r.axis+" "+r.value+" "+r.unit : "",
        r.status==="Validated" ? (r.common?"Shared":"Individual") : "",r.status]));
  const w=data.workspace;
  if (!w) return;
  if (!prior) setupWorkspace();
  byId("cancel-picker").hidden = !data.control || w.state!=="busy" || w.series.batch?.state==="running";
  const busy = !data.control || w.state==="busy" || data.mrd.state==="loading" || data.dat.state==="loading";
  for (const id of ["choose-file","choose-folder","siemens-reader",...outputIds]) byId(id).disabled=busy;
  outputIds.forEach((id,i)=>byId(id).checked=w.formats[i]==="1");
  byId("save-volume-mrd").checked=w.keep_mrd;
  byId("save-volume-mrd").disabled=busy || !w.rows.some(r=>["MRD","Array","K-space"].includes(r.kind));
  if (JSON.stringify(w.saves)!==JSON.stringify(prior?.saves)) {
    for (const id of ["output-history","demo-outputs"]) {
      byId(id).replaceChildren(...w.saves.slice(-3).reverse().map(item=>{
        const p=document.createElement("p");
        p.textContent=item.method+" · "+(item.state==="failed" ? "Save failed. Check DICOM geometry if enabled, folder permissions and free space." :
          (item.state==="saving"?"Saving ":"Saved ")+item.label+" / "+item.method+" · Beside the source file");
        return p;
      }));
    }
  }
  if (prior?.revision!==w.revision) {
    byId("pick-note").textContent = w.series.batch?.state==="running" ? "" : ({busy:"Check the system file dialog or wait for array validation.",
      unsupported:"No supported signal or matching numeric array was found. Check the file contents and selection.",
      unavailable:"Could not open the system picker. Check desktop access or launch with an input folder.",
      invalid:"Cannot prepare this array. Check file length, header, axes, companion coordinates and units.",
      empty:"No supported acquisitions found. Select a file or its immediate folder.",
      cancelled:"Selection cancelled. Your previous inputs are unchanged.",count:"Too many inputs. Choose a smaller folder."})[w.state] || "";
    const r=w.report;
    byId("selected-inputs").hidden=!w.rows.length && !r.bruker;
    byId("pick-report").textContent=w.rows.length+" acquisitions · Names hidden for privacy."+
      (w.companions.length ? " "+w.companions.length+" possible coordinate sources. Review the shape and units before use." : "")+
      (r.rejected ? " "+r.rejected+" invalid or unsupported containers skipped." : "")+
      (r.folder ? " "+r.trajectories+" trajectory files · "+r.maps+" maps · "+r.ignored+" other entries." : "")+
      (w.rows.some(row=>row.kind==="Bruker") ? " Bruker FLASH detected. Choose Open to prepare the Cartesian grid." : r.bruker ? " Bruker inspection only · Raw "+r.raw+" · Parameters "+(r.params?"present":"incomplete")+" · pdata "+(r.images?"present":"missing")+". Use a verified MRD export." : "");
    byId("pick-list").replaceChildren(...w.rows.map((row,i)=>{
      const li=document.createElement("li");
      li.textContent=row.kind+" "+row.number+" · "+row.info+" · "+fileSize(row.bytes)+" ";
      for (const action of ["Open","Up","Down"]) {
        if ((action==="Up" && !i) || (action==="Down" && i===w.rows.length-1)) continue;
        const b=document.createElement("button");
        b.className="secondary";
        b.textContent=action;
        b.onclick=()=>pick(action.toLowerCase()+":"+(i+1));
        li.append(b);
      }
      return li;
    }));
    if (pendingPicker && data.control && w.state!=="busy") {
      pendingPicker=false;
      if (["dat","mrd"].includes(w.target)) {
        byId("array-panel").close();
        byId(w.target+"-panel").showModal();
      }
      if (w.target.startsWith("array-")) {
        const i=w.rows.findIndex(row=>w.target==="array-"+row.number);
        if (i>=0) describeArray(w.rows[i],i+1);
      }
    }
  }
  document.querySelectorAll("#pick-list button").forEach(b=>b.disabled=busy);
}

// Recommend a Pulseq pair only when both axes describe every ADC sample.
function adcMatch(m,c){
  if(!m?.samples || !m.profiles || !c?.datasets) return false;
  return ["ktraj_adc_x","ktraj_adc_y"].every(label=>{
    const axis=c.datasets.filter(x=>x.label===label);
    return axis.length===1 && axis[0].dims.length===1 && axis[0].dims[0]===m.samples*m.profiles;
  });
}
// A suggestion is not a validated trajectory. Only the worker may authorize RSS.
function uteDefaults(v,c){
  return v?.sampling==="pulseq" && !v.volume?.candidate && !v.grouped &&
    v.sequenceEvidence!=="different" && v.base===128 && v.samples===500 && v.profiles===1572 &&
    Math.abs(v.dwell-1.7)<1e-6 && v.extent?.length===3 &&
    v.extent.every((x,i)=>x===[140,140,10][i]) && adcMatch(v,c) &&
    c.datasets.every(r=>!r.hint?.unit || !["ktraj_adc_x","ktraj_adc_y"].includes(r.label) || r.hint.unit==="cycles/m");
}

function quickPair(d,w){
  if(!d.summary || d.candidate || d.error || w.rows.length!==1 || w.report?.folder) return;
  const pairs=[];
  d.summary.measurements.forEach((m,i)=>{
    if(!m.pulseq || m.samples!==500 || m.profiles!==1572) return;
    w.companions.forEach((c,j)=>{
      if(adcMatch(m,c)) pairs.push({number:i+1,index:j+1,id:c.id});
    });
  });
  if(pairs.length!==1) return;
  const p=pairs[0], v=d.summary.detail;
  if(v && (v.number!==p.number || v.trajectory || !uteDefaults(v,w.companions[p.index-1]))) return;
  return p;
}

let quickDat=null, advancedFile=null;
function dismissQuickDat(){
  quickDat=null;
  advancedFile=snapshot.dat.selected;
  byId("quick-dat").hidden=true;
  byId("dat-result").hidden=!snapshot.dat.summary;
}
function renderQuickDat(data){
  const d=data.dat,w=data.workspace,v=d.summary?.detail;
  const box=byId("quick-dat"),run=byId("quick-run"),edit=byId("quick-edit"),panel=byId("dat-panel");
  if(advancedFile!==d.selected) advancedFile=null;
  const p=quickPair(d,w);
  const blocked=!data.control || data.demo.state!=="idle" || data.mrd.state==="loading" ||
    w.state==="busy" || w.state==="invalid" || d.error;
  if(quickDat && (blocked || !panel.open || d.selected!==quickDat.file ||
    w.companions[quickDat.index-1]?.id!==quickDat.id || d.revision>quickDat.rev+1 ||
    Date.now()>quickDat.deadline)) dismissQuickDat();
  if(!quickDat && (blocked || !p || d.state!=="ready" || advancedFile===d.selected)){
    box.hidden=true;
    byId("dat-result").hidden=!d.summary;
    return;
  }
  box.hidden=false;
  byId("dat-result").hidden=true;
  run.disabled=!!quickDat;
  edit.disabled=!!quickDat;
  const note=byId("quick-note");
  if(!quickDat){
    note.textContent="Measurement "+p.number+" matches one nearby Pulseq trajectory. Check the header and use the recommended 2D UTE settings, or adjust them yourself.";
    edit.onclick=()=>{dismissQuickDat();measurement.focus();};
    panel.onclose=()=>{if(quickDat) dismissQuickDat();};
    run.onclick=()=>{
      quickDat={...p,file:d.selected,rev:d.revision,deadline:Date.now()+180000,stage:v?"source":"inspect"};
      run.disabled=edit.disabled=true;
      note.textContent="Checking the acquisition and matching coordinates…";
      if(v) pick("companion:"+d.revision+":"+p.index);
      else datAction("select-"+p.number);
    };
    return;
  }
  const q=quickDat;
  if(d.revision===q.rev || d.state==="loading" || q.stage==="confirm") return;
  const c=w.companions[q.index-1];
  if(d.state!=="ready" || v?.number!==q.number || !uteDefaults(v,c)){
    dismissQuickDat();
    byId("dat-status").textContent="The header does not confirm the UTE preset. Review the measurement and trajectory below.";
    return;
  }
  q.rev=d.revision;
  if(q.stage==="inspect"){
    q.stage="source";
    pick("companion:"+d.revision+":"+q.index);
  }else if(q.stage==="source"){
    if(d.candidate?.id!==q.id) return dismissQuickDat();
    q.stage="confirm";
    note.textContent="Ready to check all ADC samples.";
    MRIRecoAlert.show("info","Reconstruct this UTE scan?",{
      detail:"Measurement "+v.number+" · "+v.channels+" channels · 128 × 128 · 140 × 140 mm · 10 mm slice. Use the nearby Pulseq trajectory for this scan? The UTE preset assumes nominal XY coordinates in cycles/m. Direct reconstruction combines channels with RSS. B₀ correction is off. Paired tabs can see the image.",
      action:"Validate and reconstruct",back:"Advanced settings"
    }).then(ok=>{
      if(quickDat!==q) return;
      if(!ok || !panel.open || !snapshot.control || snapshot.dat.revision!==q.rev ||
          snapshot.dat.candidate?.id!==q.id) return dismissQuickDat();
      q.stage="validate";
      note.textContent="Validating the trajectory before reconstruction…";
      pick(["validate",q.rev,"nominal","cycles/m","sample","xy++",v.base,v.base,...v.extent,
        "","none","","ms","0","confirmed"].join(":"));
    });
  }else if(q.stage==="validate"){
    dismissQuickDat();
    if(!v.trajectory || v.trajectory.radialBlock || v.trajectory.spiral ||
       v.trajectory.count!==v.samples*v.profiles || !byId("dat-radial")) return;
    datAction("radial-confirmed");
  }
}

function renderTrajectoryPicker(data,previous) {
  const d=data.dat,w=data.workspace, c=d.candidate;
  const field=k=>byId("trajectory-"+k);
  const form=field("form"), busy=w.state==="busy";
  const locked=!data.control || busy || d.state==="loading" || data.mrd.state==="loading";
  if (!previous) {
    const labels={d:"components",s:"sample",p:"profile"};
    for (const value of ["dsp","dps","sdp","pds","spd","psd"])
      field("layout").add(new Option([...value].map(k=>labels[k]).join(" / "),value));
    byId("choose-trajectory").onclick=()=>pick("trajectory:"+snapshot.dat.revision);
    byId("stop-trajectory").onclick=()=>pick("cancel");
    byId("reuse-trajectory").onclick=()=>pick("reuse:"+snapshot.dat.revision);
    field("transpose").onclick=()=>{
      const layout=field("layout");
      layout.value=({sample:"profile",profile:"sample",dsp:"dps",dps:"dsp",sdp:"pds",pds:"sdp",spd:"psd",psd:"spd"})[layout.value];
      field("confirm").checked=false;
    };
    const params=["source","units","layout","order","nx","ny","fx","fy","fz","keys"];
    byId("normalized-preset").onclick=()=>{
      field("units").value="cycles/pixel";
      field("layout").value="dsp";
      field("order").value="xy";
      field("signx").value=field("signy").value="+";
      field("keys").value="nodes";
      field("transpose").disabled=false;
      field("confirm").checked=false;
    };
    byId("ute-preset").onclick=()=>{
      field("transpose").disabled=false;
      field("signx").value=field("signy").value="+";
      ["nominal","cycles/m","sample","xy",128,128,140,140,10,""].forEach((v,i)=>field(params[i]).value=v);
      field("confirm").checked=false;
    };
    form.oninput=event=>{
      field("transpose").disabled=field("layout").value==="auto";
      field("value").disabled=field("unit").disabled=field("axis").value==="none";
      if (event.target!==field("confirm")) field("confirm").checked=false;
    };
    form.onsubmit=event=>{
      event.preventDefault();
      if (!snapshot.dat.candidate || !field("confirm").checked) return;
      const options=params.map(k=>field(k).value);
      if (!snapshot.dat.candidate.legacy) options[3]+=field("signx").value+field("signy").value;
      if(snapshot.dat.summary.detail.volume.external) {
        options[3]+=field("signz").value;
        pick(["validate",snapshot.dat.revision,...options,field("nz").value,"confirmed"].join(":"));
        return;
      }
      pick(["validate",snapshot.dat.revision,...options,field("axis").value,field("value").value,
        field("unit").value,field("share").checked?"1":"0","confirmed"].join(":"));
    };
  }
  byId("reuse-trajectory").hidden=!w.series.shared || !!c?.shared;
  byId("reuse-trajectory").disabled=locked;
  byId("choose-trajectory").disabled=locked;
  renderCompanions("dat",w,locked);
  const group=d.summary?.detail;
  const matches=w.companions.map((v,i)=>adcMatch(group,v)?i+1:0).filter(Boolean);
  const step=byId("trajectory-next");
  const advice=c?"3. Review units, geometry and sampling order, then validate.":matches.length===1 ?
    "2. Review source "+matches[0]+". Its ADC vectors match this measurement. Verify the sequence before continuing." :
    "2. Select the trajectory for this measurement. Use ADC coordinates in acquisition order.";
  if(step.textContent!==advice) step.textContent=advice;
  byId("stop-trajectory").hidden=!busy || !data.control;
  byId("attach-trajectory").disabled=locked;
  field("submit").disabled=field("confirm").disabled=locked;
  form.hidden=!c;
  const xyz=!!d.summary?.detail?.volume?.external;
  byId("sidecar-option").hidden=!!c || xyz;
  byId("ute-preset").hidden=xyz;
  field("nz").disabled=field("nz").parentElement.hidden=field("signz").parentElement.hidden=!xyz;
  if (c) {
    if (previous?.candidate?.id!==c.id) {
      form.reset();
      const detail=d.summary?.detail;
      field("order").replaceChildren(...(xyz?["xyz","xzy","yxz","yzx","zxy","zyx"]:["xy","yx"]).map(o=>new Option(o.toUpperCase(),o)));
      if(xyz) {
        field("layout").value="auto";
        field("inference").textContent="Verify XYZ axes and the encoded volume. Use packed coordinates or indexed CSV. Check any suggested dimensions against the sequence.";
        detail.conversion.grid.forEach((n,i)=>{if(n>=8) field(["nx","ny","nz"][i]).value=n;});
      } else if(detail && !c.legacy) {
        const result=inferMapping({dims:[detail.samples,detail.profiles,detail.channels],
          hint:{choices:["spc"],axes:"spc"}},c);
        field("units").value=result.unit;
        field("layout").value=result.layout;
        field("inference").textContent="Read from measurement / "+detail.samples+" samples, "+detail.profiles+
          " profiles, "+detail.channels+" channels. "+(result.unit?"Read units / "+result.unit+". ":"Verify coordinate units. ")+
          (result.layout==="auto"?"Review coordinate order.":"Derived coordinate layout / "+field("layout").selectedOptions[0].textContent+".");
      }
      if(!xyz && detail?.sampling==="pulseq" && adcMatch(detail,c)){
        field("layout").value="sample";
        field("source").value="nominal";
        if(uteDefaults(detail,c)){
          byId("ute-preset").click();
          field("inference").textContent="Suggested UTE preset from the header and ADC count. Confirm nominal cycles/m, XY and orientation against Pulseq.";
        }else field("inference").textContent="Pulseq ADC vectors match. Confirm the physical units and image matrix.";
      }
      if(!xyz && detail?.base>=8 && detail.base<=1024 && detail.base%2===0){
        field("nx").value=detail.base;
        if(detail.grid?.base?.[1]>=8) field("ny").value=detail.grid.base[1];
      }
      d.summary?.detail?.extent?.forEach((v,i)=>{
        if(v>0) field(["fx","fy","fz"][i]).value=v;
      });
      reviewTable(field("catalog"),["Dataset","Array","Shape","Type"],c.datasets.map(r=>
        ["#"+r.index,r.label,r.dims.join(" x "),r.type]));
    }
    field("transpose").disabled=field("layout").value==="auto";
    field("series").hidden=xyz || !w.series.rows.length;
    field("series").disabled=xyz || locked;
    field("value").disabled=field("unit").disabled=field("axis").value==="none";
    if (d.error && !previous?.error) field("confirm").checked=false;
    byId("normalized-preset").hidden=xyz || c.format!==".jld2" || !c.datasets.some(r=>
      r.label==="nodes" && r.dims.length===3 && r.dims[0]===2);
    field("settings").hidden=c.legacy;
    field("settings").disabled=c.legacy || locked;
    field("key-label").hidden=![".npz",".jld2",".mat"].includes(c.format);
  }
  field("note").textContent=busy ? "Choose a trajectory in the system dialog." :
    d.state==="loading" ? "Validating the selected measurement locally…" :
    d.error ? datErrors[d.error] || "Review your trajectory settings." :
    w.state==="unavailable" ? "Choose an accessible NPZ, NPY, JLD2 or CSV file up to 128 MiB." :
    c ? (c.shared?"Shared file / ":"")+c.format+" · "+fileSize(c.bytes)+(c.legacy?" · Geometry and units from the indexed CSV.":"") : "";
}

function reviewTable(container,headers,rows) {
  container.replaceChildren();
  if (!rows.length) return;
  const table=document.createElement("table");
  for (const [i,row] of [headers,...rows].entries()) {
    const tr=table.insertRow();
    for (const value of row) {
      const cell=document.createElement(i?"td":"th");
      cell.textContent=value??"";
      tr.append(cell);
    }
  }
  container.append(table);
}

function drawDirections(ctx,lines,scale) {
  for (const line of lines.filter((_,i)=>i%Math.ceil(lines.length/8)===0)) {
    const [a,b]=line.at(-2), [x,y]=line.at(-1);
    ctx.save();
    ctx.fillStyle="#ffbd72";
    ctx.translate(260+x*scale,260-y*scale);
    ctx.rotate(Math.atan2(b-y,x-a));
    ctx.beginPath(); ctx.moveTo(0,0); ctx.lineTo(-15,-7); ctx.lineTo(-15,7); ctx.fill();
    ctx.restore();
    ctx.fillStyle="#72f799";
    ctx.beginPath();ctx.arc(260+line[0][0]*scale,260-line[0][1]*scale,5,0,Math.PI*2);ctx.fill();
  }
}

function reviewProfile(panel,review) {
  const rows=review.traces;
  const box=document.createElement("section"), heading=document.createElement("h3");
  box.className="profile-review";
  heading.textContent="First profile / ADC sample";
  const plot=document.createElement("canvas"), slider=document.createElement("input");
  const readout=document.createElement("output"), note=document.createElement("small");
  plot.width=720;plot.height=342;
  plot.setAttribute("aria-label","Radius, spacing and relative RSS with separate vertical scales");
  slider.type="range";slider.min=0;slider.max=rows.length-1;slider.value=0;
  slider.setAttribute("aria-label","ADC sample");
  note.textContent="Green starts the profile. Orange marks the end. Each plot has its own scale. RSS is relative to the displayed peak only. "+
    rows.length+" of "+rows.at(-1).i+" samples displayed.";
  const ctx=plot.getContext("2d");
  const x=r=>16+688*(r.i-1)/(rows.at(-1).i-1);
  const series=[["radius","Radius (cycles/pixel)"],["step","\u0394k (cycles/pixel)"],["signal","Relative RSS"]];
  slider.oninput=()=>{
    const r=rows[slider.value];
    ctx.fillStyle="#102841";ctx.fillRect(0,0,720,342);
    ctx.font="20px system-ui";
    series.forEach(([key,label],i)=>{
      const peak=Math.max(...rows.map(t=>t[key]))||1;
      const y=t=>108+i*114-t[key]/peak*69;
      ctx.fillStyle="white";
      ctx.fillText(label+"   "+(r[key]?.toPrecision(5)??"no preceding sample"),16,26+i*114);
      ctx.strokeStyle="#55ead4";ctx.lineWidth=2;ctx.beginPath();
      for (const t of rows) if (t[key]!=null) ctx.lineTo(x(t),y(t));
      ctx.stroke();
      for (const t of [rows[0],rows.at(-1),r]) if (t[key]!=null) {
        ctx.fillStyle=t===r?"white":t.i===1?"#72f799":"#ffbd72";
        ctx.beginPath();ctx.arc(x(t),y(t),4,0,Math.PI*2);ctx.fill();
      }
      ctx.fillStyle="#ffffff80";ctx.fillRect(x(r),i*114+34,1,76);
    });
    readout.textContent="Sample "+r.i+" / "+rows.at(-1).i+"   kx "+r.x.toPrecision(5)+"   ky "+r.y.toPrecision(5)+" cycles/pixel";
    slider.setAttribute("aria-valuetext",readout.textContent);
  };
  slider.oninput();
  box.append(heading,plot,slider,readout,note);
  panel.append(box);
}

function renderEchoes(data,prior) {
  const w=data.workspace, series=w.series, job=series.batch;
  const el=k=>byId("echo-"+k);
  const files=w.rows.filter(r=>r.kind==="Siemens");
  el("panel").hidden=files.length<2;
  if (files.length<2) return;
  const form=el("form"), host=el("inputs");
  const entries=()=>Array.from(host.children);
  const selected=()=>entries().filter(e=>e.controls.use.checked);
  const ms=c=>Number(c.te.value)*({us:.001,ms:1,s:1000})[c.unit.value];
  function check() {
    const joint=el("joint").checked;
    if(joint){el("shared").checked=true;el("method").value="CG-SENSE";}
    el("shared").disabled=el("method").disabled=joint;
    el("coupling").disabled=el("coupling").hidden=!joint;
    const basis=temporalControls(el,joint,selected().length);
    const shared=el("shared").checked;
    const explanation=shared ?
      "One gain for 16-bit images and one display window preserve relative brightness across echoes. Verify increasing TE, matching receiver gain and the same region. Independent mode solves each echo separately. Iterative methods reuse the first echo’s maps. No relaxation fitting is performed." :
      "Each image gets its own gain, display window and sensitivity maps. Use this for independent scans. Brightness cannot be compared across images. Echo times are not required.";
    if(el("explain").textContent!==explanation) el("explain").textContent=explanation;
    el("hints").hidden=el("sort").hidden=!shared;
    for(const {controls:c} of entries()) for(const k of ["te","unit"]) {
      c[k].parentElement.hidden=!shared;
      c[k].disabled=!shared || !c.use.checked;
    }
    const method=el("method").value, tv=method==="CS-TV";
    const correcting=el("field").value!=="off";
    const importing=el("coils").value==="csv";
    for(const key of ["units","sign","origin"]) el(key).disabled=!correcting;
    el("offset").disabled=el("field").value!=="uniform";
    el("verified").disabled=!correcting && !importing;
    const align=el("align").checked, proxy=align && !tv && el("guide").value==="CS-TV";
    el("registration").hidden=el("registration").disabled=!align;
    el("guide-controls").hidden=!proxy;
    el("guide-controls").querySelectorAll("input").forEach(node=>node.disabled=!proxy);
    el("it").disabled=el("weight").disabled=method==="RSS";
    el("cg").disabled=el("inner").disabled=!tv;
    el("it").min=tv?2:1;el("it").max=tv?20:50;
    el("weight").min=tv?1e-12:0;
    const rows=selected().map(e=>e.controls).sort((a,b)=>a.pos.value-b.pos.value);
    const current=snapshot.workspace.series;
    let reason="";
    if (rows.length<2) reason="Include at least two acquisitions.";
    else if ((importing || correcting) && (!shared || align)) reason="Shared maps require an ordered echo train with alignment off.";
    else if (importing && method==="RSS") reason="Choose an iterative method to use sensitivity maps.";
    else if ((importing || correcting) && !el("verified").checked) reason="Confirm the map settings under Receiver maps and B₀ correction.";
    else if(joint && rows.length>8) reason="Choose at most eight echoes for a joint solve.";
    else if(basis.error) reason=basis.error;
    else if(joint && !el("same").checked) reason="Confirm that the acquisitions match.";
    else if (rows.some((c,i)=>Number(c.pos.value)!==i+1)) reason="Use each position once, starting at 1.";
    else if (shared && rows.some((c,i)=>!(ms(c)>0) || ms(c)>1e6 || (i && ms(c)<=ms(rows[i-1]))))
      reason="Enter positive TE values in increasing order. Check for duplicate times.";
    else if (joint && rows.some((c,i)=>i && ms(c)-ms(rows[i-1])<1e-6))
      reason="Separate joint echo times by at least 0.000001 ms.";
    else if (rows.some(c=>!c.measure.value || !c.measure.validity.valid)) reason="Enter a measurement number for each included acquisition.";
    else if (!current.shared && rows.some(c=>!current.rows.some(r=>r.number===c.number &&
      r.measurement===Number(c.measure.value) && r.status==="Validated")))
      reason="Validate a trajectory for every measurement or make one shared.";
    else if (align && !el("region").checked) reason="Confirm the same region and slice or leave alignment off.";
    el("check").textContent=reason || rows.length+(shared?" echoes · "+ms(rows[0])+" to "+ms(rows.at(-1))+" ms":" independent images")+" · "+method;
    el("start").disabled=!!reason || !el("confirm").checked;
    return rows;
  }
  if (host.dataset.token!==series.token) {
    host.dataset.token=series.token;
    form.reset();
    host.replaceChildren(...files.map((r,i)=>{
      const box=document.createElement("div");
      box.className="echo-row";
      const c=box.controls={number:r.number,hint:r.teHint};
      function input(label,type,value) {
        const node=document.createElement(type==="select"?"select":"input");
        if (type==="select") for (const unit of ["ms","us","s"]) node.add(new Option(unit,unit));
        else node.type=type;
        if (type==="number") {node.min=1;node.required=true;}
        const tag=document.createElement("label");
        tag.append(label,node); box.append(tag);
        node.value=value;
        return node;
      }
      c.use=input("File "+r.number+(r.teHint?" · hint "+r.teHint.value+" "+r.teHint.unit:""),"checkbox","1");
      c.use.checked=true;
      c.pos=input("Position","number",i+1);
      c.measure=input("Measurement","number","");
      c.te=input("Verified value (TE)","number","");
      c.te.min=0;c.te.step="any";
      c.unit=input("Time unit","select","ms");
      return box;
    }));
  }
  if (JSON.stringify(prior?.series?.rows)!==JSON.stringify(series.rows) || prior?.series?.shared!==series.shared) {
    for (const e of entries()) {
      const c=e.controls;
      const r=series.rows.find(r=>r.number===c.number && r.status==="Validated");
      if (r) {
        c.measure.value=r.measurement;
        if (r.axis==="TE") {c.te.value=r.value;c.unit.value=r.unit;}
      }
    }
    el("confirm").checked=false;
  }
  el("hints").onclick=()=>{
    for(const {controls:c} of selected()) if (!c.te.value && c.hint) {
      c.te.value=c.hint.value;c.unit.value=c.hint.unit;
    }
    el("confirm").checked=false;check();
  };
  el("measure").onclick=()=>{
    const first=selected().find(e=>e.controls.measure.value);
    if (!first) {
      el("check").textContent="Enter a measurement number first.";
      return;
    }
    for (const {controls:c} of selected()) if (!c.measure.value) c.measure.value=first.controls.measure.value;
    el("confirm").checked=false;check();
  };
  el("sort").onclick=()=>{
    selected().sort((a,b)=>ms(a.controls)-ms(b.controls)).forEach((e,i)=>{
      e.controls.pos.value=i+1;host.append(e);
    });
    el("confirm").checked=false;check();
  };
  form.oninput=event=>{
    if(event.target!==el("verified") && event.target!==el("confirm")) el("verified").checked=false;
    if(event.target===el("joint") || host.contains(event.target)) el("same").checked=false;
    if(event.target!==el("confirm")) el("confirm").checked=false;
    if(event.target===el("align") || host.contains(event.target)) el("region").checked=false;
    for(const {controls:c} of entries()) for(const k of ["pos","measure","te","unit"]) c[k].disabled=!c.use.checked;
    check();
  };
  form.onsubmit=event=>{
    event.preventDefault();
    const rows=check();
    if (el("start").disabled) return;
    const spec=el("shared").checked ? rows.map(c=>[c.number,c.measure.value,c.te.value,c.unit.value].join("/")).join(",") :
      "independent|"+rows.map(c=>[c.number,c.measure.value].join("/")).join(",");
    const values=["method","pct","it","weight","cg","inner"].map(k=>k!=="method" && el(k).disabled ?
      ({it:6,weight:0.002,cg:5,inner:10})[k] : el(k).value);
    el("confirm").checked=false;
    const joint=el("joint").checked;
    const prefix=joint?["joint",el("beta").value,el("tol").value,temporalControls(el,true,rows.length).model,"same-region"].join("/")+"|":"";
    const options=["echoes",...values,prefix+spec];
    if (el("align").checked && el("region").checked) {
      const read=k=>el(k).disabled ? el(k).defaultValue : el(k).value;
      options.push(["same-region",...["guide","limit","tolerance","minimum","steps",
        "guide-it","guide-cg","guide-inner","guide-weight"].map(read)].join("/"));
    }
    if(!el("verified").disabled && el("verified").checked){
      const value=k=>el(k).disabled?el(k).defaultValue:el(k).value;
      options.push(["maps",el("coils").value,el("field").value,el("units").value,el("sign").value,
        value("origin"),value("offset"),"registered"].join("/"));
    }
    pick([...options,"confirmed"].join(":"));
  };
  el("fields").disabled=!data.control || w.state==="busy" || data.dat.state==="loading" || data.mrd.state==="loading";
  el("stop").hidden=!data.control || job?.state!=="running";
  el("stop").onclick=()=>pick("cancel");
  check();
  if (prior?.series?.token===series.token && JSON.stringify(job)===JSON.stringify(prior?.series?.batch)) return;
  el("result").hidden=job?.state!=="ready";
  el("status").textContent=job ? ({
    running:job.device+" · "+(job.index?"Echo "+job.index+" of "+job.total:"Starting reconstruction…"),
    order:"Check TE, positions and method parameters.",
    budget:"The series exceeds the memory budget. Select fewer echoes or review Compute resources in Server.",
    binding:"Validate a trajectory for each measurement or use a shared file.",
    mismatch:"Echo "+job.index+" has incompatible channels, timing, orientation, geometry or size. Check the series.",
    geometry:"Check that the reviewed scan is included, all echoes share one plane, spacing matches the field of view and the output folder is writable.",
    invalid:"Check the measurement and trajectory at echo "+job.index+". Inspect changed files again.",
    unreliable:"Registration failed at echo "+job.index+". Check the region, reference and contrast, or turn alignment off. No series was saved.",
    maps:"Check map files at echo "+job.index+". Verify grid, hardware channel IDs, normalization, units and sample timing.",
    failed:"Series failed. Check memory, output permissions and the selected settings.",
    ready:(job.joint?"Joint ":"")+job.method+" · "+job.device+" · "+(job.label?"Saved beside the source in "+job.label:"Viewing only")
  })[job.state] : "";
  if(job?.state!=="ready") return;
  function showImage(canvas,pixels) {
    const ctx=canvas.getContext("2d");
    canvas.width=job.sx;canvas.height=job.sy;
    const image=ctx.createImageData(job.sx,job.sy);
    for(let i=0;i<pixels.length/2;i++) {
      const v=parseInt(pixels.slice(2*i,2*i+2),16);
      image.data.set([v,v,v,255],4*i);
    }
    ctx.putImageData(image,0,0);
  }
  showImage(el("image"),job.pixels);
  const shift=job.shifts[job.frame-1];
  el("before").hidden=!shift;
  el("reference").hidden=!job.baseline;
  if(job.baseline) showImage(el("independent"),job.baseline);
  el("mode").textContent=job.joint ? "Joint CG-SENSE / "+job.joint.model+" / β "+job.joint.beta : shift ? "Aligned" : "Original / alignment off";
  if(job.mapSpec){
    const [,coils,mode,unit,sign,origin,offset]=job.mapSpec.replace("/rad/s/","/rad·s⁻¹/").split("/");
    el("mode").textContent+=" · "+(coils==="csv"?"Imported sensitivity maps":"Signal calibration")+
      (mode==="off"?"":" · B₀ "+(mode==="uniform"?offset:mode)+" "+unit+" · sign "+sign+" · sample "+origin);
  }
  el("motion").textContent="";
  if (shift) {
    showImage(el("original"),job.original);
    el("motion").textContent=job.frame===1 ? "Reference echo / no shift" :
      "Shift X "+shift.dx.toFixed(3)+" px, Y "+shift.dy.toFixed(3)+" px. Correlation "+
      shift.before.toFixed(4)+" to "+shift.after.toFixed(4)+" in "+shift.iterations+" ECC steps.";
  }
  el("frame").disabled=!data.control || w.state==="busy";
  el("frame").max=job.times.length;el("frame").value=job.frame;
  el("frame").onchange=()=>pick("frame:"+el("frame").value);
  const shared=job.scale.shared!==false;
  el("curve").hidden=!shared;
  if(!shared) {
    el("caption").textContent="Image "+job.frame+" · Independent gain "+job.scale.gain[job.frame-1].toPrecision(7)+" · Display p"+job.scale.percentile;
    reviewTable(el("metrics"),["Image","16-bit gain"],job.scale.gain.map((g,i)=>[i+1,g.toPrecision(7)]));
    return;
  }
  el("caption").textContent="Echo "+job.frame+" · TE "+job.times[job.frame-1]+" ms · Global gain "+
    job.scale.gain.toPrecision(7)+" · Display p"+job.scale.percentile+" · Whole-image means are descriptive only.";
  drawEchoCurve(el("curve"),job);
  reviewTable(el("metrics"),["Echo","TE (ms)","Mean magnitude","Relative to first"],
    job.times.map((t,i)=>[i+1,t,job.means[i].toPrecision(6),job.means[0]?(job.means[i]/job.means[0]).toFixed(5):"—"]));
}

function drawEchoCurve(canvas,job) {
  const ctx=canvas.getContext("2d"), times=job.times;
  const X=i=>48+554*times[i]/times.at(-1);
  const peak=Math.max(...job.means), Y=i=>173-125*job.means[i]/peak;
  ctx.fillStyle="#102841";ctx.fillRect(0,0,640,210);
  ctx.font="16px system-ui";ctx.fillStyle="white";
  ctx.fillText("Whole-image mean / first echo",15,22);
  ctx.fillText("0",24,177);ctx.fillText("TE (ms)",278,201);
  ctx.fillText(String(times.at(-1)),580,201);
  ctx.fillText((peak/job.means[0]).toFixed(2),5,53);
  ctx.lineWidth=1;ctx.strokeStyle="#7290ad";ctx.beginPath();
  ctx.moveTo(48,38);ctx.lineTo(48,173);ctx.lineTo(610,173);ctx.stroke();
  ctx.strokeStyle="#55ead4";ctx.lineWidth=2;ctx.beginPath();
  times.forEach((_,i)=>ctx.lineTo(X(i),Y(i)));ctx.stroke();
  for(const i of times.keys()) {
    ctx.fillStyle="#55ead4";ctx.beginPath();ctx.arc(X(i),Y(i),3,0,Math.PI*2);ctx.fill();
  }
  const i=job.frame-1;
  ctx.fillStyle="#ffbd72";ctx.beginPath();ctx.arc(X(i),Y(i),6,0,Math.PI*2);ctx.fill();
}

function renderDicom(data,prior) {
  const w=data.workspace, form=byId("dicom-form"), confirm=byId("dcm-confirm");
  const vectors=Array.from({length:9},(_,i)=>"dcm-v"+i);
  if (!prior) {
    vectors.forEach((id,i)=>{
      const label=document.createElement("label"), input=document.createElement("input");
      label.textContent=["Origin","X direction","Y direction"][Math.floor(i/3)]+" "+"LPS"[i%3]+(i<3?" (mm)":"");
      Object.assign(input,{id,type:"number",required:true,step:"any"});
      label.append(input);
      byId("dcm-vectors").append(label);
    });
    form.oninput=e=>{if(e.target!==confirm) confirm.checked=false;};
    form.onsubmit=e=>{
      e.preventDefault();
      const ids=["dcm-x","dcm-y","dcm-thickness","dcm-step",...vectors,"dcm-sequence"];
      pick("dicom:"+ids.map(id=>byId(id).value||"0").join(":")+":verified");
      confirm.checked=false;
    };
    byId("dcm-off").onclick=()=>pick("dicom:off");
  }
  const detected=w.detected, values=detected?.values;
  const review=byId("dcm-review"), panel=byId("dicom-panel");
  for(const type of ["dat","mrd"]) {
    const button=byId(type+"-geometry");
    button.hidden=detected?.source!==(type==="dat"?"Siemens":"MRD");
    button.onclick=()=>{
      review.append(byId("dcm-controls"));
      panel.open=true;
      review.showModal();
    };
  }
  review.onclose=()=>byId("dcm-home").append(byId("dcm-controls"));
  if(!prior || JSON.stringify(prior.detected)!==JSON.stringify(detected) || (prior.dicom && !w.dicom)) {
    form.reset();
    const v=w.dicom || values;
    const fields=[v?.dx,v?.dy,v?.thickness,v?.step,...[v?.position,v?.x,v?.y].flatMap(a=>a||["","",""])];
    ["dcm-x","dcm-y","dcm-thickness","dcm-step",...vectors].forEach((id,i)=>{
      byId(id).value=fields[i]??"";
    });
    byId("dcm-step").parentElement.hidden=values?.volume===false;
    byId("dcm-step").required=!!values?.volume;
    byId("dcm-sequence").value=w.dicom?.sequence || detected?.sequence || "";
  }
  byId("dcm-source").textContent=!values ? "Inspect an acquisition and validate its trajectory or select a group to detect geometry." :
    detected.source+" and reconstruction grid. "+(values.position ?
    "Spacing, extent, first voxel and directions calculated. Verify that image X and Y follow read and phase axes." :
    "Spacing and extent calculated. Check missing position and directions before export.")+
    (detected.sequence ? "" : " Select the scanning sequence.");
  byId("dcm-enable").disabled=!values;
  byId("dicom-fields").disabled=!data.control || w.state==="busy" || !!w.dicom;
  byId("dcm-off").hidden=!w.dicom || !data.control;
  byId("dcm-status").textContent=w.dicom ? "DICOM enabled for the next export only." :
    w.state==="geometry" ? "Check spacing and perpendicular unit directions, then confirm again." : "";
  if (JSON.stringify(w.downloads)!==JSON.stringify(prior?.downloads)) {
    for(const id of ["dcm-links","demo-dcm"]) byId(id).replaceChildren(...w.downloads.slice().reverse().map(d=>{
      const button=document.createElement("button");
      button.type="button";
      button.className="secondary";
      button.textContent="Download "+d.method+" "+d.kind.toUpperCase();
      button.onclick=async()=>{
        button.disabled=true;
        try {
          const response=await fetch("/dicom/"+d.label,{method:"POST",headers:{Authorization:"Bearer "+sessionStorage.getItem("mrireco-session")}});
          if(!response.ok) throw Error();
          const url=URL.createObjectURL(await response.blob()), link=document.createElement("a");
          link.href=url;
          link.download="MRIReco-"+d.method+"."+d.kind;
          link.click();
          setTimeout(()=>URL.revokeObjectURL(url),30000);
        } catch {
          button.textContent="Download unavailable. Check the saved folder or reconnect.";
        } finally {button.disabled=false;}
      };
      return button;
    }));
  }
}

let rawOrders, updateSignal;
function describeSignal(row,index,form,layout,order,fields) {
  const ds=byId("ks-dataset"), space=byId("ks-space"), section=byId("ks-coordinates");
  const csv=row.info===".csv";
  const names={s:"Sample",p:"Profile",z:"Partition",c:"Channel"};
  const permutations=s=>s.length ? [...s].flatMap(c=>permutations(s.replace(c,"")).map(rest=>c+rest)) : [""];
  ds.replaceChildren(...row.datasets.map(d=>new Option(d.label+" / "+d.dims.join(" x ")+" / "+d.type,d.index)));
  if(row.datasets.length>1) ds.insertBefore(new Option("Choose signal array","","",true),ds.firstChild);
  const map=byId("ks-map");
  map.replaceChildren();
  const controls={};
  for(const id of ["units","layout","order","signx","signy","keys"]) {
    const original=byId("trajectory-"+id);
    const label=document.createElement("label");
    label.textContent=original.parentElement.firstChild.textContent;
    const el=original.cloneNode(true);
    el.id="ks-"+id;
    label.append(el);
    map.append(label);
    controls[id]=el;
  }
  byId("ks-pick").onclick=()=>{byId("ks-confirm").checked=false;pick("ktraj");};
  layout.disabled=false;
  layout.value="";
  byId("array-info").textContent="Choose sampling and review the detected axes. For radial or spiral data, attach coordinates to narrow the choices.";
  fields.slice(0,3).forEach(f=>f.readOnly=true);
  function configureAxes(reset) {
    const dims=row.datasets.find(d=>String(d.index)===ds.value)?.dims || [];
    if(reset) space.value="";
    space.disabled=csv || dims.length!==3;
    if(space.disabled) space.value=dims.length===4?"3":"2";
    const labels=space.value==="3" ? (dims.length===4?"spzc":"spz") : (dims.length===3?"spc":"sp");
    order.replaceChildren(new Option("Choose axis order",""));
    if(space.value && labels.length===dims.length)
      for(const perm of permutations(labels)) order.add(new Option([...perm].map(c=>names[c]).join(" / "),perm));
    order.disabled=csv;
    if(csv) order.value=labels;
  }
  configureAxes(true);
  let manual={}, history=[], source;
  function change(next) {
    history.push(manual);
    if(history.length>25) history.shift();
    manual=next;
    byId("ks-confirm").checked=false;
    updateSignal();
  }
  byId("ks-reset").onclick=()=>change({});
  byId("ks-undo").onclick=()=>{
    manual=history.pop()||{};
    byId("ks-confirm").checked=false;
    updateSignal();
  };
  byId("ks-swap").onclick=()=>change({...manual,space:space.value,
    order:order.value.replace(/[sp]/g,k=>k==="s"?"p":"s"),layout:"auto"});
  updateSignal=()=>{
    const w=snapshot.workspace, tr=w.ktraj, cart=layout.value==="cartesian";
    const signal=row.datasets.find(d=>String(d.index)===ds.value);
    const dims=signal?.dims||[];
    if(source!==tr?.id) {
      source=tr?.id;
      manual={space:manual.space,order:manual.order};
      history=[];
      byId("ks-confirm").checked=false;
    }
    const active=layout.value && !cart ? tr : null;
    const xyz=layout.value==="xyz",stack=["stars","spirals"].includes(layout.value);
    const hints={...manual,unit:manual.units,xyz,stack};
    if(xyz || stack) hints.space=stack?"3":"2";
    byId("ks-depth-label").hidden=byId("ks-depth").disabled=!xyz;
    byId("ks-z-label").hidden=!xyz;
    byId("ks-signz").value=manual.signz||"+";
    byId("ks-space-label").firstChild.textContent=xyz?"Signal organization":"Spatial dimensions";
    space.options[1].textContent=xyz?"Readouts without partition axis":"2D";
    if(controls.order.dataset.xyz!==String(xyz)) {
      controls.order.dataset.xyz=String(xyz);
      controls.order.replaceChildren(...permutations(xyz?"xyz":"xy").map(o=>new Option(o.toUpperCase(),o)));
      for(const opt of controls.layout.options) {
        if(/^[dsp]{3}$/.test(opt.value))
          opt.textContent=[...opt.value].map(c=>c==="d"?(xyz?"XYZ":"XY"):names[c]).join(" / ");
      }
    }
    if(!active) delete hints.layout;
    const result=inferMapping(signal,active,hints);
    space.value=hints.space || result.space || (csv || dims.length!==3 ? (dims.length===4?"3":"2") : "");
    configureAxes(false);
    if(xyz || stack) space.disabled=true;
    order.value=manual.order || result.order || (csv ? signal?.hint?.axes : "") || "";
    const vol=space.value==="3";
    controls.units.value=manual.units ?? result.unit;
    controls.layout.value=manual.layout || result.layout;
    controls.keys.value=manual.keys||"";
    controls.order.value=manual.orderXY||(xyz?"xyz":"xy");
    controls.signx.value=manual.signx||"+";
    controls.signy.value=manual.signy||"+";
    byId("ks-swap").disabled=csv || !order.value;
    byId("ks-undo").disabled=!history.length;
    const status=manual.order?"Provided":signal?.hint?.axes?"Read":"Derived";
    const count=result.channels ? result.channels+" channel(s)"+(result.channelAxis?" on axis "+result.channelAxis:"") : "";
    const parts=[order.value?status+" axes / "+order.selectedOptions[0].textContent:"Missing axis order",count];
    if(result.group!=null && result.group!=="") parts.push("Read group "+result.group);
    if(active) parts.push(controls.units.value ? (manual.units?"Provided":"Read")+" units / "+controls.units.value : "Missing units");
    if(result.components===3 && !xyz) parts.push("Choose 3D explicit XYZ to validate these coordinates.");
    else if(result.groupConflict) parts.push("Group counters disagree. Choose a matching trajectory.");
    else if(result.blocked) parts.push("No compatible mapping. Check dimensions and coordinate axes.");
    else if(result.override || result.conflict) parts.push("Check the mapping against conflicting metadata before confirming.");
    else if(result.multiple) parts.push("Specify coordinate dataset numbers below.");
    byId("ks-evidence").textContent=signal ? parts.filter(Boolean).join(" | ") : "Select a signal dataset to review.";
    const describe=o=>[...o].map(k=>names[k]).join("/");
    byId("ks-reasons").textContent="Signal shape "+dims.join(" x ")+
      ". Declared axes: "+(describe(signal?.hint?.axes||"")||"none")+
      ". Compatible signal orders: "+(result.choices.map(describe).join(", ")||"none")+
      ". Changing axes reorders samples and channels. Coordinate units set the spatial scale. Verify direction and polarity independently.";
    const n=c=>dims[order.value.indexOf(c)];
    const valid=!!order.value && !!layout.value && !result.blocked && (cart || (vol===stack && !!controls.units.value && !result.multiple));
    fields[1].min=layout.value==="spiral"?1:2;
    fields[0].value=n("s")||"";
    fields[1].value=n("p")||"";
    fields[2].value=order.value?(n("c")||1):"";
    for(let i=0;i<2;i++) {
      fields[3+i].readOnly=cart;
      if(cart) fields[3+i].value=fields[i].value;
    }
    fields[7].parentElement.firstChild.textContent=vol || xyz?"Z field of view (mm)":"Slice thickness (mm)";
    section.hidden=section.disabled=cart || !layout.value || (vol && !stack);
    byId("ks-pick").disabled=w.state==="busy";
    renderCompanions("ks",w,w.state==="busy" || !snapshot.control);
    byId("ks-catalog").textContent=w.state==="busy"?"Reading the selected file...":tr ?
      tr.format+" "+tr.datasets.map(d=>"#"+d.index+" "+d.label+" ("+d.dims.join(" x ")+")").join(", ") :
      "Choose matching ADC coordinates in MAT, NPY, NPZ, JLD2 or CSV.";
    controls.keys.parentElement.hidden=![".npz",".mat",".jld2"].includes(tr?.format);
    if(controls.keys.parentElement.hidden) controls.keys.value="";
    const issue={
      invalid:"Check the signal dimensions, physical settings and payload. The selected inputs could not be prepared.",
      array_coverage:"Coordinates do not span a volume. Check all three components.",
      array_axes:"Several coordinate orders may fit. Choose the exact axis layout. For flat data specify the fastest index.",
      array_keys:"Enter a dataset number such as #1 for packed coordinates or #1,#2 for separate X and Y.",
      array_nodecount:"Match the number of coordinates to samples times profiles.",
      array_geometry:"The coordinates do not match the selected sampling. Check radial spokes or outward spiral order.",
      array_timing:"Check dwell time against the ADC timestamps.",
      array_scale:"Check coordinate units, field of view and matrix. Each normalized axis must stay within half a cycle per pixel.",
      array_coordinates:"Check for missing, constant or nonfinite coordinates.",
      array_ordering:"Use acquisition order for the indexed coordinate table.",
      unsupported:"This file has no supported numeric coordinates. Check its contents.",
      unavailable:"Choose a readable file with supported numeric arrays."
    }[w.state];
    byId("ks-error").textContent=issue||"";
    byId("ks-prepare").disabled=!valid || !snapshot.control || w.state==="busy" || (!cart && !tr);
    byId("array-preview").textContent=xyz || stack ?
      (xyz?"Use a packed three-component trajectory or indexed XYZ table. Enter matrix Z and total Z field of view. ":
      "Use a repeated planar trajectory and centered Fourier partitions in ascending order. Independent slices are not partitions. ")+
      "Confirm that signal and coordinates share ADC order. "+(xyz?"Validated radial spokes support direct and RSS reconstruction.":"Stacks are available for review.") :
      !cart && layout.value && vol ?
      "For spherical radial data choose 3D explicit XYZ. Stacks require a partition axis." :
      !valid?"Review missing or conflicting settings before preparing the data.":
      cart?"Centered, complete Cartesian grid"+(vol?" with "+n("z")+" partitions":"")+". No trajectory file needed." :
      "Use "+n("s")+" ADC samples per profile in acquisition order. Only a unique trajectory layout is detected automatically.";
  };
  form.oninput=e=>{
    const target=e.target;
    if(target===byId("ks-signz")) return change({...manual,signz:target.value});
    if(target===layout) {
      if(layout.value==="xyz" || ["stars","spirals"].includes(layout.value) || manual.orderXY?.length===3) {
        manual={}; history=[];
      }
    }
    if(target===ds) { manual={}; history=[]; configureAxes(true); }
    if(target===space) return change({...manual,space:space.value,order:""});
    if(target===order) return change({...manual,space:space.value,order:order.value});
    for(const [key,el] of Object.entries(controls)) if(el===target) {
      const next={...manual,[key==="order"?"orderXY":key]:el.value};
      if(key==="keys") { delete next.units; delete next.layout; }
      return change(next);
    }
    if(target!==byId("ks-confirm")) byId("ks-confirm").checked=false;
    updateSignal();
  };
  form.onsubmit=e=>{
    e.preventDefault();
    if(byId("ks-prepare").disabled) return;
    const c=controls;
    pick(["prepare",index,layout.value,order.value,...fields.map(el=>el.value),ds.value,
      c.units.value,c.layout.value,c.order.value+c.signx.value+c.signy.value+(layout.value==="xyz"?byId("ks-signz").value:""),
      c.keys.value,...(layout.value==="xyz"?[byId("ks-depth").value]:[])].join(":"));
  };
  updateSignal();
  byId("array-panel").showModal();
}

function renderCompanions(prefix,w,locked) {
  const box=byId(prefix+"-companions");
  const signature=w.companions.map(c=>c.id).join(",")+":"+locked;
  if(box.dataset.signature===signature) return;
  box.dataset.signature=signature;
  box.hidden=!w.companions.length;
  box.replaceChildren();
  if(box.hidden) return;
  const prompt=document.createElement("p");
  prompt.textContent="Possible coordinates in your selection or beside the acquisition. Verify the recording order and units.";
  box.append(prompt);
  w.companions.forEach((c,i)=>{
    const button=document.createElement("button");
    button.type="button";
    button.className="secondary";
    const shapes=c.datasets.slice(0,3).map(d=>d.type==="table"?"numeric table":d.dims.join(" x "));
    button.textContent="Review source "+(i+1)+" / "+c.format+" / "+(c.legacy?"indexed CSV":shapes.join(", "));
    button.disabled=locked || (prefix==="ks" && c.legacy);
    button.onclick=()=>{
      byId(prefix==="ks"?"ks-confirm":"trajectory-confirm").checked=false;
      pick("companion:"+(prefix==="ks"?"array":snapshot.dat.revision)+":"+(i+1));
    };
    box.append(button);
  });
}
