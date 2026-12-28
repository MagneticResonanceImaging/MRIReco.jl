"use strict";
const byId = id => document.getElementById(id);
// Shared alert component. Keep it in the local bundle for offline sessions.
window.MRIRecoAlert = (() => {
  const dialog = byId("ui-alert");
  const cancel = dialog.querySelector('[value="cancel"]');
  const accept = dialog.querySelector('[value="accept"]');
  const icons = {
    info:"M12 11v6 M12 7h.01 M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0",
    success:"M4 12l5 5L20 6",
    warning:"M12 8v5 M12 17h.01 M10.3 4a2 2 0 0 1 3.4 0l8 14a2 2 0 0 1-1.7 3H4a2 2 0 0 1-1.7-3Z",
    error:"M6 6l12 12M18 6L6 18",
    reset:"M3 11a9 9 0 1 1 2 7M3 4v7h7",
    switch:"M3 7h18l-4-4M21 17H3l4 4",
    stop:"M12 2v10M6 5a9 9 0 1 0 12 0"
  };
  let pending;
  function finish(accepted) {
    if (!pending) return;
    const resolve = pending;
    pending = null;
    dialog.close();
    resolve(accepted);
  }
  dialog.onsubmit = event => {
    event.preventDefault();
    finish(event.submitter === accept);
  };
  dialog.oncancel = event => {
    event.preventDefault();
    finish(false);
  };
  function show(icon, message, {detail="", action="OK", back=""} = {}) {
    if (pending) return Promise.resolve(false);
    const kind = Object.hasOwn(icons,icon) ? icon : "info";
    dialog.dataset.icon = kind;
    dialog.querySelector("path").setAttribute("d", icons[kind]);
    byId("alert-heading").textContent = message;
    byId("alert-detail").textContent = detail;
    byId("alert-detail").hidden = !detail;
    cancel.hidden = !back;
    cancel.textContent = back;
    accept.textContent = action;
    return new Promise(resolve => {
      pending = resolve;
      dialog.showModal();
      (back ? cancel : accept).focus();
    });
  }
  return Object.freeze({show, dismiss:() => finish(false)});
})();
const key = "mrireco-session";
const ticket = /^#[0-9a-f]{64}$/.test(location.hash) ? location.hash.slice(1) : "";
if (ticket) history.replaceState(null, "", "/");
byId("address").textContent = location.host;
let pendingMethod=null;
let socket, snapshot, timer, retry, stopped = false, failures = 0;

function message(state, title, intro) {
  if (byId("connection").textContent !== state) byId("connection").textContent = state;
  byId("connection").classList.toggle("online", state === "Connected");
  byId("title").textContent = title;
  byId("intro").textContent = intro;
  const connected = state === "Connected";
  if (!connected || !snapshot?.control) MRIRecoAlert.dismiss();
  byId("guide").disabled = !connected || !snapshot?.control;
  byId("workflow").disabled = byId("guide").disabled;
  if (!connected) {
    for (const id of ["run","control","stop","demo-start","dismiss"]) byId(id).disabled = true;
  }
  const notice = connected ? (snapshot.control ? "" : title + ". " + intro) : title + ". " + intro;
  if (byId("notice").textContent !== notice) byId("notice").textContent = notice;
  byId("notice").hidden = !notice;
}

function send(action) {
  if (socket?.readyState === WebSocket.OPEN) socket.send(action);
}

const stageNames = {
  loading:"Load the Julia reconstruction engine",
  validate:"Check the selected MRD group",
  coordinates:"Verify ADC order, scale and signal columns",
  cuda:"Initialize CUDA on the GPU",
  fallback:"GPU run failed. Retry on CPU",
  density:"Estimate sampling density from all coordinates",
  adjoint:"Apply the density-weighted adjoint NUFFT",
  placement:"Place samples on the encoded grid",
  array:"Simulate eight receiver channels",
  combine:"Combine magnitudes with RSS",
  maps:"Estimate and check coil sensitivities",
  phantom:"Build the asymmetric phantom",
  sampling:"Sample Cartesian k-space",
  direct:"Run direct reconstruction",
  display:"Prepare the viewer"
};

const sidebar = byId("sidebar");
const compact = matchMedia("(max-width: 900px)");
let desktopOpen = sessionStorage.getItem("mrireco-sidebar") !== "closed";
function setSidebar(open, remember = false) {
  if (sidebar.open) sidebar.close();
  if (open) {
    if (compact.matches) sidebar.showModal();
    else sidebar.open = true;
  }
  if (!compact.matches && remember) {
    desktopOpen = open;
    sessionStorage.setItem("mrireco-sidebar", open ? "open" : "closed");
  }
  const button = byId("toggle");
  button.setAttribute("aria-expanded",String(open));
  button.title = open ? "Close sidebar" : "Open sidebar";
  button.setAttribute("aria-label",button.title);
}
byId("toggle").onclick = () => setSidebar(!sidebar.open,true);
byId("collapse").onclick = () => { setSidebar(false,true); byId("toggle").focus(); };
sidebar.oncancel = event => { event.preventDefault(); setSidebar(false); };
compact.onchange = () => setSidebar(!compact.matches && desktopOpen);
setSidebar(!compact.matches && desktopOpen);

let plane = null;
const canvas = byId("magnitude");
function paint() {
  if (!plane) return;
  const phase = plane.mode === "phase";
  const center = byId("center").valueAsNumber / 100;
  const width = byId("width").valueAsNumber / 100;
  const lower = center - width/2;
  const crop = byId("crop").checked;
  const [nx,ny] = plane.dims;
  const mx = crop ? Math.floor(nx/8) : 0, my = crop ? Math.floor(ny/8) : 0;
  const w = canvas.width = nx-2*mx;
  const h = canvas.height = ny-2*my;
  const ctx = canvas.getContext("2d");
  const frame = ctx.createImageData(w,h);
  for (let y=0; y<h; y++) for (let x=0; x<w; x++) {
    const code = plane.values[(y+my)*nx + x+mx];
    const value = phase ? (code-1)/65534 : code/65535;
    const t = Math.min(1, Math.max(0, (value-lower)/width));
    const i = 4*(y*w+x);
    if (!phase) frame.data.fill(Math.round(t*255),i,i+3);
    else if (code) {
      const f = Math.abs(2*t-1);
      frame.data[i] = 247 - f*(t<0.5 ? 213 : 51);
      frame.data[i+1] = 249 - f*(t<0.5 ? 164 : 192);
      frame.data[i+2] = 250 - f*(t<0.5 ? 49 : 212);
    }
    frame.data[i+3] = 255;
  }
  ctx.putImageData(frame,0,0);
  const units = value => phase ? ((value-.5)*2*Math.PI).toFixed(2)+" rad" : Math.round(value*100)+"%";
  byId("low").textContent = units(lower);
  byId("high").textContent = units(lower+width);
  byId("center-value").textContent = units(center);
  byId("width-value").textContent = phase ? (width*2*Math.PI).toFixed(2)+" rad" : units(width);
  byId("legend").classList.toggle("phase",phase);
  byId("visible-size").textContent = (crop ? "Cropped · " : "Full · ")+w+" × "+h;
  canvas.setAttribute("aria-label",(plane.coils ? byId("demo-state").textContent+", " : plane.file ? "MRD "+plane.mode+", " : "Synthetic "+plane.mode+(snapshot.demo.lab?.spacing?", echo ":", slice ")+plane.slice+" of 5, ")+byId("visible-size").textContent);
}
function resetWindow() {
  byId("center").value = 50;
  byId("width").value = 100;
  byId("crop").checked = false;
}
function view(slice, mode) {
  if (!plane || !Number.isInteger(slice) || slice<1 || slice>plane.planes) return;
  send("view:"+snapshot.demo.id+":"+slice+":"+mode);
}
// File planes are packed as one z stack per representation, starting with RSS.
function spatialSlice(z) {
  if (!Number.isInteger(z) || z<1 || z>plane.depth) return;
  view(plane.slice-plane.z+z,plane.mode);
}
byId("slice").onchange = event => {
  const value = event.target.valueAsNumber;
  event.target.value = plane.z;
  spatialSlice(value);
};
byId("prev-slice").onclick = () => spatialSlice(plane.z-1);
byId("next-slice").onclick = () => spatialSlice(plane.z+1);
for (const mode of ["phase","magnitude"]) {
  byId("show-"+mode).onclick = () => view(plane.slice,mode);
}
for (const id of ["center","width","crop"]) byId(id).oninput = paint;
byId("reset-view").onclick = () => {
  resetWindow();
  paint();
  view(Math.ceil(plane.depth/2),"magnitude");
};
byId("recipe-button").onclick = () => {
  byId("copy-status").textContent = "";
  byId("recipe-panel").showModal();
};
byId("copy-recipe").onclick = async () => {
  try {
    await navigator.clipboard.writeText(byId("recipe").value);
    byId("copy-status").textContent = "Recipe copied";
  } catch {
    byId("recipe").select();
    byId("copy-status").textContent = "Text selected. Press Ctrl+C or Command+C to copy.";
  }
};
byId("save-recipe").onclick = () => {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([byId("recipe").value],{type:"text/plain"}));
  a.download = "phantom.jl";
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href),1000);
};

const receiver = byId("coil-channel"), mapSource = byId("map-source");
byId("coil-start").onclick = () => byId("coil-panel").showModal();
byId("coil-run").onclick = () => send("coils:"+snapshot.demo.id);
byId("import-run").onclick = () => send("calibration:"+snapshot.demo.id);
function chooseCoil(block) {
  if (!plane?.coils) return;
  if (plane.file) {
    const column = block ? Number(receiver.value) : 0;
    view(plane.z+column*plane.depth,column ? plane.mode : "magnitude");
    return;
  }
  const index = block ? 1+(block-1)*plane.coils.count+Number(receiver.value) : 1;
  view(index,block ? plane.mode : "magnitude");
}
byId("coil-rss").onclick = () => chooseCoil(0);
byId("coil-image").onclick = () => chooseCoil(1);
byId("coil-map").onclick = mapSource.onchange = () => chooseCoil(Number(mapSource.value));
receiver.onchange = () => chooseCoil(plane.file || plane.slice<=1+plane.coils.count ? 1 : Number(mapSource.value));

function renderCoils({slice,mode,coils,file,depth,z}) {
  const column = Math.floor((slice-1)/depth);
  const block = file ? Math.min(column,1) : Math.ceil((slice-1)/coils.count);
  const channel = file ? column : (slice-2)%coils.count+1;
  if (block) receiver.value = String(channel);
  if (block>=2) mapSource.value = String(block);
  byId("map-label").hidden = block<2;
  byId("show-phase").disabled = !block;
  for (const [i,id] of ["coil-rss","coil-image","coil-map"].entries())
    byId(id).setAttribute("aria-pressed",String(i===Math.min(block,2)));
  const title = !block ? "RSS magnitude" : block===1 ? "Channel "+channel+" "+mode :
    (block===2 ? "Estimated" : coils.imported ? "Imported" : "Reference")+" sensitivity "+channel+" / "+mode;
  byId("demo-state").textContent = title;
  byId("footer-view").textContent = depth>1 ? title+" / Slice "+z+" of "+depth : title;
  if (file) {
    byId("coil-note").textContent = block ?
      "Channel numbers follow the recorded signal columns. Physical receiver labels may differ." :
      "Root sum of squares combines all "+coils.count+" channels. Select a receiver to inspect its magnitude and phase.";
    byId("viewer-hint").textContent = mode==="phase" ? "Phase in radians. Near-zero signal is masked." :
      "All channels and slices use the same RSS peak. Axes follow the encoded grid.";
    return;
  }
  byId("coil-note").textContent = [
    "Root sum of squares combines all eight channels. RSS has no phase. Select a receiver to see its contribution.",
    "Compare receivers at the same brightness scale. Choose Sensitivity to inspect their spatial response.",
    "Estimated from smoothed coil images. Black marks weak signal below 1% of peak smoothed RSS. Phase includes the object phase.",
    coils.imported ? "Imported map passed grid, channel, support and signal consistency checks." :
      "Known synthetic sensitivity extends beyond the phantom. The estimate is reliable only where there is signal."
  ][block];
  byId("viewer-hint").textContent = mode==="phase" ? "Phase in radians. Black masks near-zero values." :
    block>=2 ? "Sensitivity magnitude uses a fixed scale from 0 to 1." : "All receiver images share the RSS peak as 100%.";
}
function displayResult(d) {
  const ready = d.state === "ready" && !!d.view;
  byId("viewer").hidden = byId("image-caption").hidden = !ready;
  byId("coil-tools").hidden = !ready || !d.coils;
  if (!ready) {
    byId("show-phase").disabled = false;
    plane = null;
    canvas.width = canvas.height = 128;
    canvas.setAttribute("aria-label","Waiting for image");
    byId("run-details").textContent = "";
    byId("recipe-panel").close();
    byId("recipe").value = "";
    byId("summary").open = false;
    byId("viewer-hint").textContent = d.state === "running" ? "Julia may take a few minutes to compile on the first run." :
      d.state === "failed" ? (d.coils?.imported ? "Check practice.coil.h5, the channel order, grid and map support. Return to practice to try the built-in reference." : d.file ? "Return to reconstruction and inspect the source again. Check that the file is unchanged and contains signal." : "Check the Julia terminal, then retry.") : "";
    byId("footer-view").textContent = d.state === "idle" ? "Guided practice" : d.file?.spiral ? "Spiral" : d.file?.radial ? "Radial / UTE" : d.file ? "Cartesian MRD" : d.coils ? "Coil practice" : "Cartesian phantom";
    return;
  }
  if (d.info) {
    if (d.coils) {
      receiver.replaceChildren(...Array.from({length:d.coils.count},(_,i)=>new Option("Channel "+(i+1),String(i+1))));
      mapSource.value = "2";
      mapSource.options[1].textContent = d.coils.imported ? "Imported" : "Known reference";
    }
    byId("recipe-button").hidden = !!d.file || !!d.coils;
    byId("coil-map").hidden = !!d.file;
    document.querySelector(".slice-nav").hidden = d.file ? d.file.depth===1 : !!d.coils;
    byId("recipe").value = d.info.recipe;
    const device = backend(d);
    byId("run-details").textContent = d.coils && !d.file ?
      d.info.versions+" / "+device+" direct / 8 channels / 4 smoothing passes / 1% cutoff / 13 MiB array budget" :
      d.file?.siemens3d ? d.info.versions+" / "+device+" / Siemens "+d.file.family+" 3D / "+(d.file.channels>1?"RSS":"Direct")+
        (d.file.zerofill?" / Zero filled":"")+" / Check local output settings" :
      (d.file?.spiral3d || d.file?.radial3d) ? d.info.versions+" / "+device+" adjoint NUFFT / 2x oversampling / Kernel size 3 / "+(d.file.spiral3d?"Iterative density (10 steps)":"Spherical shell weights")+" / "+
      (d.file.channels>1?"RSS":"Direct")+" / Estimated buffers "+fileSize(d.file.bytes)+" / Check local output settings" :
      d.file?.radial ?
      d.info.versions+" / "+device+" adjoint NUFFT / MRIReco sampling density / Circular FOV / "+
      d.file.source+" coordinates / "+d.file.profiles+(d.file.spiral?" interleaves":" spokes")+" × "+d.file.samples+" ADC points / "+
      (d.file.variable ? "Variable" : "Uniform")+" Δk / "+d.file.channels+" recorded channels"+
      (d.file.channels>1 ? " / RSS" : "") :
      d.file ?
      d.info.versions+" / "+device+" direct / ComplexF32 / Encoded grid "+[...d.file.dims,d.file.depth].join(" x ")+
      " / Recorded columns "+d.file.channels+" / Readout center (zero-based) "+d.file.centers[0]+
      (d.file.channels>1 ? " / RSS after direct reconstruction" : "")+
      " / Slice, contrast, repetition (zero-based) "+d.file.key.join(", ") :
      d.info.versions + " · 128 × 128 × 5 · "+device+" direct · ComplexF32 · 200 × 200 mm field of view · Fully sampled · No noise added.";
    resetWindow();
  }
  if (!d.pixels) return;
  const [slice,mode] = d.view;
  const dims = d.file?.dims || [128,128];
  const values = new Uint16Array(dims[0]*dims[1]);
  for (let i=0;i<values.length;i++) values[i]=parseInt(d.pixels.slice(i*4,i*4+4),16);
  const depth = d.file?.depth || (d.coils ? 1 : 5);
  const z = 1+(slice-1)%depth;
  const planes = depth*(d.coils ? 1+(d.file ? 1 : 3)*d.coils.count : 1);
  plane = {slice,mode,values,dims,file:d.file,coils:d.coils,depth,z,planes};
  byId("slice").value = z;
  byId("slice").max = depth;
  byId("frame-label").textContent=d.lab?.spacing?"Echo":"Slice";
  byId("slice-count").textContent = "of "+depth+(d.lab?.spacing?" · TE "+z*d.lab.spacing+" ms":"");
  byId("prev-slice").disabled = z === 1;
  byId("next-slice").disabled = z === depth;
  for (const name of ["phase","magnitude"]) byId("show-"+name).setAttribute("aria-pressed",String(name===mode));
  byId("demo-state").textContent = mode==="phase" ? "Phase image ready" : "Magnitude image ready";
  byId("viewer-hint").textContent = mode==="phase" ? "Blue and red show phase in radians. Black masks near-zero signal." :
    d.file ? "Brightness is relative to this image peak. Axes follow the encoded matrix, without anatomical reorientation." :
    "Brightness shows signal relative to the peak across all five slices.";
  byId("footer-view").textContent = d.file?.spiral ? "Spiral / "+mode : d.file?.radial ? "Radial / "+mode : d.file ? "MRD / "+mode : (d.lab?.spacing?"Echo ":"Slice ")+slice+" of 5 · "+mode;
  if (d.coils) renderCoils(plane);
  paint();
}

function drawPlane(hex) {
  const ctx = byId("magnitude").getContext("2d");
  const frame = ctx.createImageData(128,128);
  for (let i=0; i<hex.length; i+=2) {
    const value = parseInt(hex.slice(i,i+2),16);
    frame.data.fill(value,2*i,2*i+3);
    frame.data[2*i+3] = 255;
  }
  ctx.putImageData(frame,0,0);
}

let practice = false;
function showSpace() {
  const running = snapshot.demo.state!=="idle";
  mpr.sync(snapshot.demo);
  byId("mpr-jump").hidden=byId("mpr-help").hidden=!mpr.active;
  byId("spaces").hidden = byId("switch-space").hidden = running;
  byId("workspace").hidden = running || practice;
  byId("lab-open").hidden = !practice || !!snapshot.demo.file || !!snapshot.demo.coils;
  byId("lab-open").disabled = !snapshot.control || snapshot.demo.state==="running" || snapshot.mrd.state==="loading" || snapshot.dat.state==="loading";
  byId("g3s-open").hidden=!practice || running;
  byId("g3s-open").disabled=byId("lab-open").disabled;
  byId("g3r-open").hidden=!practice || running;
  byId("g3r-open").disabled=byId("lab-open").disabled;
  byId("workflow").hidden = byId("guide").hidden = running || !practice || mpr.active;
  byId("coil-start").hidden = running || !practice;
  byId("mrd-open").hidden = running || !practice;
  byId("volume-space").hidden=!practice || running;
  byId("nav-dat").hidden = !practice;
  byId("nav-dat").disabled = byId("dat-open").disabled;
  byId("help-title").textContent = mpr.active ? "3D viewer help" : practice ? "Practice guide" : "Reconstruction help";
  if (running) return;
  byId("demo-start").hidden = !practice;
  byId("mode").textContent = byId("footer-view").textContent = practice ? "Guided practice" : "Reconstruction";
  byId("source-type").textContent = practice ? "Synthetic data" : "Local files";
  byId("sidebar-title").textContent = "Workspace";
  byId("real-space").setAttribute("aria-pressed",String(!practice && !mpr.active));
  byId("volume-space").setAttribute("aria-pressed",String(mpr.active));
  if(mpr.active) {
    byId("footer-view").textContent="3D viewer demo";
    document.querySelector(".skip").hash="mpr-title";
  }
  byId("practice-space").setAttribute("aria-pressed",String(practice));
  byId("switch-space").textContent = practice ? "Back to reconstruction" : "Open practice";
  document.querySelector(".skip").hash = mpr.active ? "mpr-title" : practice ? "lesson-title" : "workspace-title";
  byId("workspace-note").textContent = "Choose a signal file, select it together with its trajectory, or review a folder. Formats are checked by content.";
}
function switchSpace(value) {
  mpr.close();
  if (compact.matches && sidebar.open) setSidebar(false);
  practice = value;
  showSpace();
  showMRD(snapshot.mrd,null,snapshot.control);
  byId(practice ? "lesson-title" : "workspace-title")?.focus();
}
byId("volume-space").onclick = byId("mpr-open").onclick = () => openVolume();
function openVolume(saved=null) {
  if(compact.matches && sidebar.open) setSidebar(false);
  const training=snapshot.demo.state==="idle";
  if(training && !practice) return;
  byId("mpr-title").textContent=training?"3D viewer demo":"3D reconstruction";
  byId("mpr-back").textContent=training?"Back to guided practice":"Back to reconstruction";
  mpr.open(snapshot.demo,snapshot.sense,saved);
  showSpace();
  byId("mpr-title").focus();
};
byId("mpr-back").onclick = () => {
  mpr.close();
  showSpace();
  byId(snapshot.demo.state==="idle" ? "volume-space" : "mpr-open").focus();
};
byId("real-space").onclick = () => switchSpace(false);
byId("practice-space").onclick = () => switchSpace(true);
byId("switch-space").onclick = () => switchSpace(!practice);
byId("nav-dat").onclick = () => {
  if (compact.matches && sidebar.open) setSidebar(false);
  byId("dat-open").click();
};

function showDemo(d, previous, control) {
  if (d.state!=="idle") practice = !d.file || d.file.example;
  const active = d.state !== "idle", busy = d.state === "running", ready = d.state === "ready";
  byId("demo-start").disabled = !control || busy;
  byId("coil-start").hidden = active;
  byId("coil-import").hidden = !snapshot.mrd.enabled || snapshot.mrd.scoped;
  byId("coil-start").disabled = byId("coil-run").disabled = byId("import-run").disabled =
    !control || active || snapshot.mrd.state==="loading";
  if (active) byId("coil-panel").close();
  byId("dismiss").disabled = !control;
  if (previous?.id === d.id && previous.state === d.state && previous.events.length === d.events.length && !d.pixels) return;
  byId("demo").hidden = !active;
  byId("file-start").hidden = active;
  byId("demo-start").hidden = !!d.file || !!d.coils;
  byId("demo-title").textContent = d.file?.spiral ? "Spiral reconstruction" : d.file?.radial ? "Radial reconstruction" : d.file && d.coils ? "Multichannel Cartesian reconstruction" : d.coils ? "Receiver coils" : "Cartesian reconstruction";
  byId("source-type").textContent = d.file?.dat ? "Local Siemens .dat" : d.file && !d.file.example ? "Local MRD" : "Synthetic data";
  byId("dimensions").textContent = d.file ?
    (d.file.depth>1 ? [...d.file.dims,d.file.depth] : d.file.dims).join(" \u00d7 ")+
    " \u00b7 "+d.file.channels+(d.file.channels===1 ? " channel" : " channels")+(d.file.radial ? " · "+d.file.profiles+(d.file.spiral?" interleaves":" spokes")+" · Circular FOV" : " \u00b7 Fully sampled") : d.coils ? "128 \u00d7 128 pixels \u00b7 8 channels \u00b7 Fully sampled" : (d.file?.dims || [128,128]).join(" × ")+" pixels · One channel · Fully sampled";
  if(d.file?.siemens3d) {
    const f=d.file;
    byId("demo-title").textContent="Siemens 3D reconstruction";
    byId("dimensions").textContent=[...f.dims,f.depth].join(" x ")+" / "+f.channels+" channels / "+f.family+
      " / "+f.profiles+" acquired profiles"+(f.zerofill?" / Zero filled":"");
  }
  if(d.file?.spiral3d) {
    const f=d.file;
    byId("demo-title").textContent="3D spiral reconstruction";
    byId("dimensions").textContent=[...f.dims,f.depth].join(" x ")+" / "+f.channels+" channel(s) / "+
      f.mode+" / "+f.profiles+" arms / "+f.samples+" samples per arm"+(f.example?" / noise "+f.noise+"% / seed "+f.seed:"");
  }
  if(d.file?.radial3d) {
    byId("demo-title").textContent="3D radial reconstruction";
    byId("dimensions").textContent=[...d.file.dims,d.file.depth].join(" x ")+" / "+d.file.channels+" channel(s) / "+
      d.file.profiles+" spokes / "+d.file.samples+" ADC points each / "+(d.file.mode==="out"?"center out":"full spokes");
  }
  if(d.lab) {
    byId("demo-title").textContent=labNames[d.lab.family]+" reconstruction";
    byId("dimensions").textContent="128 x 128 pixels / One channel / "+labSummary(d.lab);
  }
  byId("workflow").hidden = active;
  byId("run-nav").hidden = !active;
  byId("sidebar-title").textContent = active ? "Run progress" : "Guided practice";
  byId("guide").hidden = active;
  document.querySelector(".skip").hash = active ? "demo-title" : "lesson-title";
  byId("mode").textContent = d.file?.siemens3d ? "Siemens 3D" : d.file?.spiral3d ? "3D spiral" : d.file?.radial3d ? "3D radial" : d.file?.spiral ? "Spiral" : d.file?.radial ? "Radial / UTE" : d.file ? "MRD reconstruction" : d.coils ? "Coil practice" : active ? "Phantom reconstruction" : "Guided practice";
  byId("demo-start").textContent = busy ? "Running…" : ready ? "Run again" : active ? "Retry reconstruction" : "Reconstruct Cartesian phantom";
  byId("dismiss").textContent = (busy ? "Stop and return to " : "Return to ")+(practice ? "practice" : "reconstruction");
  byId("busy").hidden = !busy;
  byId("magnitude").hidden = !ready;
  byId("waiting").hidden = ready;
  byId("waiting").textContent = busy ? "Waiting for the image" : "No image available";
  if (d.pixels && !d.view) drawPlane(d.pixels);
  else if (!ready) byId("magnitude").getContext("2d").clearRect(0,0,128,128);
  const stageText=key=>d.lab && key==="sampling" ? "Simulate "+labNames[d.lab.family]+" sampling" :
    d.lab && key==="coordinates" ? "Encode the phantom along the trajectory" : stageNames[key];
  byId("demo-state").textContent = !active ? "" : busy ? stageText(d.events.at(-1)) : ready ? "Magnitude image ready" : "Reconstruction failed";
  byId("stages").replaceChildren(...d.events.map((event,i) => {
    const li = document.createElement("li");
    li.textContent = stageText(event);
    li.classList.toggle("done",ready || i < d.events.length-1);
    return li;
  }));
  byId("demo-hint").textContent = busy ? "Julia may take a few minutes to compile on the first run. You can still open Help or Server." :
    (d.file?.spiral3d || d.file?.radial3d) && d.file.example ? "Open 3D viewer. Use Compare to switch between the reconstruction and its source." :
    d.file && d.coils ? "Compare the combined RSS image with a channel at the same slice." :
    d.coils ? "Start with RSS, inspect one channel, then compare sensitivity maps." :
    d.file ? "Return to the workspace to clear the selection and image." :
    ready ? "On the middle magnitude slice, look for a small bright marker at the upper left and a larger disk at the lower right." :
    "Check the Julia terminal and package installation, then retry.";
  displayResult(d);
  if(d.lab) byId("footer-view").textContent=labNames[d.lab.family];
  if(d.lab && ready) {
    byId("demo-hint").textContent=labTips[d.lab.family];
    const device=d.events.includes("cuda") && !d.events.includes("fallback") ? "CUDA" : "CPU";
    const method=["radial","spiral"].includes(d.lab.family) ? "density-weighted adjoint NUFFT" : "zero-filled direct FFT";
    if(d.info) byId("run-details").textContent=d.info.versions+" / "+device+" "+method+(d.lab.spacing?" / One slice":" / Five slices")+" / 200 x 200 mm / "+labSummary(d.lab);
  }
  if (active && previous?.id !== d.id) byId("demo-title").focus();
  if (!active && previous && previous.state !== "idle") byId("demo-start").focus();
}
byId("demo-start").onclick = () => {
  byId("demo-start").disabled = true;
  runSampling(snapshot.demo.lab);
};
byId("dismiss").onclick = () => send("dismiss:" + snapshot.demo.id);

const fileErrors = {
  limits:"This file is empty or exceeds the inspection limits. Choose a smaller acquisition (up to 128 MiB).",
  storage:"This layout uses links, filters or external storage. Choose a self-contained, uncompressed MRD.",
  encoding:"Select a file with a single encoding.",
  profiles:"The recorded sample, channel or trajectory counts are inconsistent. Check the acquisition export.",
  folder:"The input folder is unavailable. Check its location and refresh the list.",
  count:"Choose a smaller folder with at most 100 MRD candidates.",
  changed:"This file changed or became unavailable. Refresh the list and select it again.",
  worker:"The inspection worker stopped. Check the Julia environment and try again.",
  format:"No supported ISMRMRD acquisition was found. A .mrd, .h5 or .hdf5 file must contain HDF5 acquisition data and an XML header."
};
const fileSize = size => size < 1024 ? size+" B" :
  size < 1048576 ? (size/1024).toFixed(1)+" KiB" : (size/1048576).toFixed(2)+" MiB";
function inspectAction(action) {
  if (snapshot?.control && snapshot.mrd) send("mrd:"+snapshot.mrd.revision+":"+action);
}
const picker = byId("mrd-source");
byId("mrd-open").onclick = () => {
  byId("mrd-panel").showModal();
  if (!practice && snapshot.mrd.enabled && !snapshot.mrd.files.length) inspectAction("refresh");
};
byId("file-start").onclick = byId("mrd-open").onclick;
byId("file-run").onclick = () => inspectAction("reconstruct");
const fileBlocks = {
  partial:"This grid is incomplete. Select a fully sampled group.",
  channels:"The viewer supports up to 64 recorded channels.",
  budget:"The estimated inspection and reconstruction buffers exceed 512 MiB. Choose a smaller group or file.",
  trajectory:"Direct reconstruction requires Cartesian sampling.",
  size:"Use an encoded matrix with 2 to 1024 samples on each axis."
};
byId("mrd-refresh").onclick = () => inspectAction("refresh");
byId("mrd-load").onclick = () => inspectAction(picker.value);
byId("mrd-clear").onclick = () => inspectAction("clear");
picker.onchange = () => {
  if (snapshot.mrd.selected) {
    byId("mrd-load").disabled = true;
    byId("mrd-report").hidden = true;
    inspectAction("clear");
  }
};
const groupPicker = byId("prep-group");
const problems = {
  empty:"No image profiles remain after separating the flagged records.",
  many:"More than 256 groups were found. Choose a smaller acquisition.",
  mask:"The recorded channel mask disagrees with the number of signal columns.",
  mixed:"This group mixes measurements, counters, channels or trajectory dimensions. Choose a consistent group.",
  discard:"The recorded edge discards leave no samples in a profile.",
  center:"A readout center lies outside the retained samples. Check the acquisition header.",
  nodes:"Cartesian profiles with explicit nodes need trajectory validation.",
  bounds:"A readout or phase index falls outside the encoded matrix.",
  duplicate:"Multiple profiles share a Cartesian line. Check for repeated acquisitions."
};
function showPreparation(m) {
  const {counts,options,problem}=m.summary.preparation;
  byId("prep-counts").textContent = m.summary.profiles+" total \u00b7 "+counts.image+" image \u00b7 "+
    counts.noise+" noise \u00b7 "+counts.reference+" reference \u00b7 "+counts.auxiliary+" other excluded";
  groupPicker.replaceChildren(...options.map(({key,count},i)=>new Option(
    "Slice "+key[0]+" / Contrast "+key[1]+" / Rep "+key[2]+" ("+count+")",String(i+1))));
  if (m.prepared) groupPicker.value=String(m.prepared);
  if (!options.length) groupPicker.add(new Option("No selectable group",""));
  const preview = () => {
    const option = options[Number(groupPicker.value)-1];
    const issue = problem || option?.problem;
    showVolumeReview(m.summary,Number(groupPicker.value)-1);
    const box = byId("prep-preview");
    box.dataset.blocked=String(!!issue);
    byId("prep-state").textContent = issue ? "Check input" : m.prepared ? "Prepared" : "Preview";
    byId("prep-apply").hidden = !!issue || !!m.prepared;
    byId("prep-undo").hidden = !m.prepared;
    byId("file-run").hidden = !m.prepared || !!issue || !!option?.block;
    const multi = option?.preview?.channels>1;
    byId("file-run").textContent = multi ? "Reconstruct with RSS" : "Reconstruct selected image";
    const method = multi ? "direct reconstruction with RSS" : "direct reconstruction";
    byId("file-capability").textContent = issue ? "" : fileBlocks[option.block] ||
      (m.prepared ? "Ready for "+method+". All paired tabs can see the result." :
        "Prepare this group for "+method+" on the full encoded grid.")+
      (option?.buffers ? " Estimated combined buffers "+fileSize(option.buffers+m.summary.working)+"." : "");
    if(m.summary.volume && m.summary.kind!=="cartesian") {
      byId("file-capability").textContent="Direct reconstruction requires validated radial spokes. Other paths are available for review.";
      byId("prep-apply").hidden=true;
    }
    if (issue) {
      box.textContent=problems[issue];
      return;
    }
    const v=option.preview;
    const span=a=>a[0]===a[1]?a[0]:a.join("\u2013");
    const sampling = m.summary.kind!=="cartesian" ? (m.summary.volume?"See 3D sampling review":"Trajectory validation pending") :
      v.complete ? "Full Cartesian grid" : "Partial Cartesian grid";
    box.textContent=m.summary.profiles+" \u2192 "+option.count+" profiles \u00b7 "+span(v.widths)+
      " samples each \u00b7 "+v.channels+" channel(s)\n"+sampling+" \u00b7 Center index "+span(v.centers)+
      " (zero-based)\n"+v.trimmed+" edge samples skipped \u00b7 "+v.reversed+" reversed readouts \u00b7 "+
      v.combined+" shared calibration lines kept";
  };
  groupPicker.onchange=preview;
  preview();
}
byId("prep-apply").onclick=()=>inspectAction("prepare-"+groupPicker.value);
byId("prep-undo").onclick=()=>inspectAction("undo");

function showMRD(m, previous, control) {
  if (!m) return;
  const loading = m.state==="loading";
  // A paired tab may be inspecting the other workspace's source.
  if (m.selected && (m.selected==="example")!==practice)
    m = {...m,summary:null,error:null,selected:"",state:loading ? "loading" : "idle"};
  byId("mrd-refresh").hidden = practice || m.scoped;
  byId("mrd-open").disabled = snapshot.demo.state!=="idle";
  if (loading) byId("demo-start").disabled = true;
  if (snapshot.demo.state!=="idle") byId("mrd-panel").close();
  picker.disabled = byId("mrd-load").disabled = loading || !control || (!practice && !m.files.length);
  byId("mrd-refresh").disabled = !control || loading || !m.enabled;
  byId("mrd-clear").disabled = !control;
  if (m.summary) {
    byId("prep-group").disabled = !control || !!m.prepared || !m.summary.preparation.options.length;
    byId("prep-apply").disabled = byId("prep-undo").disabled = byId("file-run").disabled = !control;
  }
  if (previous?.revision===m.revision && previous.state===m.state) return;
  const options = practice ? [new Option("Built-in Cartesian example","example")] : [];
  if (!practice) m.files.forEach((f,i) => options.push(new Option("File "+(i+1)+" · "+f.extension+" · "+fileSize(f.bytes),f.id)));
  const selected = m.selected || (!previous?.files.length && m.files.length ? m.files[0].id : picker.value);
  if (!options.length) options.push(new Option("No local MRD files",""));
  picker.replaceChildren(...options);
  picker.value = options.some(o=>o.value===selected) ? selected : options[0].value;
  byId("mrd-note").textContent = practice ? "Synthetic Cartesian data generated locally for practice." : m.enabled ?
    m.files.length+" local candidates · .mrd, .h5, .hdf5 · Names hidden for privacy. Use the workspace to review acquisition order." :
    "To inspect local files, choose Select file in Reconstruction.";
  byId("mrd-clear").hidden = m.state==="idle";
  byId("mrd-clear").textContent = loading ? "Cancel inspection" : "Clear inspection";
  byId("mrd-progress").hidden = !loading;
  byId("mrd-status").dataset.state = m.state;
  byId("mrd-status").textContent = loading ? "Reading the acquisition locally. The first inspection can take a moment." :
    m.error ? fileErrors[m.error] || fileErrors.format : "";
  byId("mrd-report").hidden = !m.summary;
  const fields = byId("mrd-values");
  fields.replaceChildren();
  if (!m.summary) {
    groupPicker.replaceChildren();
    groupPicker.onchange = null;
    for (const id of ["mrd-caption","prep-counts","prep-preview","file-capability"]) byId(id).textContent = "";
    return;
  }
  const v=m.summary;
  showSampling('mrd',v.trajectory);
  byId("prep").hidden=!!v.trajectory && v.kind!=="cartesian";
  if (!byId("prep").hidden) showPreparation(m);
  byId("mrd-caption").textContent = picker.selectedOptions[0].textContent;
  const range = a => a[0]===a[1] ? String(a[0]) : a.join("–");
  for (const [label,value] of [
    ["Sampling",v.kind],["Encoded matrix",v.grid.join(" × ")],
    ["Reconstruction matrix",v.recon?.join(" × ") || "Not specified"],
    ["Encoded field of view",v.fov.map(x=>Number(x.toFixed(3))).join(" × ")+" mm"],
    ["Profiles",v.profiles],["Samples per profile",range(v.samples)],
    ["Recorded channels",range(v.channels)],
    ["Slices / contrasts / repetitions",[v.slices,v.contrasts,v.repetitions].join(" / ")],
    ["Trajectory dimensions",v.nodes.map(n=>n===0?"No nodes":n+"D").join(", ")],
    ["File size",fileSize(v.bytes)],["Complex signal",fileSize(v.signal)],
    ["Estimated working memory",fileSize(v.working)]
  ]) {
    const dt=document.createElement("dt"),dd=document.createElement("dd");
    dt.textContent=label;
    dd.textContent=value;
    fields.append(dt,dd);
  }
}

const datPicker = byId("dat-source"), measurement = byId("dat-measurement");
function datAction(action) {
  if (snapshot?.control) send("dat:"+snapshot.dat.revision+":"+action);
}
byId("dat-open").onclick = () => {
  byId("dat-panel").showModal();
  if (snapshot.dat.enabled && !snapshot.dat.revision) datAction("refresh");
};
byId("dat-refresh").onclick = () => datAction("refresh");
byId("dat-load").onclick = () => datAction(datPicker.value);
byId("dat-clear").onclick = () => datAction("clear");
byId("dat-select").onclick = () => datAction("select-"+measurement.value);
datPicker.onchange = () => {
  if (snapshot.dat.selected) datAction("clear");
};
measurement.addEventListener("change",()=>dismissQuickDat());
measurement.onchange = () => {
  byId("dat-detail").hidden = Number(measurement.value)!==snapshot.dat.summary?.detail?.number;
  byId("dat-select").disabled = !snapshot.control || !measurement.value;
};
byId("attach-trajectory").onclick = () => datAction("attach");
function showSampling(type,t) {
  const panel=byId(type+"-trajectory");
  panel.replaceChildren();
  panel.hidden=!t;
  if (!t) return;
  const title=document.createElement("h3");
  title.textContent="2D sampling trajectory";
  panel.append(title);
  if (t.block) {
    panel.append(datErrors[t.block] || "This acquisition does not support 2D sampling inspection.");
    return;
  }
  const text=document.createElement("p"), note=document.createElement("small");
  const unit=t.normalized ? "cycles/pixel" : "file units (unverified)";
  const source=({nominal:"Nominal UTE",trapezoid:"Integrated trapezoid",measured:"Supplied as measured",
    explicit:"Explicit coordinates",embedded:"Embedded MRD coordinates"})[t.source];
  text.textContent=source+" · "+(t.spiral ? "Outward spiral" : t.spokes ? "Radial geometry" : "Non-radial geometry")+" · "+
    t.np+" profiles × "+t.ns+" samples · "+t.count+" ADC points · "+Number(t.dwell.toPrecision(6))+" µs dwell. "+
    (t.variable ? "Variable" : "Uniform")+" Δk from "+t.lo.toPrecision(5)+" to "+t.hi.toPrecision(5)+" "+unit+".";
  const plot=document.createElement("canvas");
  plot.width=plot.height=520;
  plot.setAttribute("role","img");
  plot.setAttribute("aria-label","K-space preview. Horizontal kx, vertical ky. Dots mark sampled ADC positions.");
  const ctx=plot.getContext("2d"), scale=230/t.rmax;
  ctx.fillStyle="#102841"; ctx.fillRect(0,0,520,520);
  ctx.strokeStyle="#54708a"; ctx.beginPath(); ctx.moveTo(260,20); ctx.lineTo(260,500);
  ctx.moveTo(20,260); ctx.lineTo(500,260); ctx.stroke();
  ctx.fillStyle="white"; ctx.font="18px system-ui"; ctx.fillText("ky",270,22);ctx.fillText("kx",492,250);
  ctx.strokeStyle="#49e1ce";ctx.fillStyle="#aefff4";ctx.lineWidth=1.4;
  for (const line of t.preview) {
    ctx.beginPath();
    for (const [x,y] of line) {
      const u=260+x*scale, v=260-y*scale;
      ctx.lineTo(u,v);ctx.fillRect(u-1.5,v-1.5,3,3);
    }
    ctx.stroke();
  }
  drawDirections(ctx,t.preview,scale);
  note.textContent="Green dots mark starts and orange arrows mark ends on selected profiles. Preview of up to 64 profiles and 24 points each. Spacing uses all samples within each profile. "+
    (t.source==="nominal" ? "Nominal coordinates do not measure gradient delays. " : "")+
    (t.normalized ? "Verify the physical scale and profile order against your protocol." : "Confirm units before reuse.");
  if (t.provenance) {
    const p=t.provenance;
    const description=document.createElement("p");
    description.textContent=p.format+" / "+p.mapping+" ("+p.shape.join(" x ")+") / "+p.layout+" / "+p.order+
      " / polarity "+p.polarity+" / final 2 x "+t.ns+" x "+t.np+" / "+p.units+" to cycles/pixel / "+(p.timing?"ADC dwell verified":"Dwell from the acquisition only");
    panel.append(description);
  }
  panel.append(text,plot,note);
  if (type==="dat" && !snapshot.dat.summary.saved) {
    if (t.series?.axis) panel.append(t.series.axis+" "+t.series.value+" "+t.series.unit);
    const change=document.createElement("button");
    change.textContent="Change trajectory";
    change.className="secondary";
    change.onclick=()=>datAction("select-"+snapshot.dat.summary.detail.number);
    if (snapshot.dat.candidate) {
      change.textContent="Edit mapping";
      change.onclick=()=>{
        byId("trajectory-confirm").checked=false;
        pick("edit:"+snapshot.dat.revision);
      };
      const reset=document.createElement("button");
      reset.className="secondary";
      reset.textContent="Reset mapping";
      reset.onclick=()=>{byId("trajectory-form").reset();change.onclick();};
      panel.append(reset);
    }
    panel.append(change);
  }
  if (type==="dat" && snapshot.dat.summary.detail.review)
    reviewProfile(panel,snapshot.dat.summary.detail.review);
  const reason = {
    units:"Unverified units. Use an MRD with normalized MRIBase.custom.2d coordinates.",
    geometry:"Radial reconstruction needs straight spokes through the origin in at least two directions.",
    order:"Check sample progression and the acquisition order of the spokes.",
    grid:"Use an even 2D grid from 8 to 1024 per axis and verify k-space scale.",
    budget:"This acquisition exceeds the radial reconstruction memory limits."
  }[t.radialBlock];
  const evidence=document.createElement("p");
  panel.append(evidence);
  if (t.radialBlock) {
    evidence.textContent=reason || "This trajectory cannot be reconstructed here.";
    return;
  }
  evidence.textContent=(100*t.central/t.count).toFixed(1)+"% of samples lie within 0.1 cycles/pixel of the center. "+
    "MRIReco estimates density compensation for the adjoint NUFFT. The viewer uses a circular field of view.";
  const method=document.createElement("select");
  const label=document.createElement("label");
  label.textContent=type==="dat"?"4. Reconstruction method":"Reconstruction method";
  const backend=type==="dat"?snapshot.dat.summary.detail:snapshot.mrd.summary;
  method.add(new Option("RSS / Direct","rss"));
  const channels=type==="dat"?backend.channels:backend.channels?.[0];
  const grid=type==="dat"?backend.conversion.grid:backend.grid;
  if(channels>1 && grid?.[0]*grid?.[1]*channels<=4194304){
    method.add(new Option("CG-SENSE / Review settings after RSS","open"));
    method.add(new Option("CS-TV / Review settings after RSS","tv"));
  }
  method.disabled=!snapshot.control;
  label.append(method);
  const run=document.createElement("button");
  run.className="primary";
  run.id=type+"-radial";
  run.textContent=t.spiral ? "Reconstruct spiral" : "Reconstruct radial";
  run.disabled=!snapshot.control;
  const rev=snapshot[type].revision;
  run.onclick=async () => {
    const accepted=await MRIRecoAlert.show("info",t.spiral ? "Confirm the spiral trajectory" : "Confirm the radial trajectory",{
      detail:"Confirm the profile order, orientation and scale against the acquisition. All paired tabs can see the result."+
        (type==="dat" ? " No MRD file will be written." : ""),
      action:"Confirm and reconstruct",back:"Review trajectory"
    });
    if (accepted && snapshot.control && rev===snapshot[type].revision) {
      pendingMethod=method.value==="rss"?null:{button:method.value,id:snapshot.demo.id+1,rev,type};
      send(type+":"+rev+":radial-confirmed");
    }
  };
  panel.append(label,run);
}
const hz = byId("frequency");
const blocks = {
  trajectory:"Check a verified 2D trajectory before saving.",
  dimension:"Confirm the acquisition dimension in the protocol. One observed partition cannot establish a 2D scan.",
  conflict:"Resolve conflicting protocol values before saving.",
  series:"Select a single series with unique phase encodings.",
  geometry:"Check the acquisition matrix, readout centers and field of view.",
  capacity:"Conversion supports up to 1 GiB of signal and 65,536 profiles.",
  frequency:"The recorded frequency is invalid. Check the source protocol."
};
function updateSave() {
  const plan = snapshot.dat.summary?.detail?.conversion;
  const valid = /^[1-9][0-9]{0,9}$/.test(hz.value) && Number(hz.value)<=4294967295;
  byId("attach-trajectory").disabled = hz.disabled = byId("reopen").disabled = !snapshot.control || snapshot.mrd.state==="loading";
  byId("save-mrd").disabled = hz.disabled || !plan || !!plan.block || (!plan.frequency && !valid);
}
hz.oninput = updateSave;
byId("save-mrd").onclick = async () => {
  const rev = snapshot.dat.revision, v = snapshot.dat.summary.detail;
  const frequency = v.conversion.frequency || hz.value;
  if (await MRIRecoAlert.show("warning","Save measurement "+v.number+" as MRD?",{
    detail:"Using "+frequency+" Hz. The new file will contain sensitive raw signal in your approved local folder. Keep it private.",
    action:"Save locally",back:"Cancel"
  }) && snapshot.dat.revision===rev) datAction("save-"+(v.conversion.frequency ? "protocol" : frequency));
};
byId("reopen").onclick = () => {
  datAction("reopen");
  byId("dat-panel").close();
  byId("mrd-panel").showModal();
};
function showConversion(v,saved) {
  const p=v.conversion, dims=a=>a.map(x=>x??"?").join(" × ");
  const vol=v.volume, xyz=v.xyz, partial=vol.partial;
  const group=byId("dat-group"), zero=byId("dat-zero"), run=byId("dat-volume-run");
  byId("dat-volume").hidden=!vol.candidate && vol.groups.length<2;
  byId("dat-volume").querySelector("h2").textContent=vol.candidate?"3D acquisition":"Acquisition groups";
  byId("dat-group-label").hidden=vol.groups.length<2;
  group.replaceChildren(new Option("Choose one acquired group","0"),...vol.groups.map((g,i)=>
    new Option(g.key.join(" / ")+" — "+g.profiles+" profiles",i+1)));
  group.options[0].disabled=true;
  group.value=String(vol.selection);
  group.disabled=!snapshot.control;
  group.onchange=()=>datAction("group-"+group.value);
  byId("dat-volume-note").textContent=v.grouped?"Choose one group to separate acquisitions." :
    xyz?"Verified "+xyz.kind+" / "+xyz.source+" XYZ nodes / "+xyz.order+" / "+xyz.unit :
    vol.cart?(partial?"Incomplete grid. Zero filling can introduce blur or aliasing and does not recover missing data.":"Complete Cartesian volume. No external coordinates required.") :
    vol.external?(vol.sequence?"Pulseq was detected. ":"")+"Attach verified XYZ coordinates for every ADC sample in this group. Sequence labels alone cannot establish a path." :
    "No supported 3D reconstruction for this group. Check the partition counters, protocol and memory limits.";
  if(v.sequenceEvidence) {
    const messages={compatible:"Pulseq ADC count and dwell agree. Verify sequence identity, orientation and delays separately.",
      different:"The adjacent sequence has different ADC settings. Verify the measurement and coordinate source.",
      unverified:"The adjacent sequence could not be checked.",absent:"Optional Pulseq check: append ."+v.number+".seq to the complete .dat filename."};
    byId("dat-volume-note").textContent+=" "+messages[v.sequenceEvidence];
  }
  byId("dat-zero-label").hidden=!partial;
  zero.checked=false;
  run.hidden=!vol.cart && !xyz;
  zero.onchange=()=>run.disabled=!snapshot.control || (partial && !zero.checked);
  zero.onchange();
  run.onclick=()=>datAction(partial?"volume-zero":"volume-direct");
  byId("dat-trajectory-title").textContent=vol.external?"3D sampling trajectory":"2D sampling trajectory";
  byId("attach-panel").hidden=p.block!=="trajectory" || v.grouped || (vol.candidate && !vol.external);
  const samplingReason=v.sampling==="regrid" ? "Ramp sampling was indicated. Confirm whether the signal has already been regridded. " :
    v.sampling==="pulseq" ? "Pulseq does not establish the ADC coordinates by itself. " : "A regular Cartesian grid could not be verified. ";
  byId("attach-guide").textContent=samplingReason+"Choose NPZ, NPY, JLD2 or CSV for measurement "+v.number+
    ". Match "+v.profiles+" profiles in acquisition order, "+v.samples+" samples per profile and "+v.dwell+" microseconds dwell.";
  byId("sidecar-hint").textContent="Already have a matching CSV beside the acquisition? Append ."+v.number+".trajectory.csv to the full .dat filename. ";
  showSampling("dat",v.trajectory);
  hz.value="";
  byId("evidence").textContent="Encoded matrix "+dims(p.grid)+" · FOV "+dims(p.fov)+" mm. "+
    (p.frequency ? "Protocol frequency "+p.frequency+" Hz. " : "No verified protocol frequency. ")+
    (p.inferred.length ? "Inferred "+p.inferred.join(", ")+". " : "")+
    (p.missing_fields.length ? "Missing or invalid "+p.missing_fields.join(", ")+". " : "")+
    (p.conflicts.length ? (v.trajectory ? "Sidecar replaces conflicting " : "Conflicting ")+p.conflicts.join(", ")+". " : "");
  byId("conversion-note").textContent=saved ?
    "Verified every profile. Saved "+saved.name+" ("+fileSize(saved.bytes)+") using "+saved.source+" frequency "+saved.frequency+" Hz."+
      (saved.reopen ? "" : " This file exceeds the 128 MiB viewer limit. Open it in Julia.") :
    (vol.external && !xyz?"Check a verified XYZ trajectory before saving.":blocks[p.block]) || (p.frequency ? "Ready to save a private copy." : "Enter the verified frequency from this measurement in whole Hz. Do not estimate it from field strength.");
  byId("frequency-label").hidden=!!(p.frequency || p.block || saved);
  byId("save-mrd").hidden=!!(p.block || saved);
  byId("reopen").hidden=!saved?.reopen;
  updateSave();
}
const datErrors = {
  reader:"MRITwixTools could not verify the selected image profiles. Return to Reconstruction, choose Native VD/VE and select the file again.",
  seriesOrder:"Use strictly increasing values in file and measurement order. Reorder files before validating.",
  seriesUnits:"Choose the same variable and time unit as the other series rows.",
  seriesGeometry:"Check matrix, FOV, dwell, channel IDs, sampling counts, component order and polarity against the series.",
  seriesInputs:"Select a file or folder from Reconstruction before defining a series.",
  ...blocks,
  axes:"Choose the axes explicitly. For a flat vector, select which index varies fastest.",
  keys:"Select a single packed dataset or two component names separated by a comma.",
  arrayformat:"Use plain floating-point arrays or a CSV with kx and ky headers. Check the file type and storage.",
  sidecar:"No matching trajectory file was found. Check the measurement suffix, file size and approved folder.",
  ordering:"Check the one-based profile and sample order. Nominal UTE spokes must progress outward.",
  nodecount:"Each profile needs one coordinate pair per ADC sample. Check for missing or extra rows.",
  angles:"Supply one verified angle in radians for each profile.",
  timing:"Verify the dwell, ramp times, ADC delay and sampling window against the acquisition.",
  scale:"Check units, FOV and grid. Each normalized axis must be within ±0.5 cycles/pixel.",
  coordinates:"Check the coordinates, finite values and spoke geometry.",
  series:"Use one consistent 2D series without reversed or trimmed readouts for a custom trajectory.",
  storage:"Unable to publish a new MRD. Check free space, write access and hard link support in the approved folder.",
  format:"This file could not be read as an unpacked Siemens VD/VE RAID acquisition. Check the format and file integrity.",
  channels:"The sample dimensions or receiver order changed, or a channel ID is duplicated. Choose a consistent measurement.",
  empty:"No image profiles were found. Choose another acquisition.",
  limits:"This acquisition exceeds the inspection limits or is empty. Choose a smaller VD/VE file.",
  count:"Use a directory with at most 100 Siemens files.",
  changed:"The file changed or is no longer available. Refresh files and select it again.",
  folder:"The approved input folder is unavailable.",
  worker:"The local inspection stopped. Try again or check the Julia installation."
};
function showSiemens(d,previous,control) {
  const active = snapshot.demo.state!=="idle", loading = d.state==="loading";
  updateSave();
  byId("dat-open").hidden = active;
  byId("dat-open").disabled = snapshot.mrd.state==="loading";
  if (active) byId("dat-panel").close();
  if (loading) {
    for (const id of ["demo-start","coil-start","file-start","mrd-open"]) byId(id).disabled=true;
  } else {
    byId("file-start").disabled = false;
  }
  datPicker.disabled = byId("dat-load").disabled = loading || !control || !d.files.length;
  byId("dat-refresh").hidden = d.scoped;
  byId("dat-refresh").disabled = !control || loading || !d.enabled;
  byId("dat-clear").disabled = measurement.disabled = !control;
  byId("dat-select").disabled = !control || !measurement.value;
  if (previous?.revision===d.revision && previous.state===d.state) return;
  const chosen = d.selected || datPicker.value;
  datPicker.replaceChildren(...d.files.map((f,i)=>new Option("File "+(i+1)+" / .dat / "+fileSize(f.bytes),f.id)));
  if (d.files.some(f=>f.id===chosen)) datPicker.value=chosen;
  if (!d.files.length) datPicker.add(new Option("No .dat files found",""));
  byId("dat-note").textContent = d.enabled ?
    (d.summary?.reader==="twix"?"MRITwixTools · ":d.summary?.reader==="native"?"Native VD/VE · ":"")+"Names are hidden for privacy. Use Select file to change the input." :
    "To inspect .dat files, choose Select file in Reconstruction.";
  byId("dat-clear").hidden = d.state==="idle";
  byId("dat-clear").textContent = loading ? "Cancel operation" : "Clear report";
  byId("dat-progress").hidden = !loading;
  byId("dat-status").dataset.error = String(!!d.error);
  byId("dat-status").textContent = loading ? "Checking the measurement locally. Saving includes a full readback." :
    d.error ? datErrors[d.error] || datErrors.format :
    d.summary && !d.summary.detail ? "Several measurements contain images. Select one to check its channels and geometry." : "";
  byId("dat-result").hidden = !d.summary;
  measurement.replaceChildren();
  const fields = byId("dat-values");
  fields.replaceChildren();
  byId("dat-detail").hidden = true;
  if (!d.summary) return;
  const {measurements,detail:v} = d.summary;
  if (!v) measurement.add(new Option("Choose a measurement",""));
  measurements.forEach((m,i)=>{
    const opt = new Option("Measurement "+(i+1)+" / "+m.profiles+" image profiles"+(m.pulseq?" / Pulseq":""),String(i+1));
    opt.disabled = !m.profiles;
    measurement.add(opt);
  });
  const likely=measurements.map((m,i)=>m.pulseq && snapshot.workspace.companions.some(c=>adcMatch(m,c))?i+1:0).filter(Boolean);
  if (v) measurement.value=String(v.number);
  else if(likely.length===1) measurement.value=String(likely[0]);
  byId("dat-match").textContent=v?"":likely.length===1?
    "1. Suggested measurement "+likely[0]+" matches the Pulseq ADC count. Review it and choose Inspect measurement.":
    "1. Choose the imaging measurement, then inspect it. Profile count alone cannot identify the acquisition.";
  byId("dat-select").hidden = measurements.length===1;
  measurement.onchange();
  if (!v) return;
  showConversion(v,d.summary.saved);
  const m=measurements[v.number-1], c=v.coverage;
  byId("dat-kind").textContent = ({cartesian:"Cartesian header",pulseq:"Pulseq hint",regrid:"Regridding indicated",unknown:"Unconfirmed geometry"})[v.sampling];
  const note=byId("dat-coverage");
  note.dataset.warning=String(!c?.complete);
  note.textContent = c ? (c.complete ? "Full Cartesian coverage. No external trajectory is required for this regular grid. " : "Partial Cartesian coverage. ")+
    c.acquired+" of "+c.expected+" phase lines across partitions. "+(100*c.samples/c.total).toFixed(1)+"% of encoded samples retained." :
    v.trajectory || v.xyz ? "External ADC coordinates checked. Cartesian coverage does not apply." :
    v.ambiguous ? "One partition was observed. The header may contain an unused slab default. Confirm 2D or 3D before interpreting coverage." :
    !v.grid ? "Sampling is unconfirmed. Verify the trajectory and ADC order before reconstruction." :
    "Coverage is uncertain. Check the series grouping, repeated lines and center positions.";
  const range=a=>a[0]===a[1]?a[0]:a.join(" to ");
  for (const [name,value] of [
    ["Image profiles",v.profiles],["Samples per channel",v.samples],
    ["Recorded channels",v.channels],["Channel IDs",v.ids.join(", ")],
    ["Header encoded grid",v.grid?.encoded.join(" \u00d7 ") || "Unconfirmed"],
    ["Base grid",v.grid?.base.join(" \u00d7 ") || "Unconfirmed"],
    ["Line indices",range(v.lines)],["Partition indices",range(v.partitions)],
    ["Readout center",range(v.centers)],["Line / partition centers",range(v.lineCenters)+" / "+range(v.partitionCenters)],
    ["Slices / echoes / repetitions",[v.slices,v.echoes,v.repetitions].join(" / ")],
    ["Dwell time",v.dwell ? v.dwell+" \u00b5s" : "Unavailable"],
    ["Reversed readouts",v.reversed],["Auxiliary / sync records",m.auxiliary+" / "+m.sync],
    ["Complex signal",fileSize(v.signal)]
  ]) {
    const dt=document.createElement("dt"),dd=document.createElement("dd");
    dt.textContent=name; dd.textContent=value;
    fields.append(dt,dd);
  }
}

const computeResources=(()=>{
  const el=k=>byId("compute-"+k), mib=1024*1024;
  const size=n=>(n/mib).toFixed(1)+" MiB";
  let revision=-1, control=false, lastJob=null, lastState=null;
  el("apply").onclick=()=>send(["compute",revision,...["device","threads","limit","cache"].map(k=>el(k).value)].join(":"));
  el("clear").onclick=()=>send("compute:"+revision+":clear");
  return data=>{
    const c=data.compute;
    if(!c) return;
    if(revision!==c.revision || control!==data.control){
      revision=c.revision;
      control=data.control;
      el("threads").replaceChildren(...Array.from({length:c.maxThreads},(_,i)=>new Option(String(i+1),String(i+1))));
      el("threads").value=c.threads;
      el("device").value=c.mode;
      el("limit").value=c.budget/mib;
      el("cache").value=c.cache.limit/mib;
    }
    el("fields").disabled=!control || !c.idle;
    el("help").textContent=!control?"Take control to edit settings.":!c.idle?"Wait for active work to finish.":"Settings apply to this session. Applying clears the display cache.";
    el("clear").disabled=!control || !c.cache.count;
    el("current").textContent=[c.mode==="cpu"?"CPU reference":"Prefer CUDA",c.threads+" Julia thread"+(c.threads===1?"":"s"),c.budget?size(c.budget):"Automatic limit"].join(" / ");
    el("memory").textContent="Free host RAM "+size(c.free);
    el("planes").textContent="Display cache "+size(c.cache.bytes)+" of "+size(c.cache.limit)+" / "+c.cache.count+" planes / "+c.cache.hits+" hits / "+c.cache.misses+" misses";
    const last=c.last;
    const report=last?[last.kind,last.device||last.state,last.estimate?size(last.estimate)+" estimated":"Estimating buffers",
      last.state==="budget"?"Limit "+size(last.limit)+". Reduce the grid or echo count, or review the limit in Server.":last.elapsed?last.elapsed.toFixed(2)+" s total":null,
      last.peak?size(last.peak)+" worker peak RAM":null].filter(Boolean).join(" / "):"";
    if(lastJob!==null && (lastJob!==c.serial || lastState!==last?.state) && control && last?.state==="budget")
      MRIRecoAlert.show("warning","Reconstruction exceeds the memory budget",{detail:report});
    lastJob=c.serial;
    lastState=last?.state;
    el("last").textContent=report;
    el("job").textContent=data.demo.state==="idle"?"":report;
    if(data.demo.state==="failed" && last?.state==="budget") byId("viewer-hint").textContent="The requested buffers exceed the available budget. No smaller reconstruction was substituted.";
  };
})();

function backend(d) {
  if (d.events.includes("fallback")) return "CPU fallback";
  if (d.events.includes("cuda")) return "CUDA GPU";
  if(snapshot.compute?.mode==="cpu") return "CPU";
  if (d.state==="running") return snapshot.gpu?.state==="checking" ? "Checking CUDA" : snapshot.gpu?.state==="available" ? "Initializing GPU" : "CPU";
  if (d.state==="idle" && snapshot.gpu?.state==="available") return "GPU preferred";
  return "CPU";
}

function showDevice(gpu) {
  const d = snapshot.demo;
  const device = backend(d);
  byId("compute-method").textContent = "MRIRECO.JL · "+device.toUpperCase()+
    (d.file?.radial ? " ADJOINT NUFFT" : " DIRECT");
  if (!gpu || gpu.state==="disabled") return;
  const note = gpu.state==="available" ? "CUDA available · "+gpu.names.join(", ") :
    ({checking:"Checking CUDA…",missing:"CUDA.jl not installed",unavailable:"CUDA unavailable",failed:"CUDA check failed"})[gpu.state];
  byId("gpu").hidden = byId("gpu-detail").hidden = false;
  byId("gpu").textContent = note;
  byId("gpu-detail").textContent = note+" · "+(device==="CPU fallback" ? "GPU run failed. Using CPU for this run." : device);
}

// Terminal state only. A transient disconnect keeps the existing run in Julia.
function finishSession(title,detail) {
  stopped=true;
  clearInterval(timer);
  clearTimeout(retry);
  compact.onchange=null;
  MRIRecoAlert.dismiss();
  mpr.close();
  sense.reset();
  calibration.reset();
  comparison.reset();
  snapshot=plane=resumeView=null;
  sessionStorage.removeItem(boardKey);
  sessionStorage.removeItem(key);
  sessionStorage.removeItem(viewKey);
  for(const dialog of document.querySelectorAll("dialog[open]")) dialog.close();
  for(const image of document.querySelectorAll("canvas")) image.width=0;
  for(const field of document.querySelectorAll('input[type="file"],textarea')) field.value="";
  const main=document.createElement("main"), heading=document.createElement("h1"), note=document.createElement("p");
  heading.tabIndex=-1;
  heading.textContent=title;
  note.textContent=detail;
  main.append(heading,note);
  document.body.replaceChildren(main);
  heading.focus();
}

function render(data) {
  const priorDat = snapshot?.dat;
  const priorMRD = snapshot?.mrd;
  const previous = snapshot?.demo;
  const priorWorkspace = snapshot?.workspace;
  snapshot = data;
  if (data.stop || data.state === "stopped") {
    finishSession("Server stopped", "You can close this tab.");
    return;
  }
  message("Connected", data.control ? "Your server is ready" : "Read-only session",
    data.control ? "Julia is running locally. This diagnostic uses no scan data." :
    data.available ? "Open Server and choose Take control to continue." : "Release control in the other tab to use this one.");
  showDemo(data.demo, previous, data.control);
  showMRD(data.mrd, priorMRD, data.control);
  showSiemens(data.dat,priorDat,data.control);
  renderWorkspace(data,priorWorkspace);
  renderProjects(data);
  renderTrajectoryPicker(data,priorDat);
  renderQuickDat(data);
  showSpace();
  for (const run of document.querySelectorAll(".sampling button"))
    run.disabled=!data.control || data.mrd.state==="loading" || data.dat.state==="loading";
  showDevice(data.gpu);
  computeResources(data);
  const engine = data.engine;
  if (engine) {
    byId("engine-source").textContent = `MRIReco ${engine.version} · Julia ${engine.julia} · ${engine.launcher} · ${engine.source}`;
    const plans=byId("engine-plan");
    byId("engine-inspect").hidden=!engine.presets.length;
    if(plans.dataset.engine!==engine.source){
      plans.dataset.engine=engine.source;
      plans.replaceChildren(...engine.presets.map(k=>new Option(k,k)));
      plans.onchange=()=>{byId("engine-tree").textContent=engine.templates?.[plans.value]||"";};
      plans.onchange();
    }
    byId("engine-presets").textContent = engine.presets.length
      ? "Loadable RecoPlan presets · " + engine.presets.join(", ")
      : engine.api ? "No bundled RecoPlan presets could be loaded." : "Compatibility mode · RecoPlan is unavailable. Existing reconstruction methods remain available.";
  }
  comparison.update(data);
  calibration.update(data);
  sense.update(data);
  volumeSense.update(data);
  if(pendingMethod && (data.demo.id>=pendingMethod.id || !data.control) && data.demo.state!=="running"){
    const plan=pendingMethod;
    pendingMethod=null;
    if(data.control && data.demo.id===plan.id && data.demo.state==="ready" && data.demo.file?.radial &&
       data.demo.file.dat===(plan.type==="dat") && data[plan.type].revision===plan.rev+1){
      const action=byId("cg-"+plan.button);
      if(!action.hidden && !action.disabled) action.click();
      else MRIRecoAlert.show("warning","Review the RSS image first",{detail:"This input does not support the selected iterative method."});
    }
  }
  byId("control").textContent = data.control ? "Release control" : "Take control";
  byId("control").disabled = !(data.control || data.available);
  byId("run").disabled = byId("stop").disabled = !data.control;
  byId("phase").textContent = {idle:"Idle", running:"Running", cancelled:"Cancelled", succeeded:"Passed"}[data.state];
  byId("progress").value = data.progress;
  byId("run").textContent = data.state === "running" ? "Cancel check" : "Run check";
  byId("count").textContent = data.revision ? "Job " + data.revision + " · " + data.progress + "%" : "";
  if (data.html !== null) {
    const guide = byId("guide");
    const hadFocus = guide.contains(document.activeElement) || sidebar.contains(document.activeElement);
    const previous = document.activeElement.dataset.action || "";
    // The paired server renders only fixed, escaped Bonito nodes.
    guide.innerHTML = data.html;
    for (const step of guide.querySelectorAll('[aria-disabled="true"]')) step.disabled = true;
    byId("workflow").replaceChildren(guide.querySelector("nav"));
    if (hadFocus) {
      const selected = /^(source|method)[0-9]$/.test(previous)
        ? guide.querySelector('[data-action="' + previous + '"]') : null;
      (byId("issue") || selected || byId("lesson-title")).focus();
    }
  }
}

for (const name of ["help","server"]) {
  byId(name).onclick = () => byId(name + "-panel").showModal();
}
byId("workflow").onclick = byId("guide").onclick = async event => {
  const button = event.target.closest("button[data-action]");
  if (!button || button.disabled || !snapshot?.control) return;
  const action = button.dataset.action;
  const version = snapshot.version;
  if (action === "reset" && !await MRIRecoAlert.show("reset","Start over?", {
    detail:"You’ll return to the Cartesian example and lose your current practice choices.",
    action:"Start over", back:"Keep practicing"
  })) return;
  if (action.startsWith("source") && button.getAttribute("aria-pressed") === "false"
      && byId("workflow").querySelector('[data-action="step2"]:enabled')
      && !await MRIRecoAlert.show("switch","Switch to " + button.getAttribute("aria-label") + "?", {
        detail:"You’ll start at the first step with the new sample. Your current method and progress will be cleared.",
        action:"Switch sample", back:"Stay here"
      })) return;
  if (compact.matches && sidebar.open) setSidebar(false);
  if (snapshot?.control && version === snapshot.version) send("guide:" + version + ":" + action);
};

const viewKey="mrireco-view";
let resumeView=null;
const boardKey="mrireco-board";
let resumeBoard=null;
try { resumeBoard=ticket?null:JSON.parse(sessionStorage.getItem(boardKey));sessionStorage.removeItem(boardKey); } catch {}

function suspendViewer(persist=false) {
  resumeBoard=comparison.checkpoint() ?? resumeBoard;
  if(persist && resumeBoard!=null) try { sessionStorage.setItem(boardKey,JSON.stringify(resumeBoard)); } catch {}
  if(!snapshot || !mpr.active) return;
  resumeView=mpr.checkpoint(snapshot.demo,snapshot.sense);
  mpr.close();
  if(persist) {
    try { sessionStorage.setItem(viewKey,JSON.stringify(resumeView)); } catch {}
  }
}
function connect() {
  if (stopped) return;
  const credential = sessionStorage.getItem(key);
  if (!credential) return message("Not paired", "Open a private link",
    "In Julia, run pairing_url(server) and open the returned link in this tab.");
  const ws = new WebSocket("ws://" + location.host + "/session", ["mrireco", "s." + credential]);
  socket = ws;
  let outstanding=false, lastReply=Date.now();
  ws.onmessage = event => {
    outstanding=false;
    lastReply=Date.now();
    if (ws !== socket || stopped) return;
    failures = 0;
    const data=JSON.parse(event.data);
    if("mpr" in data) mpr.receive(data.mpr);
    else {
      render(data);
      if(!stopped && !resumeView) comparison.restore(resumeBoard);
      resumeBoard=null;
      if(resumeView && !stopped){
        const saved=resumeView;
        resumeView=null;
        if(mpr.matches(saved,data.demo,data.sense)){
          practice=saved.run===0 || !!data.demo.file?.example;
          openVolume(saved);
        }
      }
    }
  };
  ws.onopen = () => {
    if(ws!==socket || stopped) return ws.close();
    lastReply=Date.now();
    timer=setInterval(()=>{
      if(ws!==socket || stopped) return;
      if(outstanding && Date.now()-lastReply>60000) return ws.close();
      if(!outstanding && !ws.bufferedAmount){outstanding=true;send("status");}
    },500);
  };
  ws.onclose = () => {
    if (ws !== socket || stopped) return;
    if(quickDat) dismissQuickDat();
    suspendViewer();
    clearInterval(timer);
    sense.reset();
    calibration.reset();
    comparison.reset();
    if (++failures > 32) {
      finishSession("Session unavailable",
        "Check that Julia is running. Request a fresh link with pairing_url(server).");
      return;
    }
    message("Reconnecting", "Connection interrupted", "Restoring the previous session without starting another job.");
    retry = setTimeout(connect, Math.min(5000,500 * failures));
  };
}

byId("run").onclick = () => {
  byId("run").disabled = true;
  send((snapshot.state === "running" ? "cancel:" : "run:") + snapshot.revision);
};
byId("control").onclick = () => send(snapshot.control ? "release" : "claim");
byId("stop").onclick = async () => {
  const detail = snapshot.demo.state === "running" ? "Your reconstruction will stop and all connected tabs will disconnect." :
    snapshot.state === "running" ? "The connection check will stop and all connected tabs will disconnect." :
    "Your practice progress and any image in this session will be lost. You can start a new session from Julia.";
  if (await MRIRecoAlert.show("stop","End this session?", {detail, action:"End session", back:"Stay connected"}) && snapshot?.control)
    send("stop");
};
window.addEventListener("pagehide", () => {
  suspendViewer(true);
  clearTimeout(retry);
  clearInterval(timer);
  const previous = socket;
  socket = null;
  previous?.close();
});
window.addEventListener("pageshow", event => { if (event.persisted) { sessionStorage.removeItem(viewKey); connect(); } });

async function start() {
  if(!ticket && sessionStorage.getItem(key)){
    try { resumeView=JSON.parse(sessionStorage.getItem(viewKey)); } catch {}
  }
  sessionStorage.removeItem(viewKey);
  if (ticket) {
    const response = await fetch("/pair", {method:"POST", headers:{Authorization:"Bearer " + ticket}});
    if (!response.ok) return message("Not paired", "This link has expired",
      "In Julia, run pairing_url(server) to get another single-use link.");
    sessionStorage.setItem(key, await response.text());
  }
  connect();
}
start().catch(() => message("Disconnected", "Could not pair", "Check the server and enable session storage."));

const labNames={regular:"Regular Cartesian",random:"Random Cartesian",radial:"Radial",spiral:"Spiral"};
const labTips={
  regular:"Keep evenly spaced lines. With half the lines, look for a shifted copy along the phase direction. Missing lines are filled with zeros.",
  random:"Keep the eight central lines and shuffle the rest. Try another seed at the same fraction and compare the scattered artifacts.",
  radial:"Every spoke crosses the center. Reduce the number of spokes and look for streaks around bright edges.",
  spiral:"Each interleaf winds outward three times. Reduce the number of interleaves and look for curved artifacts."
};
function labCount({family,factor}) {
  const [count,unit]=family==="radial"?[192,"spokes"]:family==="spiral"?[32,"interleaves"]:[128,"lines"];
  return (count/factor)+" of "+count+" "+unit;
}
function labSummary(o) {
  return (o.spacing?"Five echoes / TE step "+o.spacing+" ms / T2 "+o.t2+" ms / TR "+o.tr+" ms / T1 "+o.t1+" ms / ":"")+labCount(o)+" / "+o.noise+"% RMS noise / Seed "+o.seed;
}
function runSampling(o) {
  send("demo:"+snapshot.demo.id+(o ? ":"+Object.values(o).join(":") : ""));
}
function labValues() {
  return {family:byId("lab-family").value,factor:+byId("lab-factor").value,
    noise:+byId("lab-noise").value,seed:+byId("lab-seed").value,
    ...(byId("lab-echo").checked?Object.fromEntries(["spacing","t2","tr","t1"].map(k=>[k,+byId("lab-"+k).value])):{})};
}
function previewLab() {
  const o=labValues(), ctx=byId("lab-preview").getContext("2d");
  const echo=byId("lab-echo").checked;
  byId("lab-timing").disabled=byId("lab-timing").hidden=!echo;
  byId("lab-tr").setCustomValidity(echo && o.tr<5*o.spacing?"TR must cover all five echoes.":"");
  byId("lab-curve").textContent=echo && o.t2 && o.t1 ? "Expected signal (% of equilibrium) · "+
    [1,2,3,4,5].map(i=>(-100*Math.expm1(-o.tr/o.t1)*Math.exp(-i*o.spacing/o.t2)).toFixed(1)).join(" → ") : "";
  ctx.fillStyle="#091f32";
  ctx.fillRect(0,0,256,256);
  ctx.fillStyle="#6be0cd";
  const spiral=o.family==="spiral";
  if(spiral || o.family==="radial") {
    const np=(spiral?32:192)/o.factor, ns=spiral?768:128;
    for(let p=0;p<np;p++) for(let i=0;i<ns;i++) {
      const u=i/ns,r=256*(spiral?u/2:u-0.5), a=Math.PI*(spiral?2*(p/np+3*u):p/np);
      ctx.fillRect(Math.round(128+r*Math.cos(a)),Math.round(128+r*Math.sin(a)),1,1);
    }
  } else {
    const rows=Array.from({length:128},(_,i)=>i);
    let lines=rows.filter(i=>i%o.factor===0);
    if(o.family==="random") {
      const outer=rows.filter(i=>i<60 || i>=68);
      let state=o.seed;
      for(let i=outer.length;i>=2;i--) {
        state=(Math.imul(1664525,state)+1013904223)>>>0;
        const j=Math.floor(i*state/4294967296);
        [outer[i-1],outer[j]]=[outer[j],outer[i-1]];
      }
      lines=rows.slice(60,68).concat(outer.slice(0,128/o.factor-8));
    }
    for(const y of lines) ctx.fillRect(0,y*2,256,1);
  }
  byId("lab-count").textContent=labCount(o)+" per slice";
  byId("lab-tip").textContent=labTips[o.family];
}
function setLab(o) {
  byId("lab-echo").checked=!!o.spacing;
  for(const [k,v] of Object.entries(o)) byId("lab-"+k).value=v;
  previewLab();
}
byId("lab-open").onclick=()=>{
  if(snapshot.demo.lab) setLab(snapshot.demo.lab); else previewLab();
  byId("lab").showModal();
};
byId("lab-close").onclick=()=>byId("lab").close();
byId("lab-baseline").onclick=()=>setLab({family:"regular",factor:1,noise:0,seed:42});
byId("lab-controls").oninput=previewLab;
byId("lab-controls").onsubmit=event=>{
  event.preventDefault();
  if(byId("lab-open").disabled || byId("lab-open").hidden) return;
  byId("lab").close();
  runSampling(labValues());
};

function showVolumeReview(summary,index) {
  const review=summary.volume, v=review?.reports[index], panel=byId("volume-review");
  panel.hidden=!v;
  if(!v) return;
  const unit=byId("volume-unit"),family=byId("volume-family"),plots=byId("volume-projections");
  const cart=summary.kind==="cartesian";
  byId("volume-settings").hidden=cart || !!summary.volumeTag;
  unit.replaceChildren(...Array.from(byId("trajectory-units").options,o=>o.cloneNode(true)));
  unit.value=review.unit;
  family.value=review.family;
  const run=byId("radial3d-run"),plan=byId("radial3d-plan"),r=v.radial;
  run.hidden=!r || !!r.block;
  run.disabled=!snapshot.control;
  run.textContent=v.channels>1?"Reconstruct 3D radial RSS":"Reconstruct 3D radial";
  run.onclick=()=>inspectAction("radial3d-"+(index+1));
  const reasons={memory:"Estimated buffers exceed the 1 GiB limit.",size:"Use even matrix dimensions between 8 and 512 and up to 64 channels.",
    length:"Spokes must have equal retained lengths of at least four samples.",coverage:"Insufficient angular coverage.",
    direction:"Each spoke must follow a straight line through the origin.",order:"Check ADC ordering.",
    center:"Use consistent full spokes or center-out spokes."};
  plan.textContent=!r?"":r.block?"Review only. "+(reasons[r.block]||"Check radial sampling.") :
    r.spokes+" "+(r.mode==="out"?"center-out":"full")+" spokes / "+r.ns+" samples each / "+
    fileSize(r.bytes)+" estimated buffers. Assumes uniform angular coverage. Results stay in memory.";
  if(v.spiral && (!r || r.block)) {
    const s=v.spiral;
    const why={...reasons,arm_length:"Use equal arms with at least 12 samples.",partitions:"Verify complete centered partitions with the same XY arms.",
      origin:"Start each arm at the center.",progression:"Check outward progression and ADC order.",winding:"Check winding direction, angular steps and axis order.",
      extent:"Supply XYZ arms on both sides of kz = 0.",timing:"Supply a positive ADC dwell time."};
    run.hidden=!!s.block;
    run.textContent="Reconstruct 3D spiral"+(v.channels>1?" RSS":"");
    run.onclick=()=>inspectAction("spiral3d-"+(index+1));
    plan.textContent=s.block?"Review only. "+(why[s.block]||"Verify the trajectory.") :
      s.mode+" / "+s.profiles+" arms / "+s.ns+" samples each / "+fileSize(s.bytes)+" estimated buffers. Full XYZ adjoint with iterative density.";
  }
  const check=byId("volume-check");
  check.disabled=!snapshot.control || !unit.value;
  unit.onchange=family.onchange=()=>{
    check.disabled=!snapshot.control || !unit.value;
    run.hidden=true; plan.textContent="";
    plots.replaceChildren();
    byId("volume-status").textContent="Settings changed. Validate again to update the projections.";
  };
  check.onclick=()=>inspectAction("volume-"+unit.value+"-"+family.value);
  plots.replaceChildren();
  const errors={
    units:"Choose the recorded coordinate units. Use the sequence documentation to verify the scale.",
    stack:"Confirm the Fourier partition encoding for these planar nodes.",
    scale:"Check the coordinate units, encoded matrix and field of view.",
    coverage:"The sampled positions do not span three dimensions.",
    nodes:"Expected one coordinate per ADC sample, or a Cartesian lattice.",
    timing:"Check the recorded dwell times across the selected group.",
    budget:"This group exceeds the local volume inspection budget."
  };
  byId("volume-status").textContent=v.block ? errors[v.block]||"Check group consistency, channel IDs, readout keys and volume geometry." :
    v.samples+" paired samples / "+v.channels+" channels / "+v.spacing.map(n=>+n.toFixed(4)).join(" x ")+
    " mm per voxel. "+(v.patient?"LPS geometry available. ":"Acquisition space only. ")+
    (v.repeated==null?"":v.partitions+" encoded partitions. "+(v.repeated?"Repeated planar path. ":"Partition paths differ. "))+
    v.points.length+" positions shown in cycles per voxel. Each axis spans -0.5 to 0.5.";
  if(v.block) return;
  for(const [a,b,label] of [[0,1,"XY"],[0,2,"XZ"],[1,2,"YZ"]]) {
    const figure=document.createElement("figure"), canvas=document.createElement("canvas");
    const caption=document.createElement("figcaption");
    caption.textContent=label+" / "+[a,b].map(i=>v.low[i].toFixed(3)+" to "+v.high[i].toFixed(3)).join(", ");
    canvas.width=canvas.height=320;
    canvas.setAttribute("aria-label",label+" sampling projection");
    const ctx=canvas.getContext("2d");
    ctx.fillStyle="#102637";ctx.fillRect(0,0,320,320);
    ctx.fillStyle="#517184";ctx.fillRect(160,0,1,320);ctx.fillRect(0,160,320,1);
    ctx.fillStyle="#65ead0";
    for(const p of v.points) ctx.fillRect(158+312*p[a],158-312*p[b],4,4);
    figure.append(canvas,caption);
    plots.append(figure);
  }
}

function spiralLesson() {
  const stack=byId("g3s-mode").value==="stack", count=+byId("g3s-count").value;
  byId("g3s-info").textContent=(stack?"64 repeated XY patterns. Each arm stays at one kz.":"64 cones. Changing kz along an arm rules out a partition FFT.")+
    " / "+(128*64*count).toLocaleString("en-US")+" samples per channel / 2 µs dwell / 160 mm FOV";
  const plots=byId("g3s-plots");
  plots.replaceChildren();
  for(const [u,v,label] of [[0,1,"XY arms"],[0,2,"XZ coverage"],[1,2,"YZ coverage"],[3,2,"ADC vs kz"]]) {
    const figure=document.createElement("figure"),canvas=document.createElement("canvas"),caption=document.createElement("figcaption");
    canvas.width=canvas.height=320;
    caption.textContent=label;
    figure.append(canvas,caption);plots.append(figure);
    const ctx=canvas.getContext("2d");
    ctx.fillStyle="#102839";ctx.fillRect(0,0,320,320);
    for(let p=0;p<64;p++) for(let arm=0;arm<count;arm++) {
      if((v===1 && p!==48) || (u===3 && arm)) continue;
      const z=stack?0:(2*p+1)/64-1;
      ctx.strokeStyle=p===48 && arm===0?"#ffa658":"rgba(99,222,202,0.23)";
      ctx.lineWidth=p===48 && arm===0?4:1;
      ctx.beginPath();
      for(let i=0;i<128;i++){
        const t=i/127,a=2*Math.PI*(4*t+arm/count+(stack?0:p*0.381966)),r=.48*t*Math.sqrt(1-z*z);
        const q=[r*Math.cos(a),r*Math.sin(a),stack?(p-32)/64:.48*t*z,t-.5];
        ctx.lineTo(160+300*q[u],160-300*q[v]);
      }
      ctx.stroke();
    }
  }
}
byId("g3s-open").onclick=()=>{spiralLesson();byId("g3s").showModal();};
byId("g3s-mode").onchange=byId("g3s-count").onchange=spiralLesson;
byId("g3s-planar").onclick=()=>{
  byId("g3s").close();
  setLab({family:"spiral",factor:1,noise:0,seed:42});
  byId("lab").showModal();
};
byId("g3s-form").onsubmit=e=>{
  e.preventDefault();
  if(!snapshot.control || snapshot.demo.state!=="idle") return;
  byId("g3s").close();
  send(["demo",snapshot.demo.id,"g3s",...["mode","count","coils","noise","seed"].map(k=>byId("g3s-"+k).value)].join(":"));
};

function radialLesson() {
  const out=byId("g3r-mode").value==="out", count=+byId("g3r-count").value,nc=+byId("g3r-coils").value;
  const angle=+byId("g3r-angle").value*Math.PI/180;
  const box=byId("g3r-plots");
  const bytes=64**3*(384+24*(nc+1))+64*count*(1024+16*nc)+64*1024**2;
  byId("g3r-info").textContent=count+" spokes / "+(64*count).toLocaleString("en-US")+" samples per channel / "+
    (out?"Center first":"Center at sample 33")+" / Noise off / "+fileSize(bytes)+" estimated buffers.";
  box.replaceChildren();
  for(const [label,u,v] of [["Rotate",0,1],["XY",0,1],["XZ",0,2],["YZ",1,2]]) {
    const fig=document.createElement("figure"),cap=document.createElement("figcaption"),canvas=document.createElement("canvas");
    canvas.width=canvas.height=280;
    canvas.setAttribute("aria-label",label+" radial sampling");
    const ctx=canvas.getContext("2d");
    ctx.fillStyle="#102637";ctx.fillRect(0,0,280,280);
    const step=count===4096?13:5;
    for(let j=Math.floor((count-1)/step)*step;j>=0;j-=step) {
      const k=(j+Math.floor(count/3))%count*4096/count;
      const z=1-2*(k+0.5)/4096,r=Math.sqrt(1-z*z),p=2*Math.PI*(k*((Math.sqrt(5)-1)/2)+0.137);
      const x=r*Math.cos(p),y=r*Math.sin(p);
      const dir=label==="Rotate"?[x*Math.cos(angle)+z*Math.sin(angle),y]:[x,y,z];
      ctx.fillStyle=j?"#59d4c378":"#ffd589";
      for(let i=0;i<64;i+=j?4:1) {
        const radius=130*(out?i/63:(i-32)/32);
        ctx.fillRect(139+radius*dir[u],139-radius*dir[v],j?2:4,j?2:4);
      }
    }
    ctx.fillStyle="white";ctx.beginPath();ctx.arc(140,140,5,0,Math.PI*2);ctx.fill();
    cap.textContent=label==="Rotate"?"Rotating view":label;
    fig.append(canvas,cap);box.append(fig);
  }
}
byId("g3r-open").onclick=()=>{radialLesson();byId("g3r").showModal();};
byId("g3r-form").oninput=radialLesson;
byId("g3r-form").onsubmit=e=>{
  e.preventDefault();
  if(!snapshot.control || snapshot.demo.state!=="idle") return;
  byId("g3r").close();
  send(["demo",snapshot.demo.id,"g3r",...["mode","count","coils"].map(k=>byId("g3r-"+k).value)].join(":"));
};
