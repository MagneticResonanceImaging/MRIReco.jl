// Only the controller receives a validated parameter document. Never eval project data.
let lastProjectView="";
function renderProjects(data) {
  const p=data.project, el=id=>byId("project-"+id), panel=byId("projects");
  const sendAction=action=>send("project:"+p.revision+":"+action);

  const state=JSON.stringify([p.revision,p.state,p.available,p.latest,data.control]);
  if(state===lastProjectView) return;
  lastProjectView=state;
  const handoff=p.handoff;
  const r=handoff ? JSON.parse(handoff.document) : null;
  const review=el("review");
  review.checked=false;
  review.onchange=null;
  el("engine").textContent="";
  byId("projects-open").onclick=()=>panel.showModal();
  const enabled=data.control && p.available;
  el("export").disabled=!enabled || !p.latest;
  el("open").disabled=!enabled;
  el("hint").textContent=p.latest ? "Latest run: "+p.latest.source+" / "+p.latest.method :
    "Complete a supported reconstruction to capture its settings.";
  el("export").onclick=()=>sendAction("export");
  el("open").onclick=()=>el("input").click();
  el("input").onchange=async()=>{
    const file=el("input").files[0];
    el("input").value="";
    if(!file) return;
    if(file.size>192*1024 || !file.size) {
      el("status").textContent="Choose a nonempty project file up to 192 KiB.";
      return;
    }
    sendAction("open:"+await file.text());
  };
  el("status").textContent=!data.control?"Take control of this session to manage projects.":({
    binding:"Choose one file for this alias. Checking its contents...",
    exporting:"Verifying local files and preparing the project...",
    exported:"Project ready. Save the JSON file before leaving this session.",
    opened:"Project validated. Reconnect the original files below.",
    invalid:"This project is invalid or uses an unsupported version. No instructions were run.",
    unsupported:"Cannot capture this run. Check the original files or use a supported input and mapping.",
    mismatch:"The selection was cancelled or the contents differ. Choose the original file.",
    bound:"File verified. Check the remaining aliases.",
    replaying:"Reconstructing with verified inputs and recorded settings...",
    complete:"Replay complete. Close this panel to review your result.",
    failed:"Replay failed. Verify the original files, acquisition settings and available memory."
  })[p.state]||"";
  el("body").hidden=!r;
  if(p.state==="opened" || p.state==="exported") el("private").checked=false;
  if(!r) {
    for(const key of ["save","report","script","notebook","reset","replay"]) el(key).onclick=null;
    el("settings").textContent=el("summary").textContent=el("title").textContent="";
    el("bindings").replaceChildren();
    el("private").checked=false;
    return;
  }
  const title=r.source+" / "+r.method;
  const summary=r.grid.join(" x ")+" | "+r.channels+" channel(s) | "+r.device+" | Julia "+r.julia+" | "+r.engine;
  el("title").textContent=title;
  el("summary").textContent=summary;
  const settings={...r,files:r.files.map(({alias,role,ext})=>({alias,role,ext}))};
  if(r.batch?.mapHashes){
    const {mapHashes,...batch}=r.batch;
    settings.batch={...batch,verifiedSidecars:mapHashes.length};
  }
  const changed=handoff.changes.length>0;
  el("engine").textContent=(r.runtime ? "Recorded route: "+r.runtime.route+". " :
    "Legacy project. Only version numbers can be compared. ")+handoff.changes.join(" / ");
  el("review-label").hidden=!changed;
  if(r.runtime) settings.runtime={...r.runtime,digest:r.runtime.digest.slice(0,12)};
  el("settings").textContent=JSON.stringify(settings,null,2);
  el("bindings").replaceChildren(...r.files.map((f,i)=>{
    const li=document.createElement("li"), button=document.createElement("button");
    button.className="secondary";
    button.disabled=!enabled;
    button.textContent=(p.bound.includes(i+1)?"Verified / replace ":"Select ")+f.alias+" ("+f.role+" "+f.ext+")";
    button.onclick=()=>sendAction("bind:"+(i+1));
    li.append(button);
    return li;
  }));
  el("private-label").hidden=!r.files.some(f=>f.role==="signal");
  el("private").disabled=!enabled;
  el("reset").disabled=!enabled;
  el("reset").onclick=()=>sendAction("reset");
  review.disabled=!enabled || p.bound.length!==r.files.length;
  review.onchange=()=>{ el("replay").disabled=review.disabled || (changed && !review.checked); };
  review.onchange();
  el("replay").onclick=()=>{
    const save=el("private").checked && !el("private-label").hidden;
    el("private").checked=false;
    sendAction((changed?"reviewed:":"replay:")+(save?"save":"view"));
  };
  const download=(name,text,type="text/plain")=>{
    const link=document.createElement("a");
    link.href=URL.createObjectURL(new Blob([text],{type}));
    link.download="MRIReco-"+name;
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),30000);
  };
  el("save").onclick=()=>download("project.json",handoff.document,"application/json");
  el("report").onclick=()=>download("report.md",["# Reconstruction report",title,summary,
    "Input fingerprints, names, paths and images omitted. Review parameters before sharing.",
    "```json\n"+el("settings").textContent+"\n```"].join("\n\n"));
  const pkg=p.integrated?"MRIReco":"MRIRecoUI";
  const lines=handoff.script.trimEnd().split("\n");
  el("script").onclick=()=>download("replay.jl",handoff.script);
  el("notebook").onclick=()=>download("replay.ipynb",JSON.stringify({
    nbformat:4,nbformat_minor:4,metadata:{kernelspec:{display_name:"Julia",language:"julia",name:"julia-"+r.julia.split(".").slice(0,2).join(".")}},
    cells:[{cell_type:"markdown",metadata:{},source:["# "+title+"\n",summary+"\n\nChoose a Julia kernel with "+pkg+" installed. Set the working directory to the project folder. Edit the alias paths locally."]},
      {cell_type:"code",metadata:{},execution_count:null,outputs:[],source:lines.map(l=>l.replace("@__DIR__","pwd()")+"\n")}]
  },null,2),"application/json");
  if(p.state==="complete" && r.source==="Echoes") byId("echo-panel").open=true;
}
