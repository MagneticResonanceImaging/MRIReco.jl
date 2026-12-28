// Per-tab controls. Only one plane request may be in flight at a time.
const mpr=(()=>{
  const el=id=>document.getElementById("mpr-"+id);
  const mappings=[[0,1,2],[0,2,1],[1,2,0]];
  const axes=["X","Y","Z"], colors=["#61e1cb","#f8be61","#a6b8ff"];
  let active=false, run=0, grid, pos, frame, pending=0, seq=0, dirty=false;
  const panels=mappings.map(([u,v,w],index)=>{
    const card=document.createElement("article");
    const label=document.createElement("h2"), canvas=document.createElement("canvas");
    const slider=document.createElement("input"), counter=document.createElement("output");
    const head=document.createElement("div");
    head.append(label,counter);
    canvas.tabIndex=0;
    canvas.setAttribute("role","img");
    canvas.setAttribute("aria-keyshortcuts","ArrowUp ArrowDown ArrowLeft ArrowRight PageUp PageDown");
    card.setAttribute("aria-labelledby",label.id="mpr-plane-"+index);
    counter.setAttribute("aria-live","off");
    canvas.setAttribute("aria-describedby","mpr-tip");
    slider.type="range";
    slider.min=1;
    slider.setAttribute("aria-label",axes[w]+" slice");
    const panel={card,label,canvas,slider,counter,u,v,w,index,bitmap:document.createElement("canvas")};
    slider.oninput=()=>move(w,+slider.value);
    canvas.onkeydown=e=>{
      const delta=e.shiftKey?5:1;
      const vertical=!run && v===2?-1:1;
      const step={ArrowRight:[u,1],ArrowLeft:[u,-1],ArrowDown:[v,vertical],ArrowUp:[v,-vertical],
        PageUp:[w,1],PageDown:[w,-1]}[e.key];
      if(step) { e.preventDefault(); move(step[0],pos[step[0]]+step[1]*delta); }
    };
    function point(e) {
      if(!panel.transform) return;
      const {left,top,width,height}=canvas.getBoundingClientRect(), t=panel.transform;
      const a=((e.clientX-left)*canvas.width/width-t.x)/t.width;
      const b=((e.clientY-top)*canvas.height/height-t.y)/t.height;
      if(a<0 || b<0 || a>=1 || b>=1) return;
      pos[u]=1+Math.floor(a*grid[u]);
      pos[v]=t.flip?grid[v]-Math.floor(b*grid[v]):1+Math.floor(b*grid[v]);
      request();
    }
    canvas.onpointerdown=e=>{
      if(e.button!==0) return;
      canvas.focus({preventScroll:true});
      canvas.setPointerCapture(e.pointerId);
      point(e);
    };
    canvas.onpointermove=e=>{if(canvas.hasPointerCapture(e.pointerId)) point(e);};
    card.append(head,canvas,slider);
    el("panels").append(card);
    new ResizeObserver(()=>draw(panel)).observe(canvas);
    return panel;
  });
  function move(axis,n) {
    pos[axis]=Math.max(1,Math.min(grid[axis],n));
    request();
  }
  function request() {
    if(!active) return;
    for(const p of panels) {
      p.slider.value=pos[p.w];
      p.slider.setAttribute("aria-valuetext",axes[p.w]+" slice "+pos[p.w]+" of "+grid[p.w]);
      p.counter.textContent=axes[p.w]+" "+pos[p.w]+" / "+grid[p.w];
    }
    ["x","y","z"].forEach((axis,i)=>{
      el(axis).max=grid[i];
      el(axis).value=pos[i];
    });
    el("panels").setAttribute("aria-busy","true");
    if(pending) { dirty=true; return; }
    pending=++seq;
    send(["mpr",pending,run,el("channel").value,el("echo").disabled?"1":el("echo").value,el("mode").value,...pos].join(":"));
  }
  function digit(hex,i) {
    const code=hex.charCodeAt(i);
    return code<=57?code-48:code-87;
  }
  function receive(packet) {
    if(!active || (packet && packet.seq!==pending)) return;
    pending=0;
    if(dirty) { dirty=false; request(); return; }
    el("panels").setAttribute("aria-busy","false");
    if(!packet?.view || packet.run!==run) {
      el("position").textContent="This volume is unavailable. Return to reconstruction and check the result.";
      return;
    }
    frame=packet.view;
    el("meta").textContent=grid.join(" × ")+" voxels  ·  "+frame.voxel.map(x=>+x.toFixed(3)).join(" × ")+" mm spacing";
    const val=frame.intensity===null?"Masked":frame.intensity.toPrecision(4)+(frame.phase?" rad":"");
    el("position").textContent="Voxel  "+pos.join(" / ")+"   ·   "+(run?"Grid offset":"LPS")+"  "+
      frame.mm.map(x=>+x.toFixed(2)).join(" / ")+" mm   ·   "+(frame.phase?"Phase":"Magnitude")+"  "+val;
    for(const p of panels) {
      const data=frame.planes[p.index];
      if(p.bitmap.width!==data.width || p.bitmap.height!==data.height){
        p.bitmap.width=data.width;
        p.bitmap.height=data.height;
        p.pixels=null;
      }
      const count=data.width*data.height;
      if(p.codes?.length!==count) p.codes=new Uint16Array(count);
      // Julia sends four lowercase hexadecimal digits per pixel, most significant first.
      const hex=data.pixels;
      for(let i=0,j=0;i<count;i++,j+=4) {
        p.codes[i]=(digit(hex,j)<<12)|(digit(hex,j+1)<<8)|(digit(hex,j+2)<<4)|digit(hex,j+3);
      }
    }
    adjust();
  }
  function adjust() {
    const width=+el("width").value, level=+el("level").value;
    for(const key of ["width","level","zoom"]) el(key+"-value").textContent=el(key).value+"%";
    if(!frame) return;
    for(const p of panels) {
      const ctx=p.bitmap.getContext("2d");
      const pixels=p.pixels??=ctx.createImageData(p.bitmap.width,p.bitmap.height);
      for(let i=0;i<p.codes.length;i++) {
        const gray=frame.phase?p.codes[i]/257:255*((100*p.codes[i]/65535-level)/width+0.5);
        pixels.data[4*i]=pixels.data[4*i+1]=pixels.data[4*i+2]=gray;
        pixels.data[4*i+3]=255;
      }
      ctx.putImageData(pixels,0,0);
      draw(p);
    }
  }
  function draw(p) {
    if(!frame || !active || !p.canvas.clientWidth) return;
    const {canvas,u,v}=p, ratio=Math.min(window.devicePixelRatio||1,2);
    canvas.width=Math.round(canvas.clientWidth*ratio);
    canvas.height=Math.round(canvas.clientHeight*ratio);
    const ctx=canvas.getContext("2d"), W=canvas.width,H=canvas.height;
    const fw=grid[u]*frame.voxel[u], fh=grid[v]*frame.voxel[v];
    const zoom=+el("zoom").value/100, scale=Math.min((W-34*ratio)/fw,(H-34*ratio)/fh)*zoom;
    const width=fw*scale,height=fh*scale, flip=!run && v===2;
    const a=(frame.pos[u]-0.5)/grid[u], b=flip?1-(frame.pos[v]-0.5)/grid[v]:(frame.pos[v]-0.5)/grid[v];
    const offset=(size,len,q)=>len<size?(size-len)/2:Math.min(0,Math.max(size-len,size/2-q*len));
    const x=offset(W,width,a),y=offset(H,height,b);
    p.transform={x,y,width,height,flip};
    ctx.save();
    ctx.translate(x,flip?y+height:y);
    if(flip) ctx.scale(1,-1);
    ctx.imageSmoothingEnabled=zoom<2;
    ctx.drawImage(p.bitmap,0,0,width,height);
    ctx.restore();
    const cx=x+width*a,cy=y+height*b;
    ctx.lineWidth=ratio;
    for(const [color,coords] of [[colors[u],[cx,y,cx,y+height]],[colors[v],[x,cy,x+width,cy]]]) {
      ctx.strokeStyle=color;
      ctx.beginPath();ctx.moveTo(...coords.slice(0,2));ctx.lineTo(...coords.slice(2));ctx.stroke();
    }
    ctx.font="600 "+12*ratio+"px system-ui";
    ctx.textAlign="center";ctx.textBaseline="middle";
    ctx.fillStyle="#eff8ff";ctx.shadowBlur=4;ctx.shadowColor="black";
    const labels=run?["−"+axes[u],"+"+axes[u],"−"+axes[v],"+"+axes[v]]:
      [u===0?"R":"A",u===0?"L":"P",flip?"S":"A",flip?"I":"P"];
    [[12*ratio,H/2],[W-12*ratio,H/2],[W/2,10*ratio],[W/2,H-10*ratio]].forEach(([x,y],i)=>ctx.fillText(labels[i],x,y));
  }
  function displayMode() {
    const selected=el("channel").selectedOptions[0];
    const rss=el("channel").value==="0" || selected?.text==="Calibrated RSS";
    const series=el("echo").dataset.series==="true";
    if(series){
      el("echo").disabled=el("channel").value!=="-1";
      el("echo").parentElement.hidden=el("echo").disabled;
    } else {
      if(+el("channel").value<0) el("echo").value="1";
      el("echo").disabled=!!run && (el("echo").options.length===1 || +el("channel").value<0);
    }
    el("mode").options[1].disabled=rss;
    if(rss) el("mode").value="0";
    el("level").disabled=el("width").disabled=el("mode").value==="1";
  }
  function reset() {
    pos=grid.map(n=>Math.floor(n/2)+1);
    el("width").value=el("zoom").value=100;
    el("level").value=50;
    el("mode").value=0;
    displayMode();adjust();request();
  }
  for(const key of ["channel","mode","echo"]) el(key).onchange=()=>{displayMode();request();};
  for(const key of ["width","level"]) el(key).oninput=adjust;
  el("zoom").oninput=()=>{el("zoom-value").textContent=el("zoom").value+"%";panels.forEach(draw);};
  el("marker").onclick=()=>{pos=[32,29,44];request();};
  el("reset").onclick=reset;
  el("jump").onsubmit=e=>{
    e.preventDefault();
    if(!active) return;
    pos=["x","y","z"].map(axis=>+el(axis).value);
    if(compact.matches && sidebar.open) setSidebar(false);
    request();
    panels[0].canvas.focus();
  };
  const ready=d=>d.state==="ready" && d.file?.depth>1;
  const controls=["channel","echo","mode","width","level","zoom"];
  function checkpoint(d,solver){
    if(!active) return null;
    // Only numeric view controls. Never persist image data or acquisition metadata.
    return {id:d.id,run,revision:solver.revision,pos:[...pos],values:controls.map(k=>+el(k).value)};
  }
  function matches(saved,d,solver){
    return saved && saved.id===d.id && saved.revision===solver.revision &&
      (saved.run===0?d.state==="idle":ready(d) && saved.run===d.id) &&
      Array.isArray(saved.pos) && saved.pos.length===3 && saved.pos.every(Number.isInteger) &&
      Array.isArray(saved.values) && saved.values.length===controls.length && saved.values.every(Number.isFinite);
  }
  function open(d,solver,saved=null) {
    if(d.state!=="idle" && !ready(d)) return;
    if(active) return;
    active=true;
    run=ready(d)?d.id:0;
    grid=run?[...d.file.dims,d.file.depth]:[112,88,64];
    const nc=run?d.file.channels:2;
    const lesson=run && (d.file.radial3d || d.file.spiral3d) && d.file.example;
    el("source").textContent=run && (d.file.radial3d || d.file.spiral3d) ? (d.file.spiral3d?"3D SPIRAL  /  ":"3D RADIAL  /  ")+(lesson?"GUIDED PRACTICE":"ACQUISITION AXES") : run?(d.file.siemens3d?"SIEMENS 3D  /  "+d.file.family.toUpperCase():"CARTESIAN VOLUME  /  ACQUISITION AXES"):"SYNTHETIC REFERENCE  /  LPS";
    el("position").textContent="Loading orthogonal planes…";
    el("intro").hidden=el("marker").hidden=!!run;
    el("channel").replaceChildren(...(nc>1?[new Option("RSS","0")]:[]),
      ...Array.from({length:nc},(_,i)=>new Option("Channel "+(i+1),String(i+1))));
    if(run && solver?.opt?.block==="volume" && solver.summary) {
      const x=solver.settings;
      const label=x.echoes?(x.beta || (x.model && x.model!=="full")?"Joint CG-SENSE":"Independent CG-SENSE"):{cg:"CG-SENSE",tv:"CS-TV",rss:"Calibrated RSS"}[x.method];
      el("channel").add(new Option(label,"-1"));
      for(let i=0;i<x.rank;i++) el("channel").add(new Option("Sensitivity "+(i+1),String(-2-i)));
      el("channel").value="-1";
    }
    el("echo").replaceChildren(...(run?[new Option("Selected group","1")]:[new Option("Echo 1","1"),new Option("Echo 2","2")]));
    el("echo").parentElement.firstChild.textContent=lesson?"Compare":"Echo";
    if(lesson) el("echo").replaceChildren(new Option("Reconstruction","1"),new Option("Source","2"));
    el("echo").disabled=!!run && !lesson;
    const times=run && solver?.summary?.stats?.te;
    el("echo").dataset.series=String(!!times);
    el("echo").parentElement.hidden=false;
    if(times) el("echo").replaceChildren(...times.map((t,i)=>new Option("TE "+t+" ms",String(i+1))));
    for(const p of panels) {
      const name=run?"Plane "+axes[p.u]+axes[p.v]:["Axial","Coronal","Sagittal"][p.index];
      p.label.textContent=name;
      p.canvas.setAttribute("aria-label",name+" crosshair");
      p.slider.max=grid[p.w];
    }
    document.body.classList.add("volume-view");
    document.getElementById("mpr").hidden=false;
    document.querySelector("main").scrollTop=0;
    if(matches(saved,d,solver) && saved.pos.every((n,i)=>n>=1 && n<=grid[i])){
      pos=saved.pos;
      controls.forEach((k,i)=>{
        const input=el(k), value=String(saved.values[i]);
        if(!input.options || [...input.options].some(o=>o.value===value)) input.value=value;
      });
      displayMode();adjust();request();
    } else reset();
  }
  function close() {
    if(!active) return;
    active=dirty=false;pending=0;frame=null;
    document.body.classList.remove("volume-view");
    document.getElementById("mpr").hidden=el("jump").hidden=el("help").hidden=true;
    for(const p of panels) {
      p.transform=p.codes=p.pixels=null;
      p.canvas.width=p.bitmap.width=1;
    }
    el("meta").textContent=el("position").textContent="";
    document.querySelector(".skip").hash=run?"demo-title":"workspace-title";
    document.getElementById("footer-view").textContent=run?"Cartesian MRD":"Reconstruction";
  }
  function sync(d) {
    el("open").hidden=!ready(d);
    if(active && (run?(!ready(d)||d.id!==run):d.state!=="idle")) close();
    if(active) {
      document.querySelector(".skip").hash="mpr-title";
      document.getElementById("footer-view").textContent="3D reconstruction";
    }
  }
  return {open,close,sync,receive,checkpoint,matches,get active(){return active;}};
})();
