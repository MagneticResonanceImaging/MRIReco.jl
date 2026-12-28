"use strict";
// This tab owns the display settings. Julia owns all unscaled image stacks.
const comparison = (() => {
  const el = id => document.getElementById(id);
  const dialog = el("comparison"), open = el("compare-open"), pin = el("pin");
  const linked = el("link-slices"), shared = el("link-window"), pair = el("delta");
  const status = el("compare-status"), diff = el("difference");
  const label = i => "ABC"[i];
  const number = x => Number(x.toPrecision(5)).toString();
  let board, cards=[], owner=false, pending=false;
  const node = (tag,text) => {
    const n = document.createElement(tag);
    if (text!==undefined) n.textContent=text;
    return n;
  };
  function draw(canvas,p,hex,center,width,scale) {
    const [nx,ny] = p.grid;
    const mx=p.crop ? Math.floor(nx/8) : 0, my=p.crop ? Math.floor(ny/8) : 0;
    const w=canvas.width=nx-2*mx, h=canvas.height=ny-2*my;
    const ctx=canvas.getContext("2d"), frame=ctx.createImageData(w,h);
    for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
      const k=4*((y+my)*nx+x+mx), i=4*(y*w+x);
      const code=parseInt(hex.slice(k,k+4),16);
      const phase=p.mode==="phase";
      const v=phase ? (code-1)/65534 : code/65535*p.peak/scale;
      const t=Math.min(1,Math.max(0,(v-center)/width+0.5));
      if (!phase) frame.data.fill(Math.round(255*t),i,i+3);
      else if (code) {
        const f=Math.abs(2*t-1);
        frame.data[i]=247-f*(t<0.5 ? 213 : 51);
        frame.data[i+1]=249-f*(t<0.5 ? 164 : 192);
        frame.data[i+2]=250-f*(t<0.5 ? 49 : 212);
      }
      frame.data[i+3]=255;
    }
    ctx.putImageData(frame,0,0);
  }
  function paintCards() {
    const peak=Math.max(...cards.map(c=>c.p.peak));
    el("compare-scale").textContent=shared.checked ?
      "Shared window · Same values have the same brightness." :
      "Independent windows · Brightness can differ at the same value.";
    for (const c of cards) {
      const scale=shared.checked ? peak : c.p.peak;
      const center=+c.center.value/100, width=+c.width.value/100;
      const unit=v=>number(c.p.mode==="phase" ? (v-0.5)*2*Math.PI : scale*v);
      c.range.textContent=unit(center-width/2)+" to "+unit(center+width/2)+" · "+c.p.units;
      if (c.hex) draw(c.canvas,c.p,c.hex,center,width,scale);
    }
  }
  function request() {
    if (!dialog.open || !cards.length) return;
    diff.hidden=true;
    status.textContent=pair.value==="0" ? "Loading slices…" : "Computing difference from original values…";
    const z=[1,1,1];
    cards.forEach((c,i)=>{z[i]=c.z.value; c.canvas.hidden=true; c.hex=null;});
    send(["tiles",board.revision,...z,pair.value].join(":"));
  }
  function syncSlices(c) {
    c.z.value=Math.max(1,Math.min(+c.z.max,Math.round(+c.z.value)||1));
    if (linked.checked) for (const other of cards) other.z.value=c.z.value;
    request();
  }
  function syncWindow(c) {
    if (shared.checked) for (const other of cards) {
      other.center.value=c.center.value;
      other.width.value=c.width.value;
    }
    paintCards();
  }
  function card(p,i) {
    const box=node("article"), head=node("div"), canvas=node("canvas");
    head.className="row";
    const title=label(i)+" · "+p.kind+(p.channel ? " "+p.channel : "")+" · "+p.mode;
    const remove=node("button","Remove "+label(i));
    remove.disabled=!owner;
    remove.onclick=()=>send("remove:"+board.revision+":"+(i+1));
    head.append(node("strong",title),remove);
    canvas.setAttribute("role","img");
    canvas.setAttribute("aria-label",title);
    const range=node("small");
    box.append(head,canvas,range);
    function control(name,type,min,max,value) {
      const wrap=node("label",name), input=node("input");
      Object.assign(input,{type,min,max,value,step:1});
      input.setAttribute("aria-label",label(i)+" "+name);
      wrap.append(input);
      box.append(wrap);
      return input;
    }
    const z=control("Slice","number",1,p.grid[2],p.z);
    z.disabled=p.grid[2]===1;
    const center=control("Center","range",0,100,50);
    const width=control("Width","range",1,200,100);
    const c={p,z,center,width,canvas,range};
    z.onchange=()=>syncSlices(c);
    center.oninput=width.oninput=()=>syncWindow(c);
    el("compare-cards").append(box);
    return c;
  }
  function settings() {
    const table=node("table");
    function row(name,values,heading=false) {
      const tr=node("tr");
      tr.append(node("th",name));
      for (const v of values) tr.append(node(heading ? "th" : "td",v));
      if (!heading && new Set(values).size>1) {
        tr.className="changed";
        tr.firstChild.append(node("small","Changed"));
      }
      table.append(tr);
    }
    row("Setting",cards.map((_,i)=>label(i)),true);
    for (const [name,read] of [
      ["Run",p=>p.run],["Input",p=>p.input],["Reconstruction",p=>p.method],
      ["Sampling",p=>p.sampling],["Group / measurement",p=>p.group.join(", ")||"—"],
      ["Grid",p=>p.grid.join(" × ")],["Axes",p=>p.orientation],["Channels",p=>p.nc],
      ["View",p=>p.kind+" "+(p.channel||"")+" · "+p.mode],
      ["Display crop",p=>p.crop ? "Center" : "Full"],["Display reference",p=>number(p.peak)],
      ["Effective L2",p=>p.effective==null || ["CS-TV","CS-Wavelet","PnP"].includes(p.kind) ? "N/A" : number(p.effective)],
      ["Effective wavelet L1",p=>p.kind==="CS-Wavelet" ? number(p.effective) : "N/A"],
      ["Effective TV",p=>p.kind==="CS-TV" ? number(p.effective) : "N/A"],
      ["Solver tolerances",p=>!p.controls || p.kind==="Corrected RSS" ? "N/A" :
        "Relative "+p.controls.tol+(["CS-TV","CS-Wavelet","PnP"].includes(p.kind) ? " · Absolute "+p.controls.absTol+" · Inner "+p.controls.innerTol : "")],
      ["ADMM penalty",p=>["CS-TV","CS-Wavelet","PnP"].includes(p.kind) ? number(p.controls.rho) : "N/A"],
      ["Field input",p=>p.field ? p.field.source+" · "+p.field.unit+" × "+(p.field.sign*p.field.factor) : "Off"],
      ["Field operator",p=>p.encoding||"Off"],
      ["Effective frequency (Hz)",p=>p.field ? p.field.hz.map(number).join(" to ") : "N/A"],
      ["R₂* (1/s)",p=>p.field ? p.field.rate.map(number).join(" to ") : "N/A"],
      ["Readout timing",p=>p.field ? p.field.dwell+" µs · Echo sample "+p.field.echo : "N/A"],
      ["Whitening",p=>p.white ? "On" : "Off"],["Stopping reason",p=>p.stop||"N/A"],
      ["Device",p=>p.device],["Versions",p=>p.versions]
    ]) row(name,board.items.map(read));
    el("compare-table").replaceChildren(table);
  }
  function build() {
    el("compare-cards").replaceChildren();
    cards=board.items.map(card);
    const a=cards[0].p;
    linked.disabled=cards.some(c=>c.p.grid.join()!=a.grid.join());
    shared.disabled=cards.some(c=>c.p.units!==a.units);
    linked.checked=!linked.disabled;
    shared.checked=!shared.disabled;
    pair.value="0";
    pair.disabled=cards.length<2;
    pair.options[2].disabled=cards.length<3;
    el("clear-pins").disabled=!owner;
    el("compare-budget").textContent=cards.length+" of 3 pinned · "+(board.bytes/1048576).toFixed(2)+
      " / 192 MiB · Shared with paired tabs. Removing a pin keeps the original file.";
    settings();
    paintCards();
    syncSlices(cards[0]);
  }
  function update(data) {
    const changed=board?.revision!==data.board.revision || owner!==data.control;
    board=data.board;
    owner=data.control;
    const n=board.items.length;
    if (board.error || changed) pending=false;
    if (board.error) MRIRecoAlert.show("warning","Comparison is full",{detail:board.error});
    open.hidden=!n;
    open.textContent="Compare ("+n+")";
    pin.disabled=!owner || pending || n===3 || data.demo.state!=="ready";
    pin.textContent=n===3 ? "All slots pinned" : "Pin as "+label(n);
    el("pin-note").textContent=n ? "Open Compare to review or remove pins. They stay when you return." :
      "Keep this view while you reconstruct another image.";
    if (!n) { dialog.close(); release(); return; }
    if (!dialog.open) return;
    if (changed) { build(); return; }
    const t=data.tiles;
    if (!t || t.j!==+pair.value || cards.some((c,i)=>+c.z.value!==t.zs[i])) return;
    cards.forEach((c,i)=>{c.hex=t.images[i];c.canvas.hidden=false;});
    paintCards();
    status.textContent=n===1 ? "Close comparison and pin another view or run." : "";
    if (t.reason) status.textContent="Difference unavailable · "+t.reason+".";
    if (t.pixels) {
      const a=cards[0].p;
      status.textContent="Absolute difference · Peak "+number(t.peak)+" "+a.units+" · "+t.device+
        (a.mode==="phase" ? " · Wrapped phase, near-zero signals masked" : "")+
        " · Black is zero. White is the peak.";
      diff.hidden=false;
      draw(diff,{...a,mode:"magnitude",peak:1},t.pixels,0.5,1,1);
    }
  }
  function release() {
    cards=[];
    el("compare-cards").replaceChildren();
    el("compare-table").replaceChildren();
    diff.hidden=true;
    diff.width=1;
    status.textContent="";
  }
  function reset() {
    dialog.close();
    release();
    open.hidden=true;
    board=null;
    pending=false;
    pin.disabled=true;
  }
  pin.onclick=()=>{
    if (!plane || !owner || pending) return;
    pending=pin.disabled=true;
    send(["pin",board.revision,snapshot.demo.id,plane.slice,plane.mode,+el("crop").checked].join(":"));
  };
  open.onclick=()=>{dialog.showModal();build();};
  el("compare-close").onclick=()=>dialog.close();
  dialog.onclose=release;
  linked.onchange=()=>syncSlices(cards[0]);
  shared.onchange=()=>syncWindow(cards[0]);
  pair.onchange=request;
  el("clear-pins").onclick=()=>send("unpin:"+board.revision);
  function checkpoint(){return dialog.open ? board?.revision : null;}
  function restore(revision){
    if(revision!=null && board?.revision===revision && board.items.length && !dialog.open) open.click();
  }
  return {update,reset,checkpoint,restore};
})();
