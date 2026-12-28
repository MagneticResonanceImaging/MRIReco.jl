// Operates only on anonymous shape descriptors from the Julia catalog.
function inferMapping(signal,trajectory,hints={}) {
  const unique=xs=>xs.length && xs.every(x=>x===xs[0]) ? xs[0] : "";
  const axis=(r,o,k)=>r.dims[o.indexOf(k)];
  const meta=signal?.hint||{};
  const orders=(meta.choices||[]).filter(o=>!hints.space || o.includes("z")===(hints.space==="3"));
  const allowed=orders.filter(o=>!hints.order || o===hints.order);
  const candidates=trajectory?.datasets||[];
  const keys=(hints.keys||"").split(",").filter(Boolean);
  const selected=keys.length ? keys.map(k=>candidates.find(r=>"#"+r.index===k || r.label===k)).filter(Boolean) :
    candidates.filter(r=>!["t","t_adc"].includes(r.label));
  const pair=selected.length===2 && (keys.length===2 ||
    ["kx,ky","ky,kx","x,y","y,x","ktraj_adc_x,ktraj_adc_y","ktraj_adc_y,ktraj_adc_x"].includes(selected.map(x=>x.label).join(",")));
  const rows=(!keys.length || keys.length===selected.length) && (selected.length===1 || pair) ? selected : [];
  const group=unique(rows.map(r=>r.hint?.group));
  const groupConflict=rows.some(r=>r.hint?.group!=null && ((meta.group!=null && r.hint.group!==meta.group) ||
    (group==="" && rows.every(x=>x.hint?.group!=null))));
  const unit=unique(rows.map(r=>r.hint?.unit||""));
  const node=rows[0], nh=node?.hint||{};
  const shape=node?.dims||[];
  const packed=shape.length===3 && !pair;
  const comparable=packed || (pair && shape.length===2);
  const combos=[];
  if(comparable) {
    for(const o of allowed) for(const a of nh.choices||[]) {
      const component=packed ? axis(node,a,"d") : 2;
      if(![2,3].includes(component) || (hints.xyz && component!==3) || (hints.stack && component!==2) || o.includes("z")!==!!hints.stack || axis(signal,o,"s")!==axis(node,a,"s") ||
         axis(signal,o,"p")!==axis(node,a,"p")) continue;
      if(pair && !shape.every((n,i)=>n===rows[1].dims[i])) continue;
      const layout=pair?"d"+a:a;
      if(hints.layout && hints.layout!=="auto" && hints.layout!==layout) continue;
      combos.push({o,a,layout,component});
    }
  } else for(const o of allowed) combos.push({o,layout:"auto"});
  const matches=combos.filter(x=>(hints.order || !meta.axes || meta.axes===x.o) &&
    (!comparable || (hints.layout && hints.layout!=="auto") || rows.every(r=>!r.hint?.axes || r.hint.axes===x.a)));
  const conflict=meta.conflict || rows.some(r=>r.hint?.conflict) ||
    (pair && rows[0].hint?.unit!==rows[1].hint?.unit) || !matches.length;
  const valid=conflict || groupConflict ? [] : matches;
  const channels=unique(valid.map(x=>axis(signal,x.o,"c")||1));
  const channelAxis=unique(valid.map(x=>x.o.indexOf("c")+1));
  const components=unique(valid.map(x=>x.component));
  return {components,order:unique(valid.map(x=>x.o)), layout:unique(valid.map(x=>x.layout))||"auto",
    space:unique(valid.map(x=>x.o.includes("z")?"3":"2")),channels,channelAxis,
    count:valid.length,choices:[...new Set(valid.map(x=>x.o))],unit,group:meta.group??group,
    groupConflict,conflict,blocked:groupConflict || (!hints.xyz && packed && valid.some(x=>x.component===3)) || (!!signal && !combos.length),
    multiple:!!trajectory && !rows.length,override:!!((meta.axes && hints.order && meta.axes!==hints.order) ||
      (unit && hints.unit && unit!==hints.unit) || (nh.axes && hints.layout && hints.layout!=="auto" &&
      hints.layout!==(pair?"d":"")+nh.axes))};
}
if(typeof module!=="undefined") module.exports=inferMapping;
