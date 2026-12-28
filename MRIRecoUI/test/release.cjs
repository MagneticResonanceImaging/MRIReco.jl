// Source-only checks. Run from any working directory with Node.js.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const root = path.resolve(__dirname,"..");
const asset = name => fs.readFileSync(path.join(root,"assets",name),"utf8");
const html = asset("index.html");
const ids = [...html.matchAll(/\sid="([^"]+)"/g)].map(m=>m[1]);
assert.equal(ids.length,new Set(ids).size,"Duplicate element ID");
for(const [,id] of html.matchAll(/(?:for|aria-controls|aria-labelledby|aria-describedby)="([^"]+)"/g)){
  for(const name of id.split(/\s+/)) assert.ok(ids.includes(name),name);
}
assert.ok(html.includes('lang="en"'));
for(const [,src] of html.matchAll(/(?:src|href)="([^"]+)"/g)){
  assert.ok(/^\/(?!\/)|^#/.test(src),"Only local assets are allowed");
  if(src.endsWith(".js")) new vm.Script(asset(src.slice(1)),{filename:src});
}
for (const folder of ["assets","src","test","examples","bin","cuda"]){
  function check(dir){
    for(const item of fs.readdirSync(dir,{withFileTypes:true})){
      const file=path.join(dir,item.name);
      assert.ok(!item.isSymbolicLink(),"Unexpected symlink");
      if(item.isDirectory()) {check(file);continue;}
      assert.ok(!/\.(dat|mrd|h5|hdf5|npz|npy|jld2|dcm|nii|gz|zip|log|csv|mat|ipynb)$/i.test(item.name),"Private or generated data in source tree");
      assert.ok(!/^prd[-_.]/i.test(item.name),"Keep plans private");
      const text=fs.readFileSync(file,"utf8");
      assert.ok(!/TIBIA-\d{14}|meas_MID\d+_FID\d+/i.test(text),"Acquisition identifier");
    }
  }
  check(path.join(root,folder));
}
for(const file of fs.readdirSync(root).filter(name=>name.endsWith(".md"))){
  for(const [,link] of fs.readFileSync(path.join(root,file),"utf8").matchAll(/\]\(([^)#\s]+)(?:#[^)]*)?\)/g)){
    if(!/^https?:/.test(link)) assert.ok(fs.existsSync(path.resolve(root,link)),file+" → "+link);
  }
}
console.log("Local assets, HTML references, syntax, source hygiene and documentation links passed");
