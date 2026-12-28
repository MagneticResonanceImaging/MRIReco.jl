// Optional integration check. The one-time URL travels through a private pipe.
const { chromium, firefox } = require("playwright-core");
const { spawn } = require("node:child_process");
const { createInterface } = require("node:readline");
const { once } = require("node:events");
const { resolve } = require("node:path");
const assert = require("node:assert/strict");

async function test() {
  const inspect=process.env.MRIUI_INSPECT==="1";
  const project = process.env.MRIUI_PROJECT || (inspect ? resolve(__dirname,"../..") : resolve(__dirname, ".."));
  const command = inspect ? `
    using MRIReco
    s=MRIReco.ui(port=0,open_browser=false,check_cuda=false)
    println(MRIReco.pairing_url(s))
    flush(stdout)
    wait(s)` : `
    using MRIRecoUI
    MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","mrd_reader.jl"))
    include(joinpath(pkgdir(MRIRecoUI),"test","multichannel_fixture.jl"))
    include(joinpath(pkgdir(MRIRecoUI),"test","siemens_fixture.jl"))
    include(joinpath(pkgdir(MRIRecoUI),"test","trajectory_fixture.jl"))
    if get(ENV,"MRIUI_WORKSPACE","")=="1"
      # Replace only the OS chooser in this test process.
      MRIRecoUI.include(joinpath(pkgdir(MRIRecoUI),"src","output_writer.jl"))
      @eval MRIRecoUI function picker_command(folder::Bool;trajectory=false)
        path = ENV[trajectory ? "TEST_TRAJECTORY" : folder ? "TEST_FOLDER" : "TEST_FILE"]
        paths=get(ENV,"MRIUI_PROBE","")=="1" && !trajectory && !folder ? [path,ENV["TEST_TRAJECTORY"]] : [path]
        Cmd([first(Base.julia_cmd().exec),"--startup-file=no","-e","foreach(println,ARGS)",paths...])
      end
    end
    if get(ENV,"MRIUI_S3_FILE","")=="1"
      include(joinpath(pkgdir(MRIRecoUI),"examples","spiral3d.jl"))
    end
    mktempdir() do folder
      radial=joinpath(folder,"radial.dat")
      synthetic_raid(radial;planar=true,pulseq=true,spatial=Float32[10,20,30,1,0,0,0])
      trajectory_fixture(radial;grid=16)
      synthetic_raid(joinpath(folder,"hidden_canary.DAT"); measurements=2,planar=true,edit_header=x->x*"PRIVATE_CANARY")
      synthetic_raid(joinpath(folder,"invalid.dat");changed=true)
      sample = joinpath(folder,"canary.mrd")
      MRIRecoUI.MRDReader.example(sample)
      cp(sample,joinpath(folder,"second.H5"))
      multichannel_fixture(joinpath(folder,"volume.mrd"); gains=get(ENV,"MRIUI_V09","")=="1" ? (1f0,0.5f0) : (1f0,))
      write(joinpath(folder,"unsupported.hdf5"),"unrelated")
      if get(ENV,"MRIUI_WORKSPACE","")=="1"
        ENV["TEST_FOLDER"]=folder
        if get(ENV,"MRIUI_ECHO","")=="1"
          batch=mkdir(joinpath(folder,"echoes"))
          cp(radial,joinpath(batch,"private_TE100us.dat"))
          cp(radial,joinpath(batch,"private_TE200us.dat"))
          get(ENV,"MRIUI_THREE_ECHO","")=="1" && cp(radial,joinpath(batch,"private_TE300us.dat"))
          ENV["TEST_FOLDER"]=batch
        end
        if get(ENV,"MRIUI_V07","")=="1"
          synthetic_raid(radial;echoes=2,adc=8,profiles=8,partitions=8,partial=true,
            edit_header=x->replace(x,"Resolution = 4"=>"Resolution = 8","Lines = 2"=>"Lines = 8","Partitions = 2"=>"Partitions = 8"))
        end
        ENV["TEST_FILE"]=get(ENV,"MRIUI_PROJECTS","")=="1" ? sample : radial
        get(ENV,"MRIUI_MPR","")=="1" && (ENV["TEST_FILE"]=joinpath(folder,"volume.mrd"))
        if get(ENV,"MRIUI_S3_FILE","")=="1"
          ENV["TEST_FILE"]=spiral_example(mkdir(joinpath(folder,"stack"))).out
        end
        ENV["TEST_TRAJECTORY"]=joinpath(folder,"trajectory.npy")
        nodes=zeros(Float32,2,4,2)
        nodes[1,:,1].=nodes[2,:,2].=Float32[0,2,5,9]
        if get(ENV,"MRIUI_PLANAR_PULSEQ","")=="1"
          synthetic_raid(radial;planar=true,pulseq=true,edit_header=h->replace(h,"lPartitions = 2"=>"lPartitions = 1","ucDimension = 2"=>"ucDimension = 4"))
        end
        if get(ENV,"MRIUI_V07_XYZ","")=="1"
          synthetic_raid(radial;adc=32,profiles=16,pulseq=true)
          nodes=zeros(Float32,3,32,32)
          for p in 1:32,j in 1:32
            z=(2p-33)/32
            t=(j-1)/31
            a=2pi*(p*0.381966+2t)
            nodes[:,j,p].=0.44t.*(sqrt(1-z*z)*cos(a),sqrt(1-z*z)*sin(a),z)
          end
        end
        MRIRecoUI.OutputWriter.npy(ENV["TEST_TRAJECTORY"],nodes)
        if get(ENV,"MRIUI_KSPACE","")=="1"
          ENV["TEST_FILE"]=joinpath(folder,"signal.npy")
          MRIRecoUI.OutputWriter.npy(ENV["TEST_FILE"],ones(ComplexF32,2,8,64))
          spiral=zeros(Float32,64,8,2)
          for i in 1:64,p in 1:8
            u=(i-1)/63
            z=0.44u*cispi(2*(3u+p/8))
            spiral[i,p,:].=(real(z),imag(z))
          end
          if get(ENV,"MRIUI_PROBE","")=="1"
            ENV["TEST_FILE"]=mv(ENV["TEST_FILE"],joinpath(folder,"renamed.dat"))
            ENV["TEST_TRAJECTORY"]=joinpath(folder,"coords.unknown")
            if get(ENV,"MRIUI_INFER","")=="1"
              H=MRIRecoUI.MRDReader.HDF5
              H.h5open(ENV["TEST_TRAJECTORY"],"w") do f
                if get(ENV,"MRIUI_XYZ","")=="1"
                  spiral=cat(spiral,Float32[(p-4)/16 for s in 1:64,p in 1:8];dims=3)
                  if get(ENV,"MRIUI_R3","")=="1"
                    for j in 1:8,i in 1:64
                      spiral[i,j,:].=0.4f0*((i-33)/32).*(cos(j),sin(j),cos(2j))
                    end
                  end
                end
                f["nodes"]=spiral
                H.attributes(f["nodes"])["axes"]="spd"
                H.attributes(f["nodes"])["units"]="cycles/pixel"
              end
            else
              MRIRecoUI.OutputWriter.JLD2.jldsave(ENV["TEST_TRAJECTORY"];nodes=spiral)
            end
          else
            MRIRecoUI.OutputWriter.npy(ENV["TEST_TRAJECTORY"],spiral)
          end
        end
        write(joinpath(folder,"a.c64"),ones(ComplexF32,16,12,2))
      end
      if get(ENV,"MRIUI_M24","")=="1" && haskey(ENV,"MRIUI_UTE_RAW")
        localdir=mkdir(joinpath(folder,"review"))
        ENV["TEST_FILE"]=joinpath(localdir,"source.dat")
        cp(ENV["MRIUI_UTE_RAW"],ENV["TEST_FILE"])
        cp(joinpath(dirname(ENV["MRIUI_UTE_RAW"]),"ktraj_data.npz"),joinpath(localdir,"ktraj_data.npz"))
      end
      s = serve(open_browser=false,input_root=folder,check_cuda=get(ENV,"MRIUI_M24_GPU","")=="1")
      println(pairing_url(s))
      flush(stdout)
      wait(s)
    end`;
  const server = spawn(process.env.JULIA || "julia",
    ["--startup-file=no", "--project=" + project, "-e", command],
    { stdio: ["ignore","pipe","inherit"], windowsHide: true });
  const exited = once(server, "exit");
  let browser;
  const watchdog = setTimeout(() => server.kill(), 720000);
  try {
    let link;
    for await (const line of createInterface({input: server.stdout})) {
      if (line.startsWith("http://127.0.0.1:") && line.includes("#")) {
        link = line;
        break;
      }
    }
    assert.ok(link, "Server did not produce a pairing link");
    browser = process.env.MRIUI_BROWSER==="firefox" ? await firefox.launch({headless:true}) :
      await chromium.launch({executablePath: process.env.CHROME, headless:true});
    const context=await browser.newContext();
    const page = await context.newPage();
    const outside = [];
    const errors = [];
    page.on("pageerror", err => {
      errors.push(err.message);
      if(process.env.MRIUI_M24==="1" || process.env.MRIUI_F08==="1") console.error(err.name,err.message.slice(0,120));
    });
    page.on("dialog", async native => {
      errors.push("Unexpected native browser dialog");
      await native.dismiss();
    });
    await context.route("**/*", route => {
      if (new URL(route.request().url()).origin === new URL(link).origin) return route.continue();
      outside.push("external request");
      return route.abort();
    });
    page.setDefaultTimeout(20000);
    const button = name => page.getByRole("button", {name, exact:true});
    const see = text => page.getByText(text, {exact:true}).waitFor();
    await page.goto(link);
    const press = async name => {
      const target = button(name);
      await target.waitFor();
      for (let i = 0; i < 25; i++) {
        if (await target.evaluate(el => el === document.activeElement)) {
          await page.keyboard.press("Enter");
          return;
        }
        await page.keyboard.press("Tab");
      }
      throw Error("Unreachable by keyboard: " + name);
    };
    const selected = action => page.locator('[data-action="' + action + '"][aria-pressed=true]').waitFor();
    await see("Reconstruct your data");
    if(process.env.MRIUI_M23==="1"){
      await page.setViewportSize({width:390,height:844});
      assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
      await press("Server");
      await page.locator("#compute-policy summary").press("Enter");
      await page.locator("#compute-device").waitFor();
      assert.equal(await page.locator("#compute-fields select").evaluateAll(xs=>xs.every(x=>x.labels.length>0)),true);
      await page.keyboard.press("Escape");
      assert.ok(await button("Server").evaluate(x=>x===document.activeElement));
      await page.setViewportSize({width:1280,height:800});
      await button("Open practice").click();
      await button("Reconstruct Cartesian phantom").click();
      await page.locator("#busy").waitFor();
      const [other]=await Promise.all([page.waitForEvent("popup"),page.evaluate(()=>{window.open(location.href,"_blank");})]);
      other.setDefaultTimeout(15000);
      await other.locator("#connection").filter({hasText:"Connected"}).waitFor();
      await other.locator("#server").click();
      await page.locator("#server").click();
      await page.locator("#control").click();
      await other.locator("#control:enabled").click();
      await other.locator("#control").filter({hasText:"Release control"}).waitFor();
      await other.keyboard.press("Escape");
      await page.close();
      for(let i=0;i<2;i++){
        await other.evaluate(()=>socket.close());
        await other.locator("#connection").filter({hasText:"Reconnecting"}).waitFor();
        await other.locator("#connection").filter({hasText:"Connected"}).waitFor();
      }
      await other.locator("#magnitude").waitFor({timeout:180000});
      assert.equal(await other.evaluate(()=>snapshot.compute.serial),1);
      await other.locator("#server").click();
      await other.locator("#stop").click();
      await other.getByRole("button",{name:"End session"}).click();
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("M23 keyboard, mobile, two-tab transfer, repeated recovery and single job passed",browser.version());
      return;
    }
    if(process.env.MRIUI_M24==="1"){
      page.setDefaultTimeout(150000);
      await button("Select file").click();
      const real=!!process.env.MRIUI_UTE_RAW;
      if(real && process.env.MRIUI_QUICK==="1"){
        await button("Reconstruct with defaults").click();
        await button("Validate and reconstruct").waitFor();
        assert.match(await page.locator("#alert-detail").innerText(),/15 channels/);
        await button("Validate and reconstruct").click();
        await page.locator("#demo-state").filter({hasText:"RSS magnitude"}).waitFor({timeout:240000});
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("Quick UTE reconstruction passed");
        return;
      }
      if(real){
        await button("Advanced settings").click();
        await page.locator("#dat-match").filter({hasText:"Suggested measurement 2"}).waitFor();
        assert.equal(await page.locator("#dat-measurement").inputValue(),"2");
        await button("Inspect measurement").click();
      }
      await page.locator("#dat-companions button").first().click();
      await page.locator("#trajectory-form").waitFor();
      if(real){
        assert.equal(await page.locator("#trajectory-nx").inputValue(),"128");
        assert.equal(await page.locator("#trajectory-units").inputValue(),"cycles/m");
      }else{
        await button("Use UTE example settings").click();
        await page.locator("#trajectory-layout").selectOption("dsp");
      }
      assert.ok(!await page.locator("#trajectory-confirm").isChecked());
      await page.locator("#trajectory-confirm").check();
      await button("Validate trajectory").click();
      await page.locator("#dat-trajectory select").selectOption("tv");
      await button("Reconstruct radial").click();
      await button("Confirm and reconstruct").click();
      await page.locator("#cg-panel").waitFor({timeout:240000});
      assert.match(await page.locator("#cg-title").innerText(),/TV/);
      await page.keyboard.press("Escape");
      await button("Pin as A").click();
      await button("Pin as B").click();
      await button("Compare (2)").click();
      await page.reload();
      await page.locator("#comparison").waitFor();
      await button("Close comparison").click();
      await button("Server").click();
      await button("Stop server").click();
      await button("End session").click();
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("M24 discovery, mapping, RSS to CS-TV and M22 comparison recovery passed");
      return;
    }
    if(process.env.MRIUI_M21==="1"){
      await button("Server").click();
      await page.locator("#compute-policy summary").click();
      assert.equal(await page.locator("#compute-device").inputValue(),"auto");
      await page.locator("#compute-device").selectOption("cpu");
      await page.locator("#compute-cache").selectOption("4");
      await page.locator("#compute-limit").selectOption("256");
      await button("Apply settings").click();
      await page.locator("#compute-current").filter({hasText:"CPU reference"}).waitFor();
      await page.keyboard.press("Escape");
      await button("Open practice").click();
      await button("Reconstruct Cartesian phantom").click();
      if(process.env.MRIUI_M22==="1"){
        await page.locator("#busy").waitFor();
        await page.reload();
        await page.locator("#busy").waitFor();
        await page.reload();
      }
      await button("Next slice").click({timeout:180000});
      await page.locator("#footer-view").filter({hasText:"Slice 4"}).waitFor();
      await button("Previous slice").click();
      await page.locator("#footer-view").filter({hasText:"Slice 3"}).waitFor();
      await button("Server").click();
      await page.locator("#compute-planes").filter({hasText:/[1-9] hits/}).waitFor();
      assert.match(await page.locator("#compute-last").innerText(),/CPU.*total/);
      await button("Clear display cache").click();
      await page.locator("#compute-planes").filter({hasText:"0 planes"}).waitFor();
      await button("Stop server").click();
      await button("End session").click();
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("M21 policy, timing and bounded display cache passed");
      return;
    }
    if(inspect){
      await button("Server").click();
      await page.locator("#engine-inspect summary").click();
      const plans=page.locator("#engine-plan");
      assert.equal(await plans.locator("option").count(),6);
      await plans.selectOption("multiCoil");
      assert.match(await page.locator("#engine-tree").innerText(),/MultiCoilReconstruction[\s\S]*LeastSquaresSolverParameter/);
      await plans.selectOption("direct");
      assert.doesNotMatch(await page.locator("#engine-tree").innerText(),/MultiCoilReconstruction/);
      await button("Stop server").click();
      await button("End session").click();
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("M20 integrated plan inspector passed");
      return;
    }
    if (process.env.MRIUI_ENGINE==="1") {
      await button("Server").click();
      await page.locator("#engine-source").filter({hasText:/MRIReco [\d.]+ · Julia [\d.]+ · Standalone · [0-9a-f]{12}/}).waitFor();
      assert.match(await page.locator("#engine-presets").innerText(), /Compatibility mode|Loadable RecoPlan presets/);
      await button("Stop server").click();
      await button("End session").click();
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("R00 browser diagnostics passed");
      return;
    }
    if (process.env.MRIUI_WORKSPACE==="1") {
      page.setDefaultTimeout(120000);
      if(process.env.MRIUI_V08==="1") {
        await button("Select file").click();
        await page.locator("#prep-apply").click();
        await page.locator("#file-run").click();
        await button("Advanced 3D reconstruction").click({timeout:200000});
        if(process.env.MRIUI_V09==="1"){
          await page.locator("#v8-mode").selectOption("joint");
          if(process.env.MRIUI_M19==="1"){
            await page.locator("#v8-basis").selectOption("poly");
            await page.locator("#v8-basis-rank").fill("1");
            await page.locator("#v8-beta").fill("0");
          }
          await page.locator("#v8-times input").first().fill("4");
          await page.locator("#v8-times input").last().fill("4");
          assert.match(await page.locator("#v8-order").innerText(),/distinct TE/);
          await page.locator("#v8-times input").last().fill("1");
          assert.match(await page.locator("#v8-order").innerText(),/Contrast 1 .1 ms.*Contrast 0 .4 ms/);
        } else await page.locator("#v8-method").selectOption("tv");
        await page.locator("#v8-it").fill("2");
        if(process.env.MRIUI_V09==="1") await page.locator("#v8-match").check();
        await button("Run 3D reconstruction").click();
        await button("Compare in 3D viewer").click({timeout:260000});
        await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
        assert.equal(await page.locator("#mpr-channel").inputValue(),"-1");
        if(process.env.MRIUI_V09==="1"){
          assert.deepEqual(await page.locator("#mpr-echo option").allTextContents(),["TE 1 ms","TE 4 ms"]);
          await page.locator("#mpr-echo").selectOption("2");
          await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
          await page.reload();
          await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
          assert.equal(await page.locator("#mpr-echo").inputValue(),"2");
          assert.equal(await page.locator("#mpr-channel").inputValue(),"-1");
        }
        await page.locator("#mpr-channel").selectOption("-2");
        await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
        await page.locator("#mpr-channel").selectOption("0");
        if(process.env.MRIUI_V09==="1"){
          await page.locator('#mpr-panels[aria-busy="false"]').waitFor();
          await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
          assert.equal(await page.locator("#mpr-echo").isVisible(),false);
          await page.locator("#mpr-channel").selectOption("-1");
          assert.equal(await page.locator("#mpr-echo").inputValue(),"2");
        }
        await button("Back to reconstruction").click();
        await button("Return to reconstruction").click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log(process.env.MRIUI_V09==="1"?"V09 joint volume and TE selector passed":"V08 MRD, 3D TV, maps and RSS comparison passed");
        return;
      }
      if(process.env.MRIUI_PLANAR_PULSEQ==="1"){
        await button("Select file").click();
        await page.locator("#dat-trajectory-title").filter({hasText:"2D sampling trajectory"}).waitFor();
        assert.equal(await page.locator("#dat-volume").isVisible(),false);
        await button("Select trajectory file").click();
        await page.locator("#ute-preset").waitFor();
        assert.equal(await page.locator("#trajectory-nz").isVisible(),false);
        assert.deepEqual(await page.locator("#trajectory-order option").allTextContents(),["XY","YX"]);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("Planar Pulseq XY trajectory controls passed");
        return;
      }
      if(process.env.MRIUI_V07==="1" || process.env.MRIUI_V07_XYZ==="1") {
        await button("Select file").click();
        if(process.env.MRIUI_V07_XYZ==="1"){
          await button("Select trajectory file").click();
          await page.locator("#trajectory-source").selectOption("nominal");
          await page.locator("#trajectory-units").selectOption("cycles/pixel");
          await page.locator("#trajectory-layout").selectOption("dsp");
          for(const [id,value] of Object.entries({nx:16,ny:12,nz:8,fx:160,fy:120,fz:80}))
            await page.locator("#trajectory-"+id).fill(String(value));
          await page.locator("#trajectory-confirm").check();
          await button("Validate trajectory").click();
          await page.locator("#dat-volume-note").filter({hasText:"Verified spiral"}).waitFor();
        } else {
          await page.locator("#dat-group").selectOption("2");
          await page.locator("#dat-zero").waitFor();
          assert.ok(await page.locator("#dat-volume-run").isDisabled());
          await page.locator("#dat-zero").check();
        }
        await button("Reconstruct Siemens volume").click();
        await button("Open 3D viewer").click({timeout:240000});
        await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
        await button("Back to reconstruction").click();
        await button("Return to reconstruction").click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log(process.env.MRIUI_V07_XYZ==="1" ? "V07 XYZ import and linked viewer passed" : "V07 selected echo, zero-fill confirmation and linked viewer passed");
        return;
      }
      if(process.env.MRIUI_S3_FILE==="1") {
        await button("Select file").click();
        await button("Reconstruct 3D spiral RSS").click({timeout:180000});
        await button("Open 3D viewer").click({timeout:240000});
        await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
        await button("Back to reconstruction").click();
        await button("Return to reconstruction").click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("V06 stack MRD to linked viewer passed");
        return;
      }
      if(process.env.MRIUI_G3S==="1") {
        await button("Open practice").click();
        await button("3D spiral lab").click();
        assert.equal(await page.locator("#g3s-plots canvas").count(),4);
        await page.locator("#g3s-mode").selectOption("cones");
        await page.locator("#g3s-count").selectOption("4");
        await page.locator("#g3s-coils").selectOption("4");
        await page.locator("#g3s-noise").selectOption("5");
        await button("Reconstruct spiral phantom").click();
        await button("Open 3D viewer").click({timeout:240000});
        await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
        await page.locator("#mpr-echo").selectOption("2");
        await page.locator("#mpr-position").filter({hasText:"0.4800"}).waitFor({timeout:10000});
        await page.locator("#mpr-channel").selectOption("2");
        await page.locator("#mpr-echo").selectOption("1");
        await button("Back to reconstruction").click();
        await button("Return to practice").click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("G3S lesson, RSS, source comparison and linked viewer passed");
        return;
      }
      if(process.env.MRIUI_G3R==="1") {
        await button("Open practice").click();
        await button("3D radial lab").click();
        assert.equal(await page.locator("#g3r-plots canvas").count(),4);
        await page.locator("#g3r-mode").selectOption("out");
        await page.locator("#g3r-count").selectOption("1024");
        await page.locator("#g3r-coils").selectOption("4");
        await page.locator("#g3r-angle").fill("75");
        await button("Reconstruct 3D phantom").click();
        await button("Open 3D viewer").click({timeout:240000});
        await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
        await page.locator("#mpr-echo").selectOption("2");
        await page.locator("#mpr-position").filter({hasText:"0.4800"}).waitFor({timeout:10000});
        await page.locator("#mpr-channel").selectOption("2");
        await page.locator("#mpr-echo").selectOption("1");
        await button("Back to reconstruction").click();
        await button("Return to practice").click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("G3R lesson, RSS, source comparison and linked viewer passed");
        return;
      }
      if(process.env.MRIUI_MPR==="1" && process.env.MRIUI_V10!=="1") {
        const position=text=>page.locator("#mpr-position").filter({hasText:text}).waitFor({timeout:30000});
        assert.ok(await page.locator("#volume-space").isHidden());
        await button("Open practice").click();
        await button("3D viewer demo").click({timeout:30000});
        await position("57 / 45 / 33");
        await page.locator("#mpr-x").fill("44");
        await button("Move crosshair").click();
        await position("44 / 45 / 33");
        await page.locator("#mpr-zoom").fill("200");
        await button("Reset view").click();
        await position("57 / 45 / 33");
        assert.equal(await page.locator("#mpr-zoom").inputValue(),"100");
        await button("Find marker").click();
        await position("32 / 29 / 44");
        assert.match(await page.locator("#mpr-position").textContent(),/-36 \/ -26.25 \/ 24 mm/);
        const planes=page.locator("#mpr-panels canvas");
        assert.equal(await planes.count(),3);
        await planes.nth(1).press("ArrowUp");
        await position("32 / 29 / 45");
        await planes.nth(2).press("Shift+PageDown");
        await position("27 / 29 / 45");
        assert.equal(await page.getByRole("slider",{name:"X slice",exact:true}).getAttribute("aria-valuetext"),"X slice 27 of 112");
        await button("Close sidebar").click();
        await position("27 / 29 / 45");
        await button("Open sidebar").click();
        await page.locator("#mpr-channel").selectOption("1");
        await page.locator("#mpr-mode").selectOption("1");
        await position("Phase");
        await page.locator("#mpr-echo").selectOption("2");
        await page.locator("#mpr-channel").selectOption("0");
        await position("Magnitude");
        assert.equal(await page.locator("#mpr-mode").inputValue(),"0");
        await page.locator("#mpr-width").fill("135");
        await page.locator("#mpr-zoom").fill("170");
        await page.reload();
        await position("27 / 29 / 45");
        assert.equal(await page.locator("#mpr-echo").inputValue(),"2");
        assert.equal(await page.locator("#mpr-width").inputValue(),"135");
        assert.equal(await page.locator("#mpr-zoom").inputValue(),"170");
        assert.equal(await page.evaluate(()=>sessionStorage.getItem("mrireco-view")),null);
        const timings=[];
        for(let i=0;i<5;i++){
          const start=performance.now();
          await planes.first().press("ArrowRight");
          await position((28+i)+" / 29 / 45");
          timings.push(Math.round(performance.now()-start));
        }
        console.log("Keyboard to readout ms",timings);
        await page.setViewportSize({width:390,height:844});
        assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
        await page.setViewportSize({width:1280,height:800});
        await button("Back to guided practice").click();
        await button("Back to reconstruction").click();
        assert.ok(await page.locator("#volume-space").isHidden());
        await button("Select file").click();
        await page.locator("#prep-apply").click();
        await page.locator("#file-run").click();
        await button("Open 3D viewer").click({timeout:180000});
        await position("Grid offset");
        await see("Plane XY");
        await page.locator("#mpr-channel").selectOption("2");
        await page.locator("#mpr-mode").selectOption("1");
        await position("Phase");
        await page.evaluate(()=>socket.close());
        await page.locator("#connection").filter({hasText:"Reconnecting"}).waitFor();
        await page.locator("#connection").filter({hasText:"Connected"}).waitFor();
        await position("Phase");
        assert.equal(await page.locator("#mpr-channel").inputValue(),"2");
        await button("Back to reconstruction").click();
        await page.locator("#demo-state").filter({hasText:"RSS magnitude"}).waitFor();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        await see("Server stopped");
        assert.equal(await page.locator("canvas, input[type=file], #project-settings").count(),0);
        assert.equal(await page.evaluate(()=>sessionStorage.getItem("mrireco-session")),null);
        console.log("V11 viewer reload, reconnection, keyboard, narrow layout and teardown passed");
        return;
      }
      if(process.env.MRIUI_LAB==="1") {
        assert.ok(await button("Sampling lab").isHidden());
        await button("Open practice").click();
        await button("Sampling lab").click();
        await page.locator("#lab-family").selectOption("spiral");
        await page.locator("#lab-factor").selectOption("4");
        await see("8 of 32 interleaves per slice");
        await page.locator("#lab-noise").fill("51");
        await button("Run experiment").click();
        assert.ok(await page.locator("#lab").isVisible());
        await page.locator("#lab-noise").fill("5");
        await page.locator("#lab-seed").fill("123");
        await page.locator("#lab-echo").check();
        await page.locator("#lab-spacing").fill("12");
        await button("Run experiment").click();
        await see("Spiral reconstruction");
        await page.locator("#slice-count").filter({hasText:/TE .* ms/}).waitFor({timeout:180000});
        await page.locator("#demo-state").filter({hasText:/magnitude/i}).waitFor({timeout:180000});
        assert.match(await page.locator("#run-details").textContent(),/8 of 32 interleaves.*5% RMS noise.*123/);
        await button("Projects").click();
        await button("Capture latest run").click();
        await page.locator("#project-settings").filter({hasText:"spiral"}).waitFor({state:"attached"});
        await page.locator("#projects").getByRole("button",{name:"Close",exact:true}).click();
        await button("Sampling lab").click();
        await button("Set full Cartesian baseline").click();
        await see("128 of 128 lines per slice");
        await page.locator("#lab-close").click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("Sampling lab browser passed");
        return;
      }
      if(process.env.MRIUI_PROJECTS==="1") {
        await button("Select file").click();
        await page.locator("#prep-apply").click();
        await page.locator("#file-run").click();
        if(process.env.MRIUI_V10==="1") await page.locator("#mpr-open").waitFor({timeout:200000});
        else await page.locator("#demo-state").filter({hasText:"magnitude"}).waitFor({timeout:180000});
        await button("Projects").click();
        await page.locator("#project-export").click();
        const download=async id=>{
          const [file]=await Promise.all([page.waitForEvent("download"),page.locator("#project-"+id).click()]);
          const text=require("node:fs").readFileSync(await file.path(),"utf8");
          assert.doesNotMatch(text,/canary|TEST_FOLDER/i);
          return text;
        };
        const text=await download("save");
        const saved=JSON.parse(text);
        assert.equal(saved.version,3);
        assert.equal(!!saved.volume,process.env.MRIUI_V10==="1");
        assert.ok((await download("script")).includes(require("node:crypto").createHash("sha256").update(text).digest("hex")));
        saved.runtime.digest="0".repeat(64);
        assert.equal(JSON.parse(await download("notebook")).nbformat,4);
        assert.match(await download("script"),/replay_project/);
        assert.doesNotMatch(await download("report"),/[a-f0-9]{64}/);
        await page.locator("#project-reset").click();
        await page.locator("#project-body").waitFor({state:"hidden"});
        await page.locator("#project-input").setInputFiles({name:"project.json",mimeType:"application/json",buffer:Buffer.from(JSON.stringify(saved))});
        await page.locator("#project-bindings button").click();
        await page.locator("#project-bindings button").filter({hasText:"Verified"}).waitFor();
        assert.ok(await button("Replay project").isDisabled());
        await page.locator("#project-review").check();
        await button("Replay project").click();
        await page.locator("#project-status").filter({hasText:"Replay complete"}).waitFor({timeout:180000});
        await page.locator("#projects").getByRole("button",{name:"Close",exact:true}).click();
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("Project browser replay passed");
        return;
      }
      if(process.env.MRIUI_KSPACE==="1") {
        await button("Select file").click();
        await page.locator("#array-panel").waitFor();
        assert.equal(await page.locator("#array-layout").inputValue(),"");
        if(process.env.MRIUI_XYZ==="1") {
          await page.locator("#array-layout").selectOption("xyz");
          await page.locator("#ks-companions button").click();
          await page.locator("#ks-catalog").filter({hasText:"64 x 8 x 3"}).waitFor();
          assert.equal(await page.locator("#array-order").inputValue(),"cps");
          await page.locator("#ks-depth").fill("12");
          for(const [i,n] of [16,16,140,140,60,2,63860000].entries())
            await page.locator("#dim-"+(i+3)).fill(String(n));
          await page.locator("#ks-confirm").check();
          await button("Prepare MRD").click();
          await page.locator("#volume-status").filter({hasText:"512 paired samples"}).waitFor();
          assert.equal(await page.locator("#volume-projections canvas").count(),3);
          assert.ok(await page.locator("#file-run").isHidden());
          if(process.env.MRIUI_R3==="1") {
            await button("Reconstruct 3D radial RSS").click();
            await button("Open 3D viewer").click({timeout:180000});
            await page.locator("#mpr-position").filter({hasText:"Grid offset"}).waitFor();
            await button("Back to reconstruction").click();
            await button("Return to reconstruction").click();
          } else await page.locator("#mrd-panel").getByRole("button",{name:"Close",exact:true}).click();
          await button("Server").click();
          await button("Stop server").click();
          await button("End session").click();
          assert.equal((await exited)[0],0);
          assert.deepEqual(errors,[]);
          assert.deepEqual(outside,[]);
          console.log(process.env.MRIUI_R3==="1" ? "V05 file import and radial RSS passed" : "V04 paired XYZ and three projections passed");
          return;
        }
        await page.locator("#array-layout").selectOption("cartesian");
        await page.locator("#ks-space").selectOption("3");
        await page.locator("#array-order").selectOption("zps");
        assert.equal(await page.locator("#ks-coordinates").isVisible(),false);
        await page.locator("#array-layout").selectOption("spiral");
        assert.ok(await button("Prepare MRD").isDisabled());
        await page.locator("#ks-space").selectOption("2");
        if(process.env.MRIUI_INFER==="1") {
          await page.locator("#ks-reset").click();
          assert.equal(await page.locator("#array-order").inputValue(),"");
          assert.ok(await button("Prepare MRD").isDisabled());
        } else {
          await page.locator("#array-order").selectOption("cps");
          assert.equal(await page.locator("#dim-2").inputValue(),"2");
        }
        for(const [i,n] of [16,16,140,140,10,2,63860000].entries())
          await page.locator("#dim-"+(i+3)).fill(String(n));
        if(process.env.MRIUI_PROBE==="1") {
          await page.locator("#ks-companions button").click();
          assert.doesNotMatch(await page.locator("#ks-companions").textContent(),/renamed|unknown/);
        } else await page.locator("#ks-pick").click();
        await page.locator("#ks-catalog").filter({hasText:"64 x 8 x 2"}).waitFor();
        if(process.env.MRIUI_INFER==="1") {
          assert.equal(await page.locator("#array-order").inputValue(),"cps");
          assert.equal(await page.locator("#dim-2").inputValue(),"2");
          assert.equal(await page.locator("#ks-layout").inputValue(),"spd");
          assert.equal(await page.locator("#ks-units").inputValue(),"cycles/pixel");
          await page.locator("#ks-confirm").check();
          await page.locator("#ks-units").selectOption("rad/m");
          assert.equal(await page.locator("#ks-confirm").isChecked(),false);
          await page.locator("#ks-swap").click();
          assert.equal(await page.locator("#array-order").inputValue(),"csp");
          await page.locator("#ks-undo").click();
          assert.equal(await page.locator("#array-order").inputValue(),"cps");
          await page.locator("#ks-reset").click();
          assert.equal(await page.locator("#ks-units").inputValue(),"cycles/pixel");
        } else await page.locator("#ks-units").selectOption("cycles/pixel");
        await page.locator("#ks-confirm").check();
        await button("Prepare MRD").click();
        await button("Reconstruct spiral").click();
        await button("Confirm and reconstruct").click();
        await page.locator("#demo-state").filter({hasText:"RSS magnitude"}).waitFor({timeout:180000});
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("K-space spiral workspace passed");
        return;
      }
      if (process.env.MRIUI_ECHO==="1") {
        await button("Select folder").click();
        await page.locator("#pick-list li").first().getByText("Open").click();
        await button("Select trajectory file").click();
        await button("Use UTE example settings").click();
        await page.locator("#trajectory-layout").selectOption("dsp");
        await page.locator("#trajectory-share").check();
        await page.locator("#trajectory-confirm").check();
        await button("Validate trajectory").click();
        await button("Reconstruct radial").waitFor();
        if (process.env.MRIUI_DICOM==="1") {
          await page.locator("#dat-geometry").click();
          assert.equal(await page.locator("#dcm-step").isVisible(),false);
          for (const [key,value] of Object.entries({x:1.09375,y:1.09375,thickness:10,v0:-59.453125,v1:-49.453125,v2:30,v3:0,v4:1,v5:0,v6:1,v7:0,v8:0}))
            assert.equal(Number(await page.locator("#dcm-"+key).inputValue()),value);
          assert.equal(await page.locator("#dcm-sequence").inputValue(),"");
          await page.locator("#dcm-sequence").selectOption("RM");
          await page.locator("#dcm-confirm").check();
          await page.locator("#dcm-enable").click();
          await page.locator("#dcm-off").waitFor();
          await button("Return to inspection").click();
        }
        await page.keyboard.press("Escape");
        await page.locator("#echo-panel > summary").click();
        const independent=process.env.MRIUI_INDEPENDENT==="1";
        assert.equal(await page.locator("#echo-shared").isChecked(),false);
        assert.match(await page.locator("#echo-explain").innerText(),/independent scans/);
        await page.locator("#echo-shared").check();
        assert.match(await page.locator("#echo-explain").innerText(),/relative brightness/);
        assert.equal(await page.locator("#echo-align").isChecked(),false);
        await page.locator("#echo-align").check();
        await page.locator("#echo-region").waitFor();
        await page.locator("#echo-region").check();
        await page.locator("#echo-align").uncheck();
        assert.equal(await page.locator("#echo-region").isChecked(),false);
        await button("Fill empty TE from name hints").click();
        await button("Copy first measurement to empty rows").click();
        const firstPosition=page.locator("#echo-inputs").getByLabel("Position").first();
        await firstPosition.fill("2");
        await page.locator("#echo-confirm").check();
        assert.ok(await button("Reconstruct series").isDisabled());
        await button("Order by verified TE").click();
        if(independent) {
          await page.locator("#echo-shared").uncheck();
          assert.ok(await page.locator("#echo-sort").isHidden());
        }
        if(process.env.MRIUI_M19==="1"){
          await page.locator("#echo-joint").check();
          assert.equal(await page.locator("#echo-method").inputValue(),"CG-SENSE");
          await page.locator("#echo-same").check();
          await page.locator("#echo-basis").selectOption("bins");
          await page.locator("#echo-bins").fill("1,2");
          await page.locator("#echo-confirm").check();
          assert.ok(await button("Reconstruct series").isDisabled());
          await page.locator("#echo-bins").fill("1,1");
        }
        if (process.env.MRIUI_REGISTER==="1") {
          await page.locator("#echo-align").check();
          await page.locator("#echo-guide").selectOption("selected");
          await page.locator("#echo-confirm").check();
          assert.ok(await button("Reconstruct series").isDisabled());
          await page.locator("#echo-region").check();
        }
        if(process.env.MRIUI_F08==="1"){
          await page.locator("#echo-advanced summary").click();
          await page.locator("#echo-field").selectOption("uniform");
          await page.locator("#echo-offset").fill("12");
          assert.ok(await button("Reconstruct series").isDisabled());
          await page.locator("#echo-verified").check();
        }
        await page.locator("#echo-confirm").check();
        assert.ok(await button("Reconstruct series").isEnabled(),await page.locator("#echo-check").innerText());
        await button("Reconstruct series").click();
        await page.waitForFunction(()=>["ready","failed","order","budget","binding","maps","mismatch","geometry","invalid","unreliable"].includes(snapshot.workspace.series.batch?.state),null,{timeout:300000});
        assert.equal(await page.evaluate(()=>snapshot.workspace.series.batch.state),"ready",await page.locator("#echo-status").innerText());
        await page.locator("#echo-result").waitFor();
        if(process.env.MRIUI_F08==="1") assert.match(await page.locator("#echo-mode").innerText(),/12 Hz/);
        if (process.env.MRIUI_DICOM==="1") {
          const [file]=await Promise.all([page.waitForEvent("download"),page.locator("#dcm-links button").first().click()]);
          assert.match(file.suggestedFilename(),/zip$/);
          assert.equal(await file.failure(),null);
          assert.equal(await page.locator("#dcm-off").isVisible(),false);
        }
        if(process.env.MRIUI_M19==="1"){
          await page.locator("#echo-independent").waitFor();
          assert.match(await page.locator("#echo-mode").innerText(),/bins-1.1/);
          await button("Projects").click();
          await button("Capture latest run").click();
          await page.locator("#project-settings").filter({hasText:"bins-1.1"}).waitFor({state:"attached"});
          await page.locator("#projects").getByRole("button",{name:"Close",exact:true}).click();
        }
        assert.equal(await page.locator("#echo-before").isVisible(),process.env.MRIUI_REGISTER==="1");
        assert.match(await page.locator("#echo-caption").innerText(),independent?/Independent gain/:/TE 0.1 ms/);
        assert.equal(await page.locator("#echo-curve").isHidden(),independent);
        await page.locator("#echo-frame").press("End");
        await page.getByText(process.env.MRIUI_THREE_ECHO==="1"?/Echo 3 .*TE 0.3 ms/:independent?/Image 2 .*Independent gain/:/Echo 2 .*TE 0.2 ms/).waitFor();
        assert.doesNotMatch(await page.locator("body").innerText(),/private_TE/);
        await button("Server").click();
        await button("Stop server").click();
        await button("End session").click();
        assert.equal((await exited)[0],0);
        assert.deepEqual(errors,[]);
        assert.deepEqual(outside,[]);
        console.log("Multi-echo workspace passed");
        return;
      }
      assert.equal(await button("Siemens data").count(),0);
      await button("Guided practice").click();
      await button("Siemens data").waitFor();
      await button("Reconstruction").click();
      await button("Siemens data").waitFor({state:"hidden"});
      await button("Select folder").click();
      await page.locator("#pick-list li").first().waitFor();
      await button("Select folder").click();
      const first=page.locator("#pick-list li").first();
      await first.getByText("Down").click();
      await page.locator("#pick-list li").nth(1).getByText("Open").click();
      await page.locator("#array-panel").waitFor();
      for (const [i,n] of [16,12,2,16,12,180,180,4,2,123000000].entries()) {
        if (i!==3 && i!==4) await page.locator("#dim-"+i).fill(String(n));
      }
      await page.locator("#array-form input[type=checkbox]").check();
      await button("Prepare MRD").click();
      await page.locator('#mrd-status[data-state="ready"]').waitFor({state:"attached"});
      await page.locator("#mrd-report").waitFor();
      await page.keyboard.press("Escape");
      await button("Select file").click();
      await page.locator("#dat-panel").waitFor();
      await page.locator("#dat-panel select option").first().waitFor({state:"attached"});
      assert.doesNotMatch(await page.locator("body").innerText(),/canary|radial[.]dat/i);
      await button("Select trajectory file").click();
      await button("Use UTE example settings").click();
      await page.locator("#trajectory-layout").selectOption("dsp");
      assert.match(await page.locator("#trajectory-catalog").textContent(),/2 x 4 x 2/);
      await page.locator("#trajectory-axis").selectOption("TE");
      await page.locator("#trajectory-value").fill("2");
      await page.locator("#trajectory-share").check();
      await page.locator("#trajectory-confirm").check();
      await button("Validate trajectory").click();
      await page.locator("#dat-trajectory > canvas").waitFor();
      assert.match(await page.locator("#dat-trajectory").textContent(),/8 ADC points/);
      await page.getByRole("slider",{name:"ADC sample"}).press("End");
      assert.match(await page.locator(".profile-review output").textContent(),/Sample 4/);
      await button("Edit mapping").click();
      await page.locator("#trajectory-form").waitFor();
      assert.equal(await page.locator("#dat-radial").count(),0);
      assert.equal(await page.locator("#trajectory-confirm").isChecked(),false);
      await page.locator("#trajectory-confirm").check();
      await button("Validate trajectory").click();
      await button("Reconstruct radial").waitFor();
      await page.locator("#frequency").fill("63860000");
      await button("Save MRD").click();
      await button("Save locally").click();
      await button("Open saved MRD").waitFor();
      await page.keyboard.press("Escape");
      await button("Server").click();
      await button("Stop server").click();
      await button("End session").click();
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("Folder ordering, array preparation, Siemens selection and trajectory validation passed");
      return;
    }
    assert.ok(await page.locator("#guide").isHidden());
    if (process.env.MRIUI_FIELD === "1") {
      await button("Open practice").click();
      await press("Explore coils");
      await press("Start coil practice");
      await button("B₀ / RSS").waitFor({timeout:130000});
      await button("B₀ / RSS").click();
      const run=button("Run Corrected RSS");
      assert.ok(await run.isDisabled());
      await page.locator("#cg-source").selectOption("csv");
      const [template]=await Promise.all([page.waitForEvent("download"),button("Download zero-map CSV").click()]);
      await page.locator("#cg-file").setInputFiles(await template.path());
      await page.locator("#cg-chart").waitFor();
      assert.ok(await run.isDisabled());
      await page.locator("#cg-verify").check();
      await run.click();
      await page.locator("#cg-state").filter({hasText:"Corrected RSS ready"}).waitFor({timeout:150000});
      await page.locator("#cg-plane").waitFor();
      assert.match(await page.locator("#cg-stats").textContent(),/adjoint.*csv.*Echo sample/);
      await button("Close Corrected RSS").click();
      await button("CG-SENSE").click();
      await page.locator("#cg-advanced summary").click();
      await page.locator("#cg-tol").fill("0");
      assert.ok(await button("Run CG-SENSE").isDisabled());
      await page.locator("#cg-tol").fill("0.0001");
      await page.locator("#cg-source").selectOption("uniform");
      await page.locator("#cg-offset").fill("25");
      await page.locator("#cg-verify").check();
      await button("Run CG-SENSE").click();
      await page.locator("#cg-state").filter({hasText:"CG-SENSE ready"}).waitFor({timeout:150000});
      assert.match(await page.locator("#cg-stats").textContent(),/Tolerance 0.0001.*uniform/);
      await button("Close CG-SENSE").click();
      await button("CS-TV").click();
      await page.locator("#cg-rho").fill("0.2");
      await page.locator("#cg-innerTol").fill("0.0002");
      await button("Run CS-TV").click();
      await page.locator("#cg-state").filter({hasText:"CS-TV ready"}).waitFor({timeout:150000});
      const stats=await page.locator("#cg-stats").textContent();
      for (const value of ["ρ 0.2","Inner CG 0.0002","Exact sample modulation"])
        assert.ok(stats.includes(value),value);
      await button("Compare results").click();
      await page.locator("#compare-table").filter({hasText:"Field operator"}).waitFor();
      await button("Close comparison").click();
      await button("Server").click();
      await button("Stop server").click();
      await press("End session");
      assert.equal((await exited)[0],0);
      assert.deepEqual(outside, []);
      assert.deepEqual(errors, []);
      console.log("B0 CSV, confirmation, direct RSS, uniform CG, ADMM and comparison settings passed");
      return;
    }
    if(process.env.MRIUI_M20==="1"){
      await button("Open practice").click();
      await press("Explore coils");
      await press("Start coil practice");
      await button("CG-SENSE").click({timeout:160000});
      const pnp=process.env.MRIUI_PNP==="1", label=pnp?"PnP":"CS-Wavelet";
      await page.locator("#cg-pair").selectOption(pnp?"pnp":"wavelet");
      await page.locator("#cg-plan summary").click();
      await page.locator("#cg-weighting").selectOption("uniform");
      if(pnp) assert.ok(await page.locator("#cg-normalization").isDisabled());
      else await page.locator("#cg-normalization").selectOption("absolute");
      assert.match(await page.locator("#cg-plan-info").innerText(),/NoNormalization.*Uniform/);
      assert.ok(await page.locator("#cg-tvsteps").isHidden());
      await button("Run "+label).click();
      await page.locator("#cg-state").filter({hasText:label+" ready"}).waitFor({timeout:220000});
      assert.match(await page.locator("#cg-stats").innerText(),pnp?/PlugAndPlayRegularization.*uniform.*absolute/:/L1Regularization.*uniform.*absolute/);
      await page.setViewportSize({width:360,height:720});
      assert.ok(await page.locator("#cg-panel").evaluate(e=>e.scrollWidth<=e.clientWidth));
      await button("Close "+label).click();
      await button("Projects").click();
      await button("Capture latest run").click();
      await page.locator("#project-settings").filter({hasText:pnp?"pnp":"wavelet"}).waitFor({state:"attached"});
      await button("Replay project").click();
      await page.locator("#project-status").filter({hasText:"Replay complete"}).waitFor({timeout:240000});
      await page.locator("#projects").getByRole("button",{name:"Close",exact:true}).click();
      await button("Server").click();
      await button("Stop server").click();
      await press("End session");
      assert.equal((await exited)[0],0);
      assert.deepEqual(errors,[]);
      assert.deepEqual(outside,[]);
      console.log("M20 mobile plan and replay passed",label);
      return;
    }
    if (process.env.MRIUI_TV_REPLAY === "1") {
      await button("Open practice").click();
      await press("Explore coils");
      await press("Start coil practice");
      await button("CS-TV").waitFor({timeout:130000});
      await button("CS-TV").click();
      const strength = page.locator("#cg-l2");
      for (const value of ["0.002","0.02"]) {
        await strength.fill(value);
        await button("Run CS-TV").click();
        await button("Cancel CS-TV").waitFor();
        await page.locator("#cg-state").filter({hasText:"CS-TV ready"}).waitFor({timeout:150000});
        await page.locator("#cg-plane").waitFor();
        assert.match(await page.locator("#cg-stats").textContent(),/multiCoil plan|MRIReco operators/);
      }
      await button("Restore previous settings").click();
      assert.equal(Number(await strength.inputValue()),0.002);
      await page.setViewportSize({width:360,height:720});
      assert.ok(await page.locator("#cg-panel").evaluate(e=>e.scrollWidth<=e.clientWidth));
      await button("Compare results").click();
      await page.locator("#compare-budget").filter({hasText:"3 of 3"}).waitFor();
      assert.deepEqual(outside, []);
      assert.deepEqual(errors, []);
      await button("Close comparison").click();
      await button("Server").click();
      await button("Stop server").click();
      await press("End session");
      assert.equal((await exited)[0],0);
      console.log("CS-TV weight replay and mobile panel passed");
      return;
    }
    const checkRail = async () => {
      await page.locator("#sidebar[open]").waitFor();
      assert.ok(await page.evaluate(() => {
        const rect = selector => document.querySelector(selector).getBoundingClientRect();
        const sidebar = rect("#sidebar");
        return Math.abs(sidebar.top-rect("header").bottom)<1 &&
          Math.abs(sidebar.bottom-rect("#page-footer").top)<1 &&
          document.querySelector("#sidebar").scrollWidth <= sidebar.width+1;
      }));
    };
    await checkRail();
    await page.setViewportSize({width:1024,height:420});
    await checkRail();
    await page.locator("#sidebar").evaluate(el => el.scrollTop=el.scrollHeight);
    assert.ok(await page.locator("#collapse").evaluate(el => el.getBoundingClientRect().top >= 0));
    await page.setViewportSize({width:1280,height:800});
    if (process.env.MRIUI_SCREENSHOT) await page.screenshot({path:process.env.MRIUI_SCREENSHOT,fullPage:true});
    assert.equal(new URL(page.url()).hash, "");
    await page.keyboard.press("Tab");
    await page.keyboard.press("Enter");
    assert.equal(await page.evaluate(() => document.activeElement.id), "workspace-title");
    await press("Inspect Siemens .dat");
    await page.locator("#dat-source option").nth(1).waitFor({state:"attached"});
    await press("Inspect file");
    await page.locator("#dat-measurement option").nth(2).waitFor({state:"attached",timeout:90000});
    assert.ok(await page.locator("#dat-detail").isHidden());
    await page.locator("#dat-measurement").selectOption("2");
    await press("Inspect measurement");
    await page.locator("#dat-detail").waitFor({timeout:90000});
    assert.match(await page.locator("#dat-coverage").textContent(),/Full Cartesian coverage/);
    assert.match(await page.locator("#dat-values").textContent(),/Recorded channels2/);
    assert.doesNotMatch(await page.locator("#dat-panel").textContent(),/canary/i);
    await page.setViewportSize({width:360,height:720});
    assert.ok(await page.locator("#dat-panel").evaluate(el=>el.scrollWidth<=el.clientWidth));
    assert.ok(await button("Save MRD").isDisabled());
    await page.locator("#frequency").fill("63860000");
    await button("Save MRD").click();
    await button("Save locally").click();
    await button("Open saved MRD").waitFor({timeout:120000});
    assert.match(await page.locator("#conversion-note").textContent(),/Verified every profile/);
    await button("Open saved MRD").click();
    await page.locator("#mrd-report").waitFor({timeout:90000});
    assert.match(await page.locator("#mrd-values").textContent(),/Recorded channels2/);
    await page.locator("#mrd-refresh").click();
    await page.locator("#mrd-source option").nth(4).waitFor({state:"attached"});
    await button("Close").click();
    await button("Inspect Siemens .dat").click();
    await page.locator("#dat-source").selectOption({index:2});
    await page.locator("#dat-result").waitFor({state:"hidden"});
    await press("Inspect file");
    await button("Check trajectory").waitFor({timeout:90000});
    assert.ok(await button("Save MRD").isHidden());
    await button("Check trajectory").click();
    await page.locator("#dat-trajectory > canvas").waitFor({timeout:90000});
    assert.match(await page.locator("#dat-trajectory").textContent(),/Nominal UTE.*8 ADC points.*Variable/);
    assert.ok(await page.locator("#dat-panel").evaluate(el=>el.scrollWidth<=el.clientWidth));
    await button("Reconstruct radial").click();
    await button("Review trajectory").click();
    await button("Reconstruct radial").click();
    await button("Confirm and reconstruct").click();
    await see("Radial reconstruction");
    await see("Local Siemens .dat");
    await page.locator("#demo-state").filter({hasText:"RSS magnitude"}).waitFor({timeout:180000});
    assert.match(await page.locator("#run-details").textContent(),/adjoint NUFFT/);
    assert.doesNotMatch(await page.locator("#dimensions").textContent(),/Fully sampled/);
    await button("Pin as A").click();
    await button("Pin as B").click();
    await button("Compare (2)").click();
    await page.locator("#delta").selectOption("2");
    await page.locator("#compare-status").filter({hasText:"Peak 0 signal"}).waitFor();
    await button("Close comparison").click();
    await button("Channel").click();
    await page.locator("#demo-state").filter({hasText:"Channel 1 magnitude"}).waitFor();
    await button("Phase").click();
    await page.locator("#demo-state").filter({hasText:"Channel 1 phase"}).waitFor();
    assert.ok(await page.locator("#cal-open").isHidden());
    assert.match(await page.locator("#cal-block").textContent(),/Cartesian calibration/);
    await button("Pin as C").click();
    await button("Compare (3)").waitFor();
    await button("Return to reconstruction").click();
    await button("Compare (3)").click();
    await page.locator("#delta").selectOption("3");
    await page.locator("#compare-status").filter({hasText:"Different representations"}).waitFor();
    assert.ok(await page.locator("#link-window").isDisabled());
    assert.ok(await page.locator("#comparison").evaluate(el=>el.scrollWidth<=el.clientWidth));
    await button("Remove C").click();
    await page.locator("#compare-budget").filter({hasText:"2 of 3"}).waitFor();
    await button("Clear pins").click();
    await page.locator("#comparison").waitFor({state:"hidden"});
    await button("Inspect Siemens .dat").click();
    await page.locator("#dat-source").selectOption({index:1});
    await page.locator("#dat-result").waitFor({state:"hidden"});
    await press("Inspect file");
    await page.locator('#dat-status[data-error="true"]').waitFor({timeout:90000});
    assert.match(await page.locator("#dat-status").textContent(),/receiver order/);
    await press("Clear report");
    await press("Close");
    await page.setViewportSize({width:1280,height:800});
    await press("Reconstruct my MRD");
    await page.locator("#mrd-source option").nth(3).waitFor({state:"attached"});
    const select = page.locator("#mrd-source");
    assert.ok(!(await select.textContent()).includes("canary"));
    assert.equal(await select.locator("option[value=example]").count(),0);
    await select.selectOption({index:0});
    await press("Load and inspect");
    await page.locator("#mrd-report").waitFor({timeout:90000});
    assert.match(await page.locator("#mrd-caption").textContent(),/\.mrd/);
    assert.match(await page.locator("#mrd-values").textContent(),/Recorded channels1/);
    if (process.env.MRIUI_MRD) await page.screenshot({path:process.env.MRIUI_MRD,fullPage:true});
    await page.setViewportSize({width:360,height:720});
    assert.ok(await page.locator("#mrd-panel").evaluate(el=>el.scrollWidth<=el.clientWidth));
    assert.match(await page.locator("#prep-preview").textContent(),/Full Cartesian grid/);
    await press("Prepare profiles");
    await page.locator("#prep-undo").waitFor();
    assert.equal(await page.locator("#prep-state").textContent(),"Prepared");
    assert.ok(await page.locator("#prep-group").isDisabled());
    assert.ok(await page.locator("#mrd-panel").evaluate(el=>el.scrollWidth<=el.clientWidth));
    await press("Undo preparation");
    await page.locator("#prep-apply").waitFor();
    assert.equal(await page.locator("#prep-state").textContent(),"Preview");
    await press("Clear inspection");
    await page.locator("#mrd-report").waitFor({state:"hidden"});
    await select.selectOption({index:2});
    await press("Load and inspect");
    await page.locator('#mrd-status[data-state="failed"]').waitFor({timeout:90000});
    assert.match(await page.locator("#mrd-status").textContent(),/ISMRMRD/);
    await press("Clear inspection");
    await page.locator('#mrd-status[data-state="idle"]').waitFor({state:"attached"});
    await select.selectOption({index:1});
    await press("Load and inspect");
    await page.locator("#mrd-report").waitFor({timeout:90000});
    await press("Prepare profiles");
    await press("Reconstruct selected image");
    await page.getByText("Magnitude image ready",{exact:true}).waitFor({timeout:180000});
    await see("Local MRD");
    assert.ok(await page.locator(".slice-nav").isHidden());
    assert.ok(await page.locator("#recipe-button").isHidden());
    const fileCanvas = page.locator("#magnitude");
    assert.deepEqual(await fileCanvas.evaluate(c => [c.width,c.height,
      ...[[0,0],[24,7],[12,16]].map(([x,y])=>c.getContext("2d").getImageData(x,y,1,1).data[0])]),[32,32,0,255,137]);
    await button("Phase").click();
    await see("Phase image ready");
    await page.locator("#crop").check();
    assert.equal(await fileCanvas.getAttribute("width"),"24");
    await button("Reset display").click();
    await see("Magnitude image ready");
    await button("Return to reconstruction").click();
    await see("Reconstruct your data");
    await press("Reconstruct my MRD");
    assert.ok(await page.locator("#mrd-report").isHidden());
    await select.selectOption({index:4});
    await press("Load and inspect");
    await page.locator("#mrd-report").waitFor({timeout:90000});
    await press("Prepare profiles");
    await press("Reconstruct with RSS");
    const fileStatus = text => page.locator("#demo-state").filter({hasText:text}).waitFor({timeout:150000});
    await fileStatus("RSS magnitude");
    assert.equal(await page.locator("#slice").inputValue(),"3");
    assert.ok(await button("Phase").isDisabled());
    assert.ok(await button("Sensitivity").isHidden());
    const pixel = () => fileCanvas.evaluate(c=>c.getContext("2d").getImageData(6,10,1,1).data[0]);
    assert.equal(await pixel(),170);
    await page.locator("#coil-channel").selectOption("2");
    await fileStatus("Channel 2 magnitude");
    assert.equal(await pixel(),120);
    await button("Phase").click();
    await fileStatus("Channel 2 phase");
    await button("Next slice").click();
    await see("Channel 2 phase / Slice 4 of 5");
    await button("RSS").click();
    await see("RSS magnitude / Slice 4 of 5");
    assert.ok(await button("Phase").isDisabled());
    await button("Next slice").click();
    await see("RSS magnitude / Slice 5 of 5");
    assert.equal(await pixel(),255);
    assert.ok(await button("Next slice").isDisabled());
    await button("Reset display").click();
    await see("RSS magnitude / Slice 3 of 5");
    assert.equal(await pixel(),170);
    assert.ok(await page.evaluate(() => document.body.scrollWidth <= innerWidth));
    await button("Return to reconstruction").click();
    await see("Reconstruct your data");
    await page.setViewportSize({width:1280,height:800});
    await checkRail();
    await button("Guided practice").click();
    await press("Inspect example MRD");
    assert.equal(await select.locator("option").count(),1);
    assert.equal(await select.inputValue(),"example");
    await press("Load and inspect");
    await page.locator("#mrd-report").waitFor({timeout:90000});
    await press("Close");
    await see("Choose a practice dataset");
    assert.ok(await page.locator("#workspace").isHidden());
    assert.ok(await page.locator('[data-action=step5]').isDisabled());
    await press("Help");
    await see("Practice guide");
    await page.keyboard.press("Escape");
    await press("Continue");
    await press("Check sample");
    await press("CG-SENSE");
    await selected("method2");
    await press("Compare methods");
    await press("Review choices");
    await press("Finish practice");
    await see("Practice complete");
    await page.reload();
    await button("Open practice").click();
    await see("Practice complete");
    await press("Source Complete");
    await see("Choose a practice dataset");
    await press("Radial");
    await see("Switch to Radial?");
    await press("Stay here");
    await selected("source1");
    await press("Radial");
    await press("Switch sample");
    await selected("source2");
    assert.ok(await page.locator('[data-action=step2]').isDisabled());
    await page.setViewportSize({width:360,height:720});
    await press("Open sidebar");
    assert.equal(await page.locator("#sidebar").evaluate(el=>el.clientHeight),720);
    await press("Hide sidebar");
    assert.ok(await page.locator("#sidebar").isHidden());
    await press("Continue");
    await press("Check sample");
    await see("Sample positions are missing");
    assert.equal(await page.evaluate(() => document.activeElement.id), "issue");
    await press("Attach example coordinates");
    await press("Retry check");
    await press("CS-TV");
    await selected("method3");
    await press("Compare methods");
    await see("Compare the approaches");
    assert.ok(await page.evaluate(() => document.body.scrollWidth <= innerWidth));
    await press("Open sidebar");
    await press("Reset practice");
    await see("Start over?");
    assert.equal(await page.evaluate(() => document.activeElement.textContent),"Keep practicing");
    await page.keyboard.press("Escape");
    await button("Reset practice").waitFor();
    await press("Reset practice");
    await see("Start over?");
    assert.ok(await page.locator("#ui-alert").evaluate(el => el.scrollWidth <= el.clientWidth));
    if (process.env.MRIUI_ALERT) {
      await page.setViewportSize({width:1280,height:800});
      await page.screenshot({path:process.env.MRIUI_ALERT,animations:"disabled"});
    }
    await press("Start over");
    await selected("source1");
    await press("Reconstruct Cartesian phantom");
    await see("Cartesian reconstruction");
    assert.ok(await button("Running…").isDisabled());
    await press("Help");
    await see("Practice guide");
    await page.keyboard.press("Escape");
    await page.reload();
    await see("Cartesian reconstruction");
    await page.getByText("Magnitude image ready",{exact:true}).waitFor({timeout:300000});
    assert.equal(await page.locator("#stages .done").count(),5);
    const samples = () => page.locator("#magnitude").evaluate(c => {
      const ctx = c.getContext("2d");
      return [[21,16],[79,87],[0,0],[49,50]].map(([x,y]) => ctx.getImageData(x,y,1,1).data[0]);
    });
    assert.deepEqual(await samples(),[255,240,0,33]);
    await button("Pin as A").click();
    await button("Pin as B").click();
    await button("Compare (2)").click();
    const field=name=>page.getByLabel(name,{exact:true});
    await field("A Slice").fill("4");
    await field("A Slice").press("Enter");
    assert.equal(await field("B Slice").inputValue(),"4");
    await field("B Width").press("Home");
    assert.equal(await field("A Width").inputValue(),"1");
    await page.locator("#link-slices").uncheck();
    await field("A Slice").fill("1");
    await field("A Slice").press("Enter");
    await page.locator("#delta").selectOption("2");
    await page.locator("#compare-status").filter({hasText:"Select the same slice"}).waitFor();
    await button("Clear pins").click();
    await page.locator("#comparison").waitFor({state:"hidden"});
    assert.ok(await page.evaluate(() => document.body.scrollWidth <= innerWidth));
    await page.setViewportSize({width:1280,height:800});
    await checkRail();
    if (process.env.MRIUI_RESULT) await page.screenshot({path:process.env.MRIUI_RESULT,fullPage:true});
    const width = () => page.locator("#magnitude").evaluate(c => c.clientWidth);
    const before = await width();
    await button("Close sidebar").click();
    assert.ok(await width() > before);
    await button("Open sidebar").click();
    await button("Next slice").click();
    await see("Slice 4 of 5 · magnitude");
    assert.notDeepEqual(await samples(),[255,240,0,33]);
    await page.locator("#slice").fill("1");
    await page.locator("#slice").press("Enter");
    await see("Slice 1 of 5 · magnitude");
    assert.ok(await button("Previous slice").isDisabled());
    await button("Phase").click();
    await see("Phase image ready");
    if (process.env.MRIUI_PHASE) await page.screenshot({path:process.env.MRIUI_PHASE,fullPage:true});
    await page.locator("#crop").check();
    assert.equal(await page.locator("#magnitude").getAttribute("width"),"96");
    await page.locator("#width").press("Home");
    await page.locator("#center").press("End");
    await button("Reset display").click();
    await see("Slice 3 of 5 · magnitude");
    assert.deepEqual(await samples(),[255,240,0,33]);
    await button("Julia recipe").click();
    const script = await page.locator("#recipe").inputValue();
    assert.match(script,/MRIReco.reconstruction\(/);
    assert.ok(!script.includes("include("));
    await button("Copy recipe").click();
    await page.locator("#copy-status:not(:empty)").waitFor();
    const [file] = await Promise.all([page.waitForEvent("download"),button("Save .jl").click()]);
    assert.equal(file.suggestedFilename(),"phantom.jl");
    if (process.env.MRIUI_SCRIPT) await file.saveAs(process.env.MRIUI_SCRIPT);
    await page.keyboard.press("Escape");
    await page.reload();
    await see("Magnitude image ready");
    assert.deepEqual(await samples(),[255,240,0,33]);
    await press("Return to practice");
    await see("Choose a practice dataset");
    const seeCoil = text => page.locator("#demo-state").filter({hasText:text}).waitFor();
    await press("Explore coils");
    await press("Start coil practice");
    await page.locator("#demo-state").filter({hasText:"RSS magnitude"}).waitFor({timeout:130000});
    assert.ok(await button("Phase").isDisabled());
    assert.ok(await page.locator(".slice-nav").isHidden());
    const rss = await samples();
    await button("Channel").click();
    await seeCoil("Channel 1 magnitude");
    const firstCoil = await samples();
    assert.notDeepEqual(firstCoil,rss);
    await page.locator("#coil-channel").selectOption("5");
    await seeCoil("Channel 5 magnitude");
    assert.notDeepEqual(firstCoil,await samples());
    await button("Sensitivity").click();
    await seeCoil("Estimated sensitivity 5 / magnitude");
    await button("Phase").click();
    await seeCoil("Estimated sensitivity 5 / phase");
    await page.locator("#map-source").selectOption("3");
    await seeCoil("Reference sensitivity 5 / phase");
    await page.setViewportSize({width:360,height:720});
    assert.ok(await page.evaluate(() => document.body.scrollWidth <= innerWidth));
    await button("Reset display").click();
    await seeCoil("RSS magnitude");
    assert.deepEqual(await samples(),rss);
    await button("Calibrate coils").click();
    assert.ok(await page.locator("#cal-white").isDisabled());
    await page.locator("#cal-rank").selectOption("4");
    await button("Estimate maps").click();
    await page.locator("#cal-state").filter({hasText:"ESPIRiT ready"}).waitFor({timeout:150000});
    await page.locator("#cal-plane").waitFor();
    assert.match(await page.locator("#cal-statistics").textContent(),/Retained energy/);
    assert.equal(await page.locator("#cal-channel option").count(),4);
    await page.locator("#cal-channel").selectOption("3");
    await page.locator("#cal-mode").selectOption("phase");
    await page.locator("#cal-caption").filter({hasText:"radians"}).waitFor();
    await page.locator("#cal-kind").selectOption("value");
    await page.locator("#cal-caption").filter({hasText:"Leading eigenvalue"}).waitFor();
    assert.ok(await page.locator("#cal-panel").evaluate(e=>e.scrollWidth<=e.clientWidth));
    await button("Close calibration").click();
    await button("CG-SENSE").click();
    assert.equal(await page.locator("#cg-map").inputValue(),"espirit");
    await page.locator("#cg-limit").fill("0");
    assert.ok(await button("Run CG-SENSE").isDisabled());
    await button("Restore preset").click();
    await button("Run CG-SENSE").click();
    await page.locator("#cg-state").filter({hasText:"CG-SENSE ready"}).waitFor({timeout:180000});
    await page.locator("#cg-plane").waitFor();
    assert.match(await page.locator("#cg-stats").textContent(),/CGNR.*4 channels.*Effective L2/);
    await page.locator("#cg-mode").selectOption("phase");
    await page.locator("#cg-caption").filter({hasText:"radians"}).waitFor();
    await page.locator("#cg-limit").fill("2");
    await button("Reuse last settings").click();
    assert.equal(await page.locator("#cg-limit").inputValue(),"10");
    assert.ok(await page.locator("#cg-panel").evaluate(e=>e.scrollWidth<=e.clientWidth));
    await button("Compare results").click();
    await page.locator("#compare-budget").filter({hasText:"2 of 3"}).waitFor();
    await page.locator("#delta").selectOption("2");
    await page.locator("#compare-status").filter({hasText:"Transformed coil basis"}).waitFor();
    await button("Close comparison").click();
    await button("CS-TV").click();
    assert.equal(await page.locator("#cg-map").inputValue(),"espirit");
    await page.locator("#cg-tvsteps").fill("0");
    assert.ok(await button("Run CS-TV").isDisabled());
    await button("Restore preset").click();
    await button("Run CS-TV").click();
    await page.locator("#cg-state").filter({hasText:"CS-TV ready"}).waitFor({timeout:180000});
    await page.locator("#cg-plane").waitFor();
    assert.match(await page.locator("#cg-stats").textContent(),/ADMM.*4 channels.*Effective TV/);
    await page.locator("#cg-l2").fill("0.02");
    await button("Reuse last settings").click();
    assert.equal(Number(await page.locator("#cg-l2").inputValue()),0.002);
    await button("Compare results").click();
    await page.locator("#compare-budget").filter({hasText:"3 of 3"}).waitFor();
    await button("Clear pins").click();
    await page.locator("#comparison").waitFor({state:"hidden"});
    await button("Calibrate coils").click();
    await button("Clear calibration").click();
    await page.locator("#cal-result").waitFor({state:"hidden"});
    await button("Close calibration").click();
    assert.deepEqual(await samples(),rss);
    await button("Return to practice").click();
    await page.setViewportSize({width:1280,height:800});
    await see("Choose a practice dataset");
    await press("Server");
    await see("Your server is ready");
    await see("Idle");
    await button("Run check").click();
    await see("Running");
    await page.reload();
    await see("Reconstruct your data");
    await button("Server").click();
    await see("Running");
    assert.match(await page.locator("#count").innerText(), /^Job 1 /);
    await button("Cancel check").click();
    await see("Cancelled");
    await button("Release control").click();
    await see("Read-only session");
    await button("Take control").click();
    await see("Your server is ready");
    await page.setViewportSize({width:360,height:720});
    assert.ok(await page.evaluate(() => document.body.scrollWidth <= innerWidth));
    await button("Run check").click();
    await see("Running");
    await button("Stop server").click();
    await see("End this session?");
    await press("Stay connected");
    await button("Stop server").click();
    await press("End session");
    await see("Server stopped");
    assert.equal((await exited)[0], 0);
    assert.deepEqual(outside, []);
    assert.deepEqual(errors, []);
    console.log("CS-TV, CG-SENSE, ESPIRiT, linked comparison, native radial RSS, Siemens conversion and readback, multichannel MRD RSS, coil practice, MRD file reconstruction, practice, viewer, recipe, sidebar and lifecycle passed on " + browser.browserType().name()+" "+browser.version());
  } finally {
    clearTimeout(watchdog);
    if (server.exitCode === null) server.kill();
    await browser?.close();
  }
}
test().catch(err => {
  console.error(String(err).replace(/#[0-9a-f]{64}/g, "#[redacted]"));
  process.exitCode = 1;
});
