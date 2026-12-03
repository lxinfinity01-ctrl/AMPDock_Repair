'use strict';
function molecularOverlapKey(pair,role){
  const key=pair[role]||'';
  return key.split(':').length>=3?key:key+(pair[role+'_atom']?':'+pair[role+'_atom']:'');
}
function molecularAtomSelection(model,atoms,keys){
  const wanted=new Set(keys);
  return {model,serial:atoms.filter(a=>wanted.has((a.chain||'_')+':'+a.resn+a.resi+(a.icode||'').trim()+':'+a.atom)).map(a=>a.serial)};
}
function molecularProblemTargets(data){
  const g=data.model?.interface||{},quality=data.input_quality||{};
  const confidence=[];
  for(const [role,model] of [['receptor',0],['candidate',1]]){
    const low=new Set(quality[role]?.residues_plddt_below_50||[]);
    for(const residue of g[role+'_residues']||[])if(low.has(residue))confidence.push({model,role,residue});
  }
  return {overlaps:g.clashes||[],confidence};
}
function molecularWorkspaceHtml(data,poseId){
  const m=data.model,g=m.interface,problems=molecularProblemTargets(data);
  return '<div class="molecule-risk" role="status"><strong>'+E(data.pose_evidence?.evidence_label||data.interpretation?.label||'证据不足，待评估')+' · 未验证结合</strong><span>'+E(poseId)+' · 成熟质控 '+E(data.pose_evidence?.mature_label||'未评估')+([data.input_quality?.receptor,data.input_quality?.candidate].some(q=>!q||q.mean_plddt==null)?' · 置信度未评估':'')+' · 范德华重叠 '+E(g.vdw_overlap_pairs)+' 对 · 严重过近 '+E(g.severe_pairs_below_2_angstrom)+' 对</span></div><div class="molecule-stage"><div id="molecule-canvas" class="molecule-canvas" aria-label="对接复合物三维结构"></div><p class="molecule-legend"><span class="legend-receptor">● 受体</span>　<span class="legend-candidate">● 候选</span>　红色：原子重叠；紫色：低置信残基。</p><div class="molecule-stage-actions"><button class="button small" id="molecule-global">显示完整模型</button><button class="button small" id="molecule-focus">聚焦界面</button><button class="button small" id="molecule-reset">重置视角</button></div><p id="molecule-status" aria-live="polite"></p></div><aside class="molecule-evidence" aria-label="构象证据与出图工具"><section><h3>定位本构象的问题</h3><div class="header-actions"><button class="button" id="molecule-overlap-focus" '+(problems.overlaps.length?'':'disabled')+'>查看 '+E(g.vdw_overlap_pairs)+' 对范德华重叠</button><button class="button" id="molecule-confidence-focus" '+(problems.confidence.length?'':'disabled')+'>定位 '+problems.confidence.length+' 个低置信界面残基</button></div><details id="molecule-problem-details"><summary>具体原子对与残基清单</summary><div class="molecule-problem-list">'+problems.overlaps.map((c,i)=>'<button class="button text small" data-overlap-index="'+i+'">'+E(molecularOverlapKey(c,'receptor'))+' ↔ '+E(molecularOverlapKey(c,'candidate'))+' · '+E(c.distance)+' Å</button>').join('')+(g.clash_details_truncated?'<p>原子对清单已截断，全部数量见原分析记录。</p>':'')+problems.confidence.map((r,i)=>'<button class="button text small" data-confidence-index="'+i+'">'+(r.model===0?'受体':'候选')+' '+E(r.residue)+' · pLDDT &lt;50</button>').join('')+'</div>'+([data.input_quality?.receptor,data.input_quality?.candidate].some(q=>!q||q.mean_plddt===null)?'<p>部分输入未提供可解释为 pLDDT 的置信度记录，不能据此断言没有低置信区域。</p>':'')+'</details></section><details class="molecule-controls" open><summary>显示与视角</summary><div class="molecule-toolbar"><label>显示 <select id="molecule-style"><option value="cartoon">Cartoon</option><option value="surface">分子表面</option><option value="sticks">重原子棍状</option><option value="interface">界面与骨架</option></select></label><label>背景 <select id="molecule-bg"><option value="white">白色</option><option value="dark">深色</option><option value="transparent">透明</option></select></label><label><input type="checkbox" id="molecule-labels">界面残基标签（最多 12）</label><label><input type="checkbox" id="molecule-contacts">接触距离（最多 8 对）</label><label><input type="checkbox" id="molecule-clashes">碰撞位置（最多 30 对）</label><button class="button small" id="molecule-standard-overall">标准整体丝带图</button><button class="button small" id="molecule-standard-interface">标准界面图</button></div></details><details><summary>方法与证据</summary><p>接触线表示距离，不代表氢键；表面颜色不表示静电势。结构修复后需重新评估。</p>'+(typeof poseMatureHtml==='function'?'<section aria-label="当前构象的成熟质控证据">'+poseMatureHtml(data.pose_evidence)+'</section>':'')+dockingInterpretationHtml(data.interpretation,data.interpretation_standard,{title:'原始几何筛查 · '+poseId,details:false,context:(data.sampling_interpretation||'')+' '+(data.repeat_interpretation||'')})+'<div class="molecule-toolbar"><button class="button" id="molecule-readout">下载当前构象解读</button><button class="button" id="molecule-show-problems">查看碰撞与界面</button><button class="button" data-action="ppi-evidence" data-analysis="'+E(data.analysis_id||'')+'">方法与补充证据</button></div>'+dockingStandardHtml(data.interpretation_standard)+'<p class="quiet">'+E(nativeScoreLabel(m))+' '+nativeScoreText(m)+' · 簇 '+E(m.cluster_id)+' · '+E(geometryNames[g.screen])+'。坐标哈希 '+E(m.sha256.slice(0,16))+'…</p></details><details><summary>浏览器当前视图 PNG</summary><p class="quiet">导出当前显示样式与视角，用于检查记录；正式图包在下方单独生成。</p><div class="molecule-toolbar"><label>导出尺寸 <select id="molecule-size"><option value="2400">2400 × 1800 px</option><option value="3600">3600 × 2700 px</option></select></label><button class="button" id="molecule-png">下载当前视图 PNG</button><button class="button" id="molecule-save">保存视角与图注 JSON</button><label class="button">载入视角<input id="molecule-load" type="file" accept=".json" hidden></label></div></details><details><summary>正式图包 · 后台生成</summary><p class="quiet">整体图、界面图、PyMOL 场景及来源记录。</p><button class="button" id="molecule-formal-export">生成正式高清图（300 dpi）</button><div id="molecule-formal-results" aria-live="polite"></div></details><button class="button" data-action="ppi-quality" data-id="'+E(data.run_id)+'">返回质量评估</button></aside>';
}
let molecularSession=null;
async function showMolecule(analysisId,poseId){
  const studyId=store.studyId,marker='molecule-'+analysisId+'-'+poseId;
  if(molecularSession)molecularSession.dispose();
  modal('分子查看与出图','拖动旋转，滚轮缩放',
    '<div class="modal-body" id="'+E(marker)+'">正在读取原子坐标…</div>','',true);
  let data;
  try{data=await api('/api/ppi-model?analysis='+encodeURIComponent(analysisId)+'&pose='+encodeURIComponent(poseId));}catch(error){if(store.studyId===studyId&&$('#'+marker))$('#'+marker).textContent='构象读取失败：'+error.message;return;}
  if(store.studyId!==studyId||!$('#modal').open||!$('#'+marker))return;
  if(!window.$3Dmol)throw Error('本地三维库未加载，请刷新页面。');
  const m=data.model,g=m.interface,standard=MOLECULAR_FIGURE_STANDARD;
  $('#'+marker).innerHTML=molecularWorkspaceHtml({...data,analysis_id:analysisId},poseId);
  $('#'+marker).classList?.add('molecule-workspace');
  const host=$('#molecule-canvas');let viewer;
  try{viewer=$3Dmol.createViewer(host,{backgroundColor:'white',antialias:true,preserveDrawingBuffer:true});}
  catch(error){$('#molecule-status').textContent='WebGL 初始化失败：'+error.message+'。仍可从质量评估下载 PDB。';return;}
  $3Dmol.setSyncSurface(true);
  viewer.addModel(data.receptor_pdb,'pdb');viewer.addModel(data.candidate_pdb,'pdb');
  let disposed=false,generation=0;
  let formalSignature='';
  function updateFormalFigures(){
    if(disposed||store.studyId!==studyId)return;
    const container=$('#molecule-formal-results');if(!container)return;
    const figures=(store.data?.ppi_figures||[]).filter(f=>f.analysis_id===analysisId&&f.pose_id===poseId&&f.model_sha256===m.sha256);
    const signature=JSON.stringify(figures.map(f=>[f.figure_id,f.bundle_file]));
    if(signature===formalSignature)return;formalSignature=signature;
    if(!figures.length){container.innerHTML='<p class="quiet">正式图使用当前所选构象与原始坐标；后台完成后在此显示预览和下载。</p>';return;}
    const figure=figures[0],download=file=>scopeApi('/api/download?file='+encodeURIComponent(file));
    container.innerHTML='<div class="molecule-toolbar"><a class="button" href="'+E(download(figure.bundle_file))+'" download>下载正式图 ZIP</a><a class="button" href="'+E(download(figure.metadata_file))+'" download>来源与相机 JSON</a>'+figure.exports.map(item=>'<a class="button" href="'+E(download(item.file))+'" download>'+E(item.label)+' PNG</a>').join('')+'</div><div style="display:flex;gap:12px;flex-wrap:wrap">'+figure.exports.map(item=>'<a href="'+E(download(item.file))+'" target="_blank" rel="noopener" style="flex:1;min-width:220px"><img src="'+E(download(item.file))+'" alt="'+E(item.label)+'；构象 '+E(poseId)+'" style="display:block;width:100%;max-width:440px;border:1px solid #d9e3e6"></a>').join('')+'</div><p class="quiet">2400 × 1800 px · 300 dpi</p>';
  }
  $('#molecule-formal-export').onclick=async()=>{
    const button=$('#molecule-formal-export');button.disabled=true;
    try{
      if(await submit('ppi_figure',{analysis_id:analysisId,pose_id:poseId})){
        if(!disposed&&store.studyId===studyId)$('#molecule-status').textContent='正式出图已进入后台任务；完成后可在此预览和下载。';
      }
    }finally{if(!disposed&&store.studyId===studyId)button.disabled=false;}
  };
  updateFormalFigures();
  const formalTimer=typeof setInterval==='function'?setInterval(updateFormalFigures,1500):null;
  const initialState={style:'cartoon',background:'white',contacts:false,clashes:false,labels:false};
  let state={...initialState};
  function interfaceSelection(model,keys){
    const set=new Set(keys);
    const serial=viewer.getModel(model).selectedAtoms({}).filter(a=>set.has((a.chain||'_')+':'+a.resn+a.resi+(a.icode||'').trim())).map(a=>a.serial);
    return {model,serial};
  }
  const recSelection=interfaceSelection(0,g.receptor_residues),ligSelection=interfaceSelection(1,g.candidate_residues);
  const select={or:[recSelection,ligSelection]};
  const atomElements=[0,1].map(model=>new Map(viewer.getModel(model).selectedAtoms({}).map(a=>[(a.chain||'_')+':'+a.resn+a.resi+(a.icode||'').trim()+':'+a.atom,a.elem])));
  const radii={C:1.70,N:1.55,O:1.52,S:1.80,P:1.80};
  async function renderStyle(){
    const version=++generation;viewer.removeAllSurfaces();viewer.removeAllShapes();viewer.removeAllLabels();
    viewer.setStyle({},{});
    const alpha=state.background==='transparent'?0:1,bg=state.background==='dark'?'#122b35':'white';
    viewer.setBackgroundColor(bg,alpha);
    [0,1].forEach(model=>{
      const color=model===0?standard.colors.receptor:standard.colors.candidate;
      viewer.setStyle({model},state.style==='sticks'?{stick:{radius:.14,color}}:{cartoon:{color,opacity:state.style==='interface' ? .5 : 1}});
    });
    if(state.style==='interface'||state.style==='surface'){
      viewer.addStyle(recSelection,{stick:{radius:.18,color:standard.colors.receptor}});
      viewer.addStyle(ligSelection,{stick:{radius:.18,color:standard.colors.candidate}});
    }
    if(state.labels){
      const labelAtoms=[...viewer.selectedAtoms(recSelection).map(a=>({...a,role:'R:'})),...viewer.selectedAtoms(ligSelection).map(a=>({...a,role:'L:'}))].filter(a=>a.atom==='CA').filter((a,i,list)=>list.filter(x=>x.role===a.role).indexOf(a)<6);
      for(const a of labelAtoms)viewer.addLabel(a.role+(a.chain||'_')+':'+a.resn+a.resi+(a.icode||''),{position:{x:a.x,y:a.y,z:a.z},fontSize:14,backgroundOpacity:0,showBackground:false,borderThickness:0,fontColor:state.background==='dark'?'#f5f6f7':'#17353b',inFront:true});
    }
    if(state.contacts){
      for(const c of g.contacts.slice(0,8)){
        const start={x:c.start[0],y:c.start[1],z:c.start[2]},end={x:c.end[0],y:c.end[1],z:c.end[2]};
        const overlap=(radii[atomElements[0].get(c.receptor+':'+c.receptor_atom)]||1.7)+(radii[atomElements[1].get(c.candidate+':'+c.candidate_atom)]||1.7)-c.distance>=g.vdw_overlap_cutoff_angstrom;
        const color=c.distance<2?'#d84e43':overlap?'#b47612':state.background==='dark'?'#b6e8ce':'#38634b';
        viewer.addLine({start,end,color,dashed:true});
        viewer.addLabel(c.distance.toFixed(2)+' Å',{position:{x:(start.x+end.x)/2,y:(start.y+end.y)/2,z:(start.z+end.z)/2},fontSize:13,backgroundOpacity:0,showBackground:false,borderThickness:0,fontColor:color,inFront:true});
      }
    }
    if(state.clashes){
      for(const c of g.clashes.slice(0,30)){
        viewer.addCylinder({start:{x:c.start[0],y:c.start[1],z:c.start[2]},end:{x:c.end[0],y:c.end[1],z:c.end[2]},radius:.18,color:'#d84e43'});
      }
    }
    viewer.render();
    if(state.style==='surface'){
      $('#molecule-status').textContent='正在生成分子表面…';
      await Promise.all([viewer.addSurface($3Dmol.SurfaceType.MS,{opacity:.65,color:'#287e9c'},{model:0}),viewer.addSurface($3Dmol.SurfaceType.MS,{opacity:.65,color:'#e4933f'},{model:1})]);
      if(disposed||version!==generation)return;
      viewer.render();$('#molecule-status').textContent='分子表面已生成；此颜色不表示静电势。';
    }else $('#molecule-status').textContent='模型已加载';
  }
  // 3Dmol's fit is height based; tall phone canvases need horizontal clearance.
  const viewportFit=()=>Math.min(1,host.clientWidth/Math.max(1,host.clientHeight));
  function fitSelection(selection={}){viewer.zoomTo(selection);const factor=viewportFit();if(factor<1)viewer.zoom(factor);}
  fitSelection();await renderStyle();const initialView=viewer.getView().slice();
  async function standardPreset(detail){
    state={style:detail?'interface':'cartoon',background:standard.background,labels:detail,contacts:false,clashes:detail};
    $('#molecule-style').value=state.style;$('#molecule-bg').value=state.background;
    $('#molecule-labels').checked=state.labels;$('#molecule-contacts').checked=false;$('#molecule-clashes').checked=state.clashes;
    $('#molecule-size').value=String(standard.width);
    await renderStyle();viewer.setView(initialView);fitSelection(detail&&g.residue_contact_count?select:{});viewer.render();
  }
  $('#molecule-standard-overall').onclick=()=>standardPreset(false);
  $('#molecule-standard-interface').onclick=()=>standardPreset(true);
  $('#molecule-show-problems').onclick=()=>standardPreset(true);
  const problems=molecularProblemTargets(data);
  async function focusProblem(kind,index){
    await standardPreset(true);
    const entries=kind==='overlap'?(index===undefined?problems.overlaps:[problems.overlaps[index]]):(index===undefined?problems.confidence:[problems.confidence[index]]);
    const selection=kind==='overlap'?{or:[molecularAtomSelection(0,viewer.getModel(0).selectedAtoms({}),entries.map(c=>molecularOverlapKey(c,'receptor'))),molecularAtomSelection(1,viewer.getModel(1).selectedAtoms({}),entries.map(c=>molecularOverlapKey(c,'candidate')))]}:{or:[interfaceSelection(0,entries.filter(c=>c.model===0).map(c=>c.residue)),interfaceSelection(1,entries.filter(c=>c.model===1).map(c=>c.residue))]};
    viewer.addStyle(selection,{stick:{radius:.22,color:kind==='overlap'?'#b63227':'#8d3daf'}});fitSelection(selection);viewer.render();
    $('#molecule-problem-details').open=true;
    $('#molecule-status').textContent=kind==='overlap'?'已聚焦记录中的重叠原子对；重叠筛查不等于完整立体化学验证。':'已聚焦已声明预测模型中 pLDDT <50 的界面残基；单体置信度不等于界面置信度。';
  }
  $('#molecule-overlap-focus').onclick=()=>focusProblem('overlap');
  $('#molecule-confidence-focus').onclick=()=>focusProblem('confidence');
  if(typeof document.querySelectorAll==='function'){
    for(const button of document.querySelectorAll('[data-overlap-index]'))button.onclick=()=>focusProblem('overlap',Number(button.dataset.overlapIndex));
    for(const button of document.querySelectorAll('[data-confidence-index]'))button.onclick=()=>focusProblem('confidence',Number(button.dataset.confidenceIndex));
  }

  $('#molecule-readout').onclick=()=>downloadBlob(new Blob(['# 当前构象解读\n\n构象：'+poseId+'\n分析：'+analysisId+'\n坐标 SHA-256：'+m.sha256+'\n\n## 当前构象的证据摘要\n\n'+(data.pose_evidence?JSON.stringify(data.pose_evidence,null,2):'未评估')+'\n\n## 原始几何筛查\n\n'+dockingInterpretationMarkdown(data.interpretation,data.interpretation_standard)+'\n\n'+data.sampling_interpretation+'\n'+data.repeat_interpretation],{type:'text/markdown;charset=utf-8'}),analysisId+'-'+poseId+'-interpretation.md');
  for(const [id,key] of [['molecule-style','style'],['molecule-bg','background'],['molecule-labels','labels'],['molecule-contacts','contacts'],['molecule-clashes','clashes']]){
    $('#'+id).onchange=async e=>{state[key]=e.target.type==='checkbox'?e.target.checked:e.target.value;try{await renderStyle()}catch(error){toast('分子显示失败：'+error.message,'error');}};
  }
  $('#molecule-global').onclick=()=>{fitSelection();viewer.render();};
  $('#molecule-focus').onclick=()=>{if(!g.residue_contact_count){toast('本构象未发现阈值内接触','warning');return;}fitSelection(select);viewer.render();};
  $('#molecule-reset').onclick=()=>{viewer.setView(initialView);viewer.render();};
  const metadata=()=>({schema:'ampdock-figure-v1',figure_standard:standard.schema,label_background:'transparent',interpretation:data.interpretation,representation:state.style==='interface'?'cartoon+sticks':state.style,analysis_id:analysisId,pose_id:poseId,model_sha256:m.sha256,view:viewer.getView(),display:state,export_dimensions:{width:Number($('#molecule-size').value),height:Number($('#molecule-size').value)*.75},
    caption:{receptor:'blue',candidate:'orange',score:nativeScore(m),score_name:nativeScoreLabel(m),cluster:m.cluster_id,contact_cutoff_angstrom:g.contact_cutoff_angstrom,vdw_overlap_cutoff_angstrom:g.vdw_overlap_cutoff_angstrom,limitations:g.limitations}});
  $('#molecule-save').onclick=()=>downloadBlob(new Blob([JSON.stringify(metadata(),null,2)],{type:'application/json'}),analysisId+'-'+poseId+'-view.json');
  $('#molecule-load').onchange=async e=>{
    try{
      const file=e.target.files[0];if(!file||file.size>65536)throw Error('视角文件过大或为空');
      const v=JSON.parse(await file.text());
      if(disposed||store.studyId!==studyId)return;
      if(v.schema!=='ampdock-figure-v1'||v.model_sha256!==m.sha256||!Array.isArray(v.view)||v.view.length!==initialView.length||!v.view.every(Number.isFinite))throw Error('视角文件与本构象不匹配或格式无效');
      if(!['cartoon','surface','sticks','interface'].includes(v.display?.style)||!['white','dark','transparent'].includes(v.display?.background)||typeof v.display.contacts!=='boolean'||typeof v.display.clashes!=='boolean')throw Error('显示设置无效');
      state={...v.display,labels:!!v.display.labels};
      if([2400,3600].includes(v.export_dimensions?.width))$('#molecule-size').value=String(v.export_dimensions.width);
      $('#molecule-style').value=state.style;$('#molecule-bg').value=state.background;$('#molecule-labels').checked=state.labels;$('#molecule-contacts').checked=state.contacts;$('#molecule-clashes').checked=state.clashes;
      await renderStyle();viewer.setView(v.view);viewer.render();
    }catch(error){toast(error.message,'error');}finally{e.target.value='';}
  };
  $('#molecule-png').onclick=async()=>{
    const button=$('#molecule-png'),width=Number($('#molecule-size').value),height=width*.75;
    button.disabled=true;
    const exportDisplay={...state};
    try{
      viewer.setWidth(width);viewer.setHeight(height);viewer.render();
      const uri=viewer.pngURI(),img=new Image();img.src=uri;await img.decode();
      if(disposed||store.studyId!==studyId)return;
      const canvas=document.createElement('canvas');canvas.width=width;canvas.height=height;
      const ctx=canvas.getContext('2d');ctx.drawImage(img,0,0,width,height);
      ctx.fillStyle=exportDisplay.background==='dark'?'#f5f6f7':'#17353b';ctx.font=Math.round(width/75)+'px sans-serif';
      ctx.fillText('AMPDock · '+poseId+' · '+E(nativeScoreLabel(m))+' '+nativeScoreText(m)+' · cluster '+m.cluster_id,width*.025,height*.05);
      ctx.font=Math.round(width/110)+'px sans-serif';ctx.fillText('Receptor: blue | Ligand: orange | '+(exportDisplay.style==='interface'?'Cartoon + interface sticks':'Representation: '+exportDisplay.style)+' | Exploratory pose',width*.025,height*.95);
      ctx.fillText('VdW overlaps: '+g.vdw_overlap_pairs+' | Heavy-atom pairs <2 A: '+g.severe_pairs_below_2_angstrom+' | Not a validated binding structure',width*.025,height*.975);
      const blob=await new Promise(resolve=>canvas.toBlob(resolve,'image/png'));
      if(!blob)throw Error('图片编码失败');
      downloadBlob(blob,analysisId+'-'+poseId+'.png');$('#molecule-status').textContent='已导出 '+width+' × '+height+' px PNG；可另存视角与图注用于复现。';
    }catch(error){toast('出图失败：'+error.message,'error');}
    finally{if(!disposed){const currentView=viewer.getView().slice();viewer.setWidth(host.clientWidth);viewer.setHeight(host.clientHeight);viewer.setView(currentView);viewer.render();button.disabled=false;}}
  };
  let lastViewportFit=viewportFit();
  const resize=new ResizeObserver(()=>{if(!disposed){const factor=viewportFit();viewer.resize();if(factor!==lastViewportFit)viewer.zoom(factor/lastViewportFit);lastViewportFit=factor;viewer.render();}});resize.observe(host);
  const observer=new MutationObserver(()=>{if(!host.isConnected||!$('#modal').open)dispose();});
  observer.observe($('#modal'),{childList:true,subtree:true,attributes:true,attributeFilter:['open']});
  function dispose(){if(disposed)return;disposed=true;if(formalTimer!==null)clearInterval(formalTimer);generation++;resize.disconnect();observer.disconnect();viewer.removeAllSurfaces();viewer.clear();}
  molecularSession={dispose};
}
