(() => {
  const $ = id => document.getElementById(id);
  const state = { reference: null, unknown: null, result: null };
  function parse(text) {
    const lines = text.trim().split(/\r?\n/); if (lines.length < 2) throw Error('Table needs a header and data rows.');
    const delim = lines[0].includes('\t') ? '\t' : ',';
    const split = line => { const out=[]; let cell='', quote=false; for(let i=0;i<line.length;i++){const c=line[i];if(c==='"'&&line[i+1]==='"'&&quote){cell+='"';i++;}else if(c==='"')quote=!quote;else if(c===delim&&!quote){out.push(cell.trim());cell='';}else cell+=c;}out.push(cell.trim());return out;};
    const headers=split(lines[0]).map((x,i)=>x||`column_${i+1}`); if(new Set(headers).size!==headers.length)throw Error('Column names must be unique.');
    const rows=lines.slice(1).filter(Boolean).map((line,i)=>{const vals=split(line);if(vals.length!==headers.length)throw Error(`Row ${i+2} has the wrong number of fields.`);return Object.fromEntries(headers.map((h,j)=>[h,vals[j]]));});
    return {headers,rows};
  }
  function parseSpectrumText(text,fileName){
    const lines=text.split(/\r?\n/),meta={};let dataStart=-1;
    for(let i=0;i<lines.length;i++){const m=lines[i].match(/^\s*([^:]+):\s*(.*?)\s*$/);if(m){meta[m[1].trim().toLowerCase()]=m[2].trim();continue;}if(/^\s*[+-]?(?:\d+\.?\d*|\.\d+)\s+[+-]?(?:\d+\.?\d*|\.\d+)/.test(lines[i])){dataStart=i;break;}}
    if(dataStart<0||!meta['first x value'])return null;
    const unit=(meta['x units']||'').toLowerCase(),scale=/microm|µm|\bum\b/.test(unit)?1000:/nanomet|\bnm\b/.test(unit)?1:1;
    const pairs=lines.slice(dataStart).map(line=>line.trim().split(/[\s,;]+/).map(Number)).filter(row=>row.length>=2&&Number.isFinite(row[0])&&Number.isFinite(row[1]));
    if(!pairs.length)throw Error(`${fileName}: no wavelength/signal pairs found.`);
    const label=meta.class||meta.species||meta.name||fileName.replace(/\.[^.]+$/,'');
    const headers=pairs.map(row=>`${Number((row[0]*scale).toFixed(6))} nm`);
    return {headers:['sample_id','Class',...headers],rows:[Object.fromEntries([['sample_id',fileName.replace(/\.[^.]+$/,'')],['Class',label],...pairs.map((row,i)=>[headers[i],String(row[1])])])],source:fileName};
  }
  async function loadFiles(files,kind){if(!files.length)return;try{const parsed=await Promise.all(files.map(async file=>{const text=await file.text();return parseSpectrumText(text,file.name)||parse(text);}));let table=parsed[0];if(parsed.length>1){for(const part of parsed.slice(1)){if(part.headers.length!==table.headers.length||table.headers.some((h,i)=>h!==part.headers[i]))throw Error(`${part.source||'A selected file'} uses different spectral columns. Selected spectra must share the same wavelength grid.`);}table={headers:table.headers,rows:parsed.flatMap(p=>p.rows),source:files.map(f=>f.name).join(', ')};}state[kind]=table;$(`${kind}File`).nextElementSibling.textContent=`${files.length} file${files.length===1?'':'s'} · ${table.rows.length} spectra${table.source?` · ${table.source}`:''}`;ready();}catch(e){state[kind]=null;$('compareStatus').textContent=e.message;}}
  function ready(){const ref=state.reference;if(ref){const select=$('classColumn'),distinct=new Set(ref.rows.map(row=>row.Class).filter(Boolean));if(ref.rows.length===1&&distinct.size===1){select.replaceChildren(new Option('Class','Class'));select.value='Class';select.disabled=true;select.parentElement.hidden=true;}else{select.parentElement.hidden=false;select.replaceChildren(...ref.headers.map(h=>new Option(h,h)));select.value=ref.headers.find(h=>/class|species|taxon|label/i.test(h))||ref.headers[0];select.disabled=false;}}const unk=state.unknown;if(unk){const select=$('unknownId');select.replaceChildren(new Option('Row number',''),...unk.headers.map(h=>new Option(h,h)));select.value=unk.headers.find(h=>/^(sample_?id|plot_?id|id)$/i.test(h))||'';}const ok=!!(ref&&unk);$('runCompare').disabled=!ok;$('compareStatus').textContent=ok?'Tables loaded. Choose settings and compare.':'Load both tables to begin.';}
  $('referenceFile').addEventListener('change',e=>loadFiles([...e.target.files],'reference'));$('unknownFile').addEventListener('change',e=>loadFiles([...e.target.files],'unknown'));
  $('loadNorwayDemo')?.addEventListener('click',()=>{try{const all=window.SPECTROLOGY_NORWAY_DEMO;if(!all)throw Error('The bundled PFTC6 Norway sample did not load.');const groups=new Map();all.rows.forEach(row=>{const list=groups.get(row.Class)||[];list.push(row);groups.set(row.Class,list);});const referenceRows=[],unknownRows=[];for(const group of groups.values()){referenceRows.push(...group.slice(0,4));unknownRows.push(...group.slice(4));}state.reference={headers:all.headers,rows:referenceRows,source:'PFTC6 Norway handheld spectra'};state.unknown={headers:all.headers,rows:unknownRows,source:'Held-out PFTC6 Norway spectra'};$('referenceFile').nextElementSibling.textContent=`PFTC6 Norway sample · ${referenceRows.length} spectra across ${groups.size} species`;$('unknownFile').nextElementSibling.textContent=`Held out · ${unknownRows.length} spectra · two per species`;ready();$('compareStatus').textContent='Norway demo loaded. Choose PLSR or ACE-like diagonal covariance and compare. Site and species are confounded in this sample.';}catch(error){$('compareStatus').textContent=error.message;}});
  $('loadGriffithDemo')?.addEventListener('click',()=>{try{const all=window.SPECTROLOGY_GRIFFITH_DEMO;if(!all)throw Error('The bundled Griffith demo data did not load.');const groups=new Map();all.rows.forEach(row=>{const list=groups.get(row.Species)||[];list.push(row);groups.set(row.Species,list);});const referenceRows=[],unknownRows=[];for(const group of groups.values()){if(group.length<2)continue;referenceRows.push(...group.slice(0,-1));unknownRows.push(group.at(-1));}state.reference={headers:all.headers,rows:referenceRows,source:'Griffith 2023 sample'};state.unknown={headers:all.headers,rows:unknownRows,source:'Held-out Griffith sample spectra'};$('referenceFile').nextElementSibling.textContent=`Griffith sample · ${referenceRows.length} reference spectra across ${groups.size} species`;$('unknownFile').nextElementSibling.textContent=`Held out · ${unknownRows.length} spectra · one per species`;ready();$('compareStatus').textContent='Griffith demo loaded. Choose PLSR or ACE-like diagonal covariance and compare.';}catch(error){$('compareStatus').textContent=error.message;}});
  $('loadPeatlandDemo')?.addEventListener('click',()=>{try{const all=window.SPECTROLOGY_PEATLAND_DEMO;if(!all)throw Error('The bundled peatland species sample did not load.');const groups=new Map();all.rows.forEach(row=>{const list=groups.get(row.Species)||[];list.push(row);groups.set(row.Species,list);});const referenceRows=[],unknownRows=[];for(const group of groups.values())group.forEach((row,index)=>(index%3===2?unknownRows:referenceRows).push(row));state.reference={headers:all.headers,rows:referenceRows,source:'Salko et al. (2024) peatland plant spectra'};state.unknown={headers:all.headers,rows:unknownRows,source:'Interleaved held-out peatland plant spectra'};$('referenceFile').nextElementSibling.textContent=`Peatland sample · ${referenceRows.length} references across ${groups.size} species`;$('unknownFile').nextElementSibling.textContent=`Held out · ${unknownRows.length} spectra · three per species`;$('referenceFile').value='';$('unknownFile').value='';ready();$('unknownId').value='Record_ID';$('compareStatus').textContent='Peatland sample loaded: adaxial reflectance only, with Site + Sample_ID record keys. Choose PLSR or ACE-like diagonal covariance and compare. Site and species are confounded in this sample.';}catch(error){$('compareStatus').textContent=error.message;}});
  function spectralAxis(header){const value=String(header).trim(),m=value.match(/^(?:(?:wave(?:length)?|wl|x)[_\s:-]*)?([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*(nm|nanometers?|um|µm|micrometers?)?$/i);if(!m)return null;let n=Number(m[1]);if(!Number.isFinite(n))return null;if(/um|µm|micro/i.test(m[2]||''))n*=1000;return n;}
  function matrix(table,cols){return table.rows.map((row,i)=>cols.map(c=>{const raw=row[c];if(raw==null||String(raw).trim()==='')throw Error(`Missing spectral value in ${c}, row ${i+2}.`);const value=Number(raw);if(!Number.isFinite(value))throw Error(`Non-numeric spectral value in ${c}, row ${i+2}.`);return value;}));}
  function escapeHtml(value){return String(value).replace(/[&<>"']/g,ch=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));}
  // Align both tables on unknown-sensor bands that fall inside the reference coverage.
  // Reference spectra are linearly interpolated only within that shared wavelength range.
  function alignedMatrices(reference,unknown,classColumn){
    const getBands=(table,excluded)=>table.headers.map(header=>({header,wavelength:spectralAxis(header)})).filter(item=>item.header!==excluded&&item.wavelength!=null).sort((a,b)=>a.wavelength-b.wavelength);
    const referenceBands=getBands(reference,classColumn),unknownBands=getBands(unknown,$('unknownId').value);
    if(referenceBands.length<2||unknownBands.length<2)throw Error('Both tables need at least two numeric wavelength columns with nm or µm headers.');
    const duplicateAxis=bands=>bands.some((band,index)=>index>0&&Math.abs(band.wavelength-bands[index-1].wavelength)<1e-9);
    if(duplicateAxis(referenceBands)||duplicateAxis(unknownBands))throw Error('Spectral headers contain duplicate wavelength positions. Keep one column per wavelength.');
    const low=Math.max(referenceBands[0].wavelength,unknownBands[0].wavelength),high=Math.min(referenceBands.at(-1).wavelength,unknownBands.at(-1).wavelength);
    if(!(low<high))throw Error('Reference and unknown spectra do not have an overlapping wavelength range.');
    const grid=unknownBands.filter(band=>band.wavelength>=low&&band.wavelength<=high);
    if(grid.length<2)throw Error('The shared wavelength range contains fewer than two unknown-sensor bands.');
    const referenceValues=matrix(reference,referenceBands.map(band=>band.header)),unknownValues=matrix(unknown,grid.map(band=>band.header));
    const referenceAxis=referenceBands.map(band=>band.wavelength);
    const interpolate=(row,wavelength)=>{
      let right=referenceAxis.findIndex(value=>value>=wavelength);
      if(right<0)right=referenceAxis.length-1;
      if(Math.abs(referenceAxis[right]-wavelength)<1e-8||right===0)return row[right];
      const left=right-1,fraction=(wavelength-referenceAxis[left])/(referenceAxis[right]-referenceAxis[left]);
      return row[left]*(1-fraction)+row[right]*fraction;
    };
    return {trainRaw:referenceValues.map(row=>grid.map(band=>interpolate(row,band.wavelength))),testRaw:unknownValues,cols:grid.map(band=>band.header),wavelengths:grid.map(band=>band.wavelength)};
  }
  // Scale unknown spectra with training-only means and standard deviations.
  function standardize(train,test){
    const means=train[0].map((_,column)=>train.reduce((sum,row)=>sum+row[column],0)/train.length);
    const deviations=means.map((mean,column)=>Math.sqrt(train.reduce((sum,row)=>sum+(row[column]-mean)**2,0)/Math.max(1,train.length-1))||1);
    const scale=rows=>rows.map(row=>row.map((value,column)=>(value-means[column])/deviations[column]));
    return [scale(train),scale(test)];
  }
  // Fit a compact multiresponse NIPALS PLSR model to one-hot class indicators.
  function pls(trainRows,labels,testRows,classes){
    const rawX=trainRows.map(row=>row.x[0]),rawTest=testRows.map(row=>row.x[0]),n=rawX.length,p=rawX[0].length,q=classes.length;
    const xMean=rawX[0].map((_,column)=>rawX.reduce((sum,row)=>sum+row[column],0)/n),y=labels.map(label=>classes.map(name=>label===name?1:0)),yMean=classes.map((_,column)=>y.reduce((sum,row)=>sum+row[column],0)/n);
    let X=rawX.map(row=>row.map((value,column)=>value-xMean[column])),Y=y.map(row=>row.map((value,column)=>value-yMean[column]));
    const components=Math.max(1,Math.min(8,p,n-1)),weights=[],xLoadings=[],yLoadings=[];
    for(let component=0;component<components;component++){
      let u=Y.map(row=>row[0]),w=Array(p).fill(0),t=Array(n).fill(0),qLoad=Array(q).fill(0);
      for(let iteration=0;iteration<50;iteration++){
        w=Array(p).fill(0);for(let i=0;i<n;i++)for(let j=0;j<p;j++)w[j]+=X[i][j]*u[i];
        const norm=Math.sqrt(w.reduce((sum,value)=>sum+value*value,0));if(norm<1e-12)break;w=w.map(value=>value/norm);
        t=X.map(row=>row.reduce((sum,value,j)=>sum+value*w[j],0));const t2=t.reduce((sum,value)=>sum+value*value,0);if(t2<1e-12)break;
        qLoad=Array(q).fill(0);for(let i=0;i<n;i++)for(let j=0;j<q;j++)qLoad[j]+=Y[i][j]*t[i]/t2;
        const q2=qLoad.reduce((sum,value)=>sum+value*value,0)||1,next=Y.map(row=>row.reduce((sum,value,j)=>sum+value*qLoad[j],0)/q2);
        const change=Math.sqrt(next.reduce((sum,value,i)=>sum+(value-u[i])**2,0));u=next;if(change<1e-8)break;
      }
      const t2=t.reduce((sum,value)=>sum+value*value,0);if(t2<1e-12)break;
      const xLoad=Array(p).fill(0);for(let i=0;i<n;i++)for(let j=0;j<p;j++)xLoad[j]+=X[i][j]*t[i]/t2;
      weights.push(w);xLoadings.push(xLoad);yLoadings.push(qLoad);
      X=X.map((row,i)=>row.map((value,j)=>value-t[i]*xLoad[j]));Y=Y.map((row,i)=>row.map((value,j)=>value-t[i]*qLoad[j]));
    }
    return rawTest.map(row=>{
      let residual=row.map((value,column)=>value-xMean[column]),prediction=Array(q).fill(0);
      for(let component=0;component<weights.length;component++){
        const w=weights[component],score=residual.reduce((sum,value,column)=>sum+value*w[column],0);
        prediction=prediction.map((value,column)=>value+score*yLoadings[component][column]);
        residual=residual.map((value,column)=>value-score*xLoadings[component][column]);
      }
      return prediction.map((value,column)=>value+yMean[column]);
    });
  }
  function showSpectrum(index){
    const detail=state.details?.[index];if(!detail)return;
    const values=[...detail.unknown,...detail.referenceMean],min=Math.min(...values),max=Math.max(...values),span=max-min||1,w=900,h=360,left=88,right=28,top=24,bottom=70,plotW=w-left-right,plotH=h-top-bottom,x=i=>left+plotW*i/Math.max(1,detail.unknown.length-1),y=v=>top+plotH*(max-v)/span,path=series=>series.map((v,i)=>`${i?'L':'M'}${x(i).toFixed(1)},${y(v).toFixed(1)}`).join(' ');
    const yTicks=Array.from({length:5},(_,i)=>{const v=min+span*i/4,yy=y(v);return `<line x1="${left}" y1="${yy}" x2="${w-right}" y2="${yy}" stroke="#536557"/><text x="${left-10}" y="${yy+4}" text-anchor="end" fill="#bac9bc" font-size="12">${Number(v.toPrecision(3))}</text>`;}).join('');
    const xTicks=detail.wavelengths.map((v,i)=>i===0||i===detail.wavelengths.length-1||i%Math.ceil(detail.wavelengths.length/7)===0?`<line x1="${x(i)}" y1="${h-bottom}" x2="${x(i)}" y2="${h-bottom+5}" stroke="#bac9bc"/><text x="${x(i)}" y="${h-29}" text-anchor="middle" fill="#bac9bc" font-size="12">${Number(v.toFixed(1))}</text>`:'').join('');
    $('compareSpectrumTitle').textContent=`${detail.id} · predicted ${detail.predicted}`;
    $('compareSpectrumCaption').textContent='Unknown spectrum (green) compared with the mean of its predicted-class references (orange), interpolated to the shared wavelength grid. Spectral signal units are not supplied.';
    $('compareSpectrumPlot').innerHTML=`<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="Spectrum for sample ${escapeHtml(detail.id)} compared with the predicted class reference mean"><line x1="${left}" y1="${top}" x2="${left}" y2="${h-bottom}" stroke="#bac9bc"/><line x1="${left}" y1="${h-bottom}" x2="${w-right}" y2="${h-bottom}" stroke="#bac9bc"/>${yTicks}<path d="${path(detail.referenceMean)}" fill="none" stroke="#e2b879" stroke-width="3"/><path d="${path(detail.unknown)}" fill="none" stroke="#8fc49a" stroke-width="3"/>${xTicks}<text x="${(left+w-right)/2}" y="${h-8}" text-anchor="middle" fill="#d0ddd1" font-size="12">Wavelength (nm)</text><text transform="translate(18 ${(top+h-bottom)/2}) rotate(-90)" text-anchor="middle" fill="#d0ddd1" font-size="12">Spectral signal (unit not specified)</text></svg>`;
    $('compareSpectrumDetail').hidden=false;document.querySelectorAll('.reference-results-table tbody tr').forEach((tr,i)=>tr.classList.toggle('is-selected',i===index));
  }
  function classify(){try{
    const ref=state.reference,unk=state.unknown,labelCol=$('classColumn').value,y=ref.rows.map(row=>String(row[labelCol]??'').trim());
    if(y.some(label=>!label))throw Error('Every reference spectrum needs a non-empty class label.');
    const classes=[...new Set(y)],aligned=alignedMatrices(ref,unk,labelCol),trainRaw=aligned.trainRaw,testRaw=aligned.testRaw,[trainX,testX]=standardize(trainRaw,testRaw),method=$('method').value;let scores;
    if(classes.length===1){scores=testRaw.map(x=>{const a=trainRaw[0],dot=x.reduce((s,v,j)=>s+v*a[j],0),nx=Math.sqrt(x.reduce((s,v)=>s+v*v,0)),na=Math.sqrt(a.reduce((s,v)=>s+v*v,0));return [(nx&&na)?Math.max(-1,Math.min(1,dot/(nx*na))):0];});}
    else if(method==='pls'){if(trainX.length<3)throw Error('PLSR classification needs at least three labeled reference spectra.');scores=pls(trainX.map((x,i)=>({x:[x],label:y[i]})),y,testX.map(x=>({x:[x]})),classes);}
    else {scores=[];for(const x of testX){scores.push(classes.map(c=>{const rows=trainX.filter((_,i)=>y[i]===c),mean=x.map((_,j)=>rows.reduce((s,r)=>s+r[j],0)/rows.length);const cov=mean.map((_,j)=>trainX.reduce((s,r)=>s+(r[j]-mean[j])**2,0)/Math.max(1,trainX.length-1)+1e-6),dot=x.reduce((s,v,j)=>s+v*mean[j]/cov[j],0),a=x.reduce((s,v,j)=>s+v*v/cov[j],0),b=mean.reduce((s,v,j)=>s+v*v/cov[j],0);return dot*dot/Math.max(a*b,1e-12);}));}}
    const rows=scores.map((sc,i)=>{const best=sc.indexOf(Math.max(...sc));let confidence;if(classes.length===1)confidence=(sc[0]+1)*50;else{const max=Math.max(...sc),weights=sc.map(v=>Math.exp(Math.max(-50,Math.min(50,v-max)))),sum=weights.reduce((a,b)=>a+b,0);confidence=sum?100*weights[best]/sum:0;}return {id:unk.rows[i][$('unknownId').value]||i+1,predicted:classes[best],putative_confidence_percent:confidence.toFixed(1),...Object.fromEntries(classes.map((c,j)=>[`score_${c}`,sc[j]]))};});
    state.result=rows;state.details=rows.map((row,i)=>{const group=trainRaw.filter((_,j)=>y[j]===row.predicted),referenceMean=aligned.cols.map((_,j)=>group.reduce((sum,r)=>sum+r[j],0)/group.length);return {id:row.id,predicted:row.predicted,unknown:testRaw[i],referenceMean,wavelengths:aligned.wavelengths};});$('compareResults').hidden=false;$('compareSpectrumDetail').hidden=true;$('compareSummary').textContent=`${rows.length} spectra · ${classes.length} reference classes · ${classes.length===1?'single-reference spectral similarity':'putative class-score share'}; confidence is a relative percentage, not a calibrated probability. Class scores are unitless. This is a prediction run, not a held-out accuracy assessment. Click Compare in a row to inspect spectra.`;$('compareTable').innerHTML=`<div class="reference-results-scroll"><table class="data-table reference-results-table"><thead><tr>${Object.keys(rows[0]||{}).map(k=>{const label=k==='id'?'Sample ID':k==='predicted'?'Predicted class':k==='putative_confidence_percent'?'Putative confidence (%)':k.startsWith('score_')?`${method==='ace'?'ACE-like':'PLSR'} score · ${k.slice(6)} (unitless)`:k;return `<th>${escapeHtml(label)}</th>`;}).join('')}<th>Spectrum</th></tr></thead><tbody>${rows.map((r,i)=>`<tr>${Object.values(r).map(v=>`<td>${escapeHtml(v)}</td>`).join('')}<td><button type="button" class="outline-btn compare-spectrum-button" data-spectrum-index="${i}">Compare</button></td></tr>`).join('')}</tbody></table></div>`;$('downloadCompare').disabled=false;$('compareStatus').textContent='Classification complete.';
    }catch(e){$('compareStatus').textContent=e.message;}}
  $('runCompare').addEventListener('click',classify);$('compareTable').addEventListener('click',event=>{const button=event.target.closest('[data-spectrum-index]');if(button)showSpectrum(Number(button.dataset.spectrumIndex));});$('downloadCompare').addEventListener('click',()=>{if(!state.result)return;const keys=Object.keys(state.result[0]),header=k=>k==='id'?'sample_id':k==='putative_confidence_percent'?'putative_confidence_percent':k.startsWith('score_')?`${k}_unitless`:k,csv=[keys.map(header).join(','),...state.result.map(r=>keys.map(k=>`"${String(r[k]).replaceAll('"','""')}"`).join(','))].join('\n');const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));a.download='spectrology_reference_classifications.csv';a.click();URL.revokeObjectURL(a.href);});
  const example=new URLSearchParams(location.search).get('example');if(example==='norway')$('loadNorwayDemo')?.click();else if(example==='peatland')$('loadPeatlandDemo')?.click();
})();
