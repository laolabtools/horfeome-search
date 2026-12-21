const CALLTAG = {
 'full-length':['full','full-length ORF'],
 'C-terminal fragment':['part','partial — C-terminal part only'],
 'N-terminal fragment':['part','partial — N-terminal part only'],
 'internal fragment':['part','partial — internal part only'],
 'internal deletion':['part','partial — spans N- to C-terminus, internal region missing'],
 'divergent from current reference':['unk','divergent from current reference'],
 'no alignment to reference':['unk','no alignment to reference'],
 'no reference protein':['unk','no current reference protein']
};
const RANK = {'full-length':0,'internal deletion':1,'C-terminal fragment':1,'N-terminal fragment':1,'internal fragment':2,
              'divergent from current reference':3,'no alignment to reference':4,'no reference protein':5};
const STATUS = ['','sequence-verified (perfect match)','sequence-verified (1 non-synonymous mutation)'];
const ORFCLASS = {pcORF:'protein-coding ORF', npcORF:'non-protein-coding ORF',
                  umORF:'unmapped ORF', mutORF:'mutant ORF'};
// clone record layout
const C_LIB=0, C_ID=1, C_ORF=2, C_STAT=3, C_ILEN=4, C_PLEN=5, C_RS=6, C_RE=7, C_IDENT=8,
      C_CALL=9, C_NMM=10, C_SEQ=11, C_STOP=12, C_TMPL=13, C_DC=14, C_DP=15, C_DA=16,
      C_RLEN=17, C_RACC=18, C_RSRC=19, C_CLASS=20, C_ABX=21, C_DEST=22, C_FLAGS=23,
      C_ISO=24, C_SEGS=25, C_ENC=26;
const F_STOP=1, F_PREMATURE=2, F_DOMAINS=4;
// gene record layout
const G_E=0, G_SYM=1, G_SYN=2, G_DESC=3, G_TYPE=4, G_CHR=5, G_LOC=6, G_ENS=7, G_HGNC=8,
      G_ACC=9, G_PNAME=10, G_FN=11;
let D=null, GI={}, IDX={}, LIBN=[];

function b64ToBytes(b64){ const bin=atob(b64), n=bin.length, a=new Uint8Array(n);
  for(let i=0;i<n;i++) a[i]=bin.charCodeAt(i); return a; }
async function gunzip(bytes){
  const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}
function esc(s){return String(s==null?'':s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));}
function fmt(n){return Number(n).toLocaleString('en-US');}
function callOf(c){return D.meta.calls[c[C_CALL]];}
function seqOf(c){return D.seqs[c[C_SEQ]] + D.meta.stops[c[C_STOP]];}

// ---- index construction -------------------------------------------------
function buildIndex(){
  LIBN = D.meta.libs;
  IDX = {sym:new Map(), alias:new Map(), entrez:new Map(), ens:new Map(), hgnc:new Map(),
         uni:new Map(), clone:new Map(), orf:new Map(), plate:new Map(), c2g:new Map(), tokens:[]};
  D.genes.forEach((g,i)=>{
    IDX.entrez.set(String(g[G_E]), i); GI[g[G_E]]=i;
    if(g[G_SYM]){ const k=g[G_SYM].toLowerCase(); if(!IDX.sym.has(k)) IDX.sym.set(k,[]); IDX.sym.get(k).push(i); }
    if(g[G_SYN]) g[G_SYN].split('|').forEach(s=>{ s=s.trim().toLowerCase(); if(!s) return;
      if(!IDX.alias.has(s)) IDX.alias.set(s,[]); IDX.alias.get(s).push(i); });
    if(g[G_ENS]) IDX.ens.set(g[G_ENS].toLowerCase(), i);
    if(g[G_HGNC]) IDX.hgnc.set(String(g[G_HGNC]).toLowerCase(), i);
    if(g[G_ACC]){ const a=g[G_ACC].toLowerCase(); IDX.uni.set(a,i);
                  const b=a.split('-')[0]; if(!IDX.uni.has(b)) IDX.uni.set(b,i); }
  });
  for(const [k,v] of Object.entries(D.alias_ids)) if(!IDX.entrez.has(k)) IDX.entrez.set(k, GI[v]);
  for(const [e,list] of Object.entries(D.g2c)) for(const ci of list)
    if(!IDX.c2g.has(ci)) IDX.c2g.set(ci, GI[e]);
  D.clones.forEach((c,i)=>{
    IDX.clone.set(String(c[C_ID]).toLowerCase(), i);
    const o=String(c[C_ORF]); if(!IDX.orf.has(o)) IDX.orf.set(o,[]); IDX.orf.get(o).push(i);
    const p=String(c[C_ID]).split('@')[0].toLowerCase();
    if(!IDX.plate.has(p)) IDX.plate.set(p,[]); IDX.plate.get(p).push(i);
  });
  const seen=new Set();
  const push=(t,gi)=>{ const k=t+'\u0000'+gi; if(seen.has(k))return; seen.add(k);
                       IDX.tokens.push([t, gi, D.g2c[String(D.genes[gi][G_E])]?0:1]); };
  D.genes.forEach((g,i)=>{ if(g[G_SYM]) push(g[G_SYM], i); });
  D.genes.forEach((g,i)=>{ if(g[G_SYN]) g[G_SYN].split('|').forEach(s=>{s=s.trim(); if(s) push(s,i);}); });
  IDX.tokens.sort((a,b)=> a[2]-b[2] || a[0].length-b[0].length || a[0].localeCompare(b[0]));
}
function clonesOf(gi){ return D.g2c[String(D.genes[gi][G_E])]||[]; }
function perLib(cl){ return LIBN.map((_,li)=>cl.filter(i=>D.clones[i][C_LIB]===li)); }
function bestOf(cl){ return cl.slice().sort((a,b)=>
  RANK[callOf(D.clones[a])]-RANK[callOf(D.clones[b])] || encOf(D.clones[b])-encOf(D.clones[a]) ||
  D.clones[a][C_LIB]-D.clones[b][C_LIB])[0]; }

// ---- resolution ---------------------------------------------------------
function resolve(raw){
  const q=raw.trim(); if(!q) return null;
  const l=q.toLowerCase();
  const alsoOrf = (/^\d+$/.test(q) && IDX.orf.has(q)) ? IDX.orf.get(q) : null;
  if(IDX.sym.has(l))   return {kind:'gene', genes:IDX.sym.get(l), via:'official symbol', alsoOrf, orfTerm:q};
  if(/^\d+$/.test(q) && IDX.entrez.has(q))
    return {kind:'gene', genes:[IDX.entrez.get(q)], via:'Entrez Gene ID', alsoOrf, orfTerm:q};
  if(IDX.ens.has(l))   return {kind:'gene', genes:[IDX.ens.get(l)], via:'Ensembl gene ID'};
  if(IDX.ens.has(l.split('.')[0])) return {kind:'gene', genes:[IDX.ens.get(l.split('.')[0])], via:'Ensembl gene ID'};
  if(IDX.uni.has(l))   return {kind:'gene', genes:[IDX.uni.get(l)], via:'UniProt accession'};
  if(l.startsWith('hgnc:') && IDX.hgnc.has(l.slice(5)))
    return {kind:'gene', genes:[IDX.hgnc.get(l.slice(5))], via:'HGNC ID'};
  if(IDX.clone.has(l)) return {kind:'clone', clones:[IDX.clone.get(l)], via:'clone ID'};
  const alt=l.replace(/[-_ ]/g,'@');
  if(IDX.clone.has(alt)) return {kind:'clone', clones:[IDX.clone.get(alt)], via:'clone ID'};
  if(/^\d+$/.test(q) && IDX.orf.has(q)) return {kind:'clone', clones:IDX.orf.get(q), via:'ORF ID'};
  if(IDX.alias.has(l)) return {kind:'gene', genes:IDX.alias.get(l), via:'alias'};
  const pl=l.replace(/@$/,'');
  if(IDX.plate.has(pl)) return {kind:'plate', clones:IDX.plate.get(pl), plate:pl, via:'plate'};
  return null;
}

// ---- rendering ----------------------------------------------------------
function segsOf(c){ return c[C_SEGS] || (c[C_RS]>0 ? [[c[C_RS],c[C_RE]]] : []); }
function encOf(c){ return c[C_ENC]!=null ? c[C_ENC] : (c[C_RE]-c[C_RS]+1); }
function regionTxt(c){ return 'aa '+segsOf(c).map(s=>fmt(s[0])+'–'+fmt(s[1])).join(' + ')+' of '+fmt(c[C_RLEN]); }
function covd(s,e,segs){ return segs.reduce((n,[a,b])=>n+Math.max(0,Math.min(e,b)-Math.max(s,a)+1),0); }
function covBar(c){
  const rs=c[C_RS], re=c[C_RE], rl=c[C_RLEN];
  if(rs<0||rl<0) return '';
  return `<div class="track">`+segsOf(c).map(([s,e])=>`<div class="sp sp${c[C_LIB]}" style="left:${((s-1)/rl*100).toFixed(3)}%;`+
         `width:${((e-s+1)/rl*100).toFixed(3)}%"></div>`).join('')+`</div>`;
}
function domBar(c, doms){
  if(!(c[C_FLAGS]&F_DOMAINS) || !doms.length || c[C_RS]<0) return '';
  const rs=c[C_RS], re=c[C_RE], rl=c[C_RLEN];
  return `<div class="doms">`+doms.map(d=>{
    const k=covd(d.s,d.e,segsOf(c)), cls = k===d.e-d.s+1?'c':(k>0?'p':'a');
    return `<div class="dom ${cls}" style="left:${((d.s-1)/rl*100).toFixed(3)}%;`+
           `width:${Math.max((d.e-d.s+1)/rl*100,0.4).toFixed(3)}%"></div>`;
  }).join('')+`</div>`;
}
// domain coordinates are keyed by the canonical accession; the bar is drawn only when the
// clone's reference IS that canonical sequence (flags & F_DOMAINS)
function domSpans(c){
  if(!(c[C_FLAGS]&F_DOMAINS)) return [];
  const base=String(c[C_RACC]).replace(/-1$/,'').split('-')[0];
  return (D.doms[base]||[]).map(d=>({s:d[0], e:d[1], name:d[2]}));
}
function cloneCard(ci, g){
  const c=D.clones[ci];
  const callName=callOf(c), [cls,label]=CALLTAG[callName];
  const lib=LIBN[c[C_LIB]], rl=c[C_RLEN];
  const [plate,well]=String(c[C_ID]).split('@');
  let region='<em>not determined</em>';
  if(c[C_RS]>0) region=`<b>${regionTxt(c).replace(/ of [\d,]+$/,'')}</b> of ${fmt(rl)}`+
      ` &nbsp;(${(encOf(c)/rl*100).toFixed(1)}% of the full-length protein)`;
  else if(callName==='no reference protein')
    region=`no current reference protein${g&&g[G_TYPE]?` — this locus is annotated as ${esc(g[G_TYPE])}`:''}`;
  const refNote = c[C_RACC] ? `<div style="color:var(--mute);font-size:11.5px;margin-top:3px">`+
      `measured against full-length ${esc(c[C_RACC])} (${fmt(rl)} aa)${c[C_RSRC]?` · ${esc(D.meta.ref_sources[c[C_RSRC]])}`:''}`+
      `${c[C_ISO]?` · <b style="color:var(--ink,inherit)">${esc(c[C_ISO])}</b>`:''}`+
      `${(c[C_RS]>0 && !(c[C_FLAGS]&F_DOMAINS) && c[C_RACC].includes('-') && !c[C_RACC].endsWith('-1'))
          ? ' · domain overlay suppressed: UniProt domain coordinates are defined on the canonical sequence, not this isoform' : ''}</div>` : '';
  const domHtml=(c[C_DC]||c[C_DP]||c[C_DA]) ? `<div class="domlist">
      ${c[C_DC]?`<div><span>domains fully encoded:</span> ${esc(c[C_DC])}</div>`:''}
      ${c[C_DP]?`<div><span>domains partly encoded:</span> ${esc(c[C_DP])}</div>`:''}
      ${c[C_DA]?`<div><span>domains absent:</span> ${esc(c[C_DA])}</div>`:''}</div>`:'';
  return `<div class="clone">
    <div class="ctop">
      <span class="badge b${c[C_LIB]}">hORFeome ${esc(lib)}</span>
      <span class="cid">${esc(c[C_ID])}</span>
      <span class="tag ${cls}">${label}</span>
      ${c[C_STAT]?`<span class="tag">${STATUS[c[C_STAT]]}</span>`:''}
      ${(c[C_FLAGS]&F_PREMATURE)?`<span class="tag part">in-frame stop before the end of the insert</span>`:''}
      ${c[C_CLASS]&&c[C_CLASS]!=='pcORF'?`<span class="tag">${esc(ORFCLASS[c[C_CLASS]]||c[C_CLASS])}</span>`:''}
    </div>
    <div class="cgrid">
      <div><span>plate</span> ${esc(plate)}</div>
      <div><span>well</span> ${esc(well)}</div>
      <div><span>ORF ID</span> ${fmt(c[C_ORF])}</div>
      <div><span>insert</span> ${fmt(c[C_ILEN])} nt${c[C_PLEN]>0?` / ${fmt(c[C_PLEN])} aa`:''}${(c[C_FLAGS]&F_STOP)?' (incl. stop)':''}</div>
      ${c[C_IDENT]>=0?`<div><span>identity to reference</span> ${(c[C_IDENT]*100).toFixed(1)}%${c[C_NMM]>0?` (${c[C_NMM]} aa diff)`:''}</div>`:''}
      ${c[C_ABX]?`<div><span>selection</span> ${esc(c[C_ABX])}</div>`:''}
      ${c[C_TMPL]?`<div><span>template</span> ${esc(c[C_TMPL])}</div>`:''}
    </div>
    ${c[C_DEST]?`<div class="cgrid"><div style="grid-column:1/-1"><span>also arrayed in destination vectors</span> ${esc(c[C_DEST])}</div></div>`:''}
    <div class="region"><span style="color:var(--mute)">expressed region:</span> ${region}
      ${covBar(c)}${domBar(c, domSpans(c))}
      ${c[C_RS]>0?`<div class="scale"><span>N-term (aa 1)</span><span>C-term (aa ${fmt(rl)})</span></div>`:''}
      ${refNote}
    </div>
    ${domHtml}
    <div class="acts">
      <button class="mini" onclick="toggleSeq(${ci},'nt')">insert DNA (${fmt(c[C_ILEN])} nt)</button>
      ${c[C_PLEN]>0?`<button class="mini" onclick="toggleSeq(${ci},'aa')">encoded protein (${fmt(c[C_PLEN])} aa)</button>`:''}
      <button class="mini" onclick="dl(${ci})">download FASTA</button>
    </div>
    <pre class="seq" id="seq${ci}"></pre>
  </div>`;
}
const CODON={TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',ATT:'I',ATC:'I',ATA:'I',ATG:'M',
 GTT:'V',GTC:'V',GTA:'V',GTG:'V',TCT:'S',TCC:'S',TCA:'S',TCG:'S',CCT:'P',CCC:'P',CCA:'P',CCG:'P',
 ACT:'T',ACC:'T',ACA:'T',ACG:'T',GCT:'A',GCC:'A',GCA:'A',GCG:'A',TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',
 CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',AAT:'N',AAC:'N',AAA:'K',AAG:'K',GAT:'D',GAC:'D',GAA:'E',GAG:'E',
 TGT:'C',TGC:'C',TGA:'*',TGG:'W',CGT:'R',CGC:'R',CGA:'R',CGG:'R',AGT:'S',AGC:'S',AGA:'R',AGG:'R',
 GGT:'G',GGC:'G',GGA:'G',GGG:'G'};
// the stored sequence is the stop-free CDS, so translate all of it and cut at any premature stop
function translate(cds){ let p='';
  for(let i=0;i+3<=cds.length;i+=3) p+=(CODON[cds.substr(i,3)]||'X');
  const k=p.indexOf('*'); return k>=0?p.slice(0,k):p; }
function wrap60(s){return s.replace(/(.{60})/g,'$1\n');}
function fastaOf(ci){ const c=D.clones[ci], nt=seqOf(c);
  return `>${c[C_ID]}|hORFeome_${LIBN[c[C_LIB]]}|ORF_ID:${c[C_ORF]}|${nt.length}nt`+
         `${(c[C_FLAGS]&F_STOP)?'|incl_stop':'|no_stop'}\n${wrap60(nt)}`; }
function toggleSeq(ci, mode){
  const el=document.getElementById('seq'+ci), c=D.clones[ci];
  const txt = mode==='nt' ? fastaOf(ci)
    : `>${c[C_ID]}|protein|${translate(D.seqs[c[C_SEQ]]).length}aa\n${wrap60(translate(D.seqs[c[C_SEQ]]))}`;
  if(el.style.display==='block' && el.dataset.mode===mode){ el.style.display='none'; return; }
  el.textContent=txt; el.dataset.mode=mode; el.style.display='block';
}
function dl(ci){
  const c=D.clones[ci], blob=new Blob([fastaOf(ci)+'\n'],{type:'text/plain'});
  const a=document.createElement('a'); a.href=URL.createObjectURL(blob);
  a.download=String(c[C_ID]).replace('@','_')+'.fa'; a.click(); URL.revokeObjectURL(a.href);
}
function geneCard(gi, via){
  const g=D.genes[gi], cl=clonesOf(gi), by=perLib(cl);
  const pills = LIBN.map((L,li)=>{
    const n=by[li].length;
    return `<div class="pill ${n>0?'y'+li:'no'}"><div class="lab">hORFeome ${esc(L)}</div>
      <div class="ans">${n>0?`Yes — ${n} clone${n>1?'s':''}`:'Not in this release'}</div></div>`;
  }).join('');
  const ordered = cl.slice().sort((a,b)=>
    RANK[callOf(D.clones[a])]-RANK[callOf(D.clones[b])] ||
    encOf(D.clones[b])-encOf(D.clones[a]) || D.clones[a][C_LIB]-D.clones[b][C_LIB] ||
    String(D.clones[a][C_ID]).localeCompare(String(D.clones[b][C_ID])));
  const links=[`<a href="https://www.ncbi.nlm.nih.gov/gene/${g[G_E]}" target="_blank">Entrez ${g[G_E]}</a>`];
  if(g[G_ENS]) links.push(`<a href="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${esc(g[G_ENS])}" target="_blank">${esc(g[G_ENS])}</a>`);
  if(g[G_HGNC]) links.push(`<a href="https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/HGNC:${esc(g[G_HGNC])}" target="_blank">HGNC:${esc(g[G_HGNC])}</a>`);
  if(g[G_ACC]) links.push(`<a href="https://www.uniprot.org/uniprotkb/${esc(g[G_ACC].split('-')[0])}" target="_blank">${esc(g[G_ACC])}</a>`);
  return `<div class="card">
    <h2><i>${esc(g[G_SYM])}</i>${via&&via!=='official symbol'?` <span style="font-weight:400;color:var(--mute);font-size:12px">matched by ${esc(via)}</span>`:''}
      <span class="desc">${esc(g[G_DESC])}</span></h2>
    <div class="meta">
      <b>${esc(g[G_TYPE])}</b> &nbsp;·&nbsp; ${g[G_CHR]?`chromosome ${esc(g[G_CHR])}${g[G_LOC]?` (${esc(g[G_LOC])})`:''} &nbsp;·&nbsp; `:''}
      ${links.join(' &nbsp;·&nbsp; ')}
      ${g[G_SYN]?`<br>aliases: ${esc(g[G_SYN].replace(/\|/g,', '))}`:''}
      ${g[G_PNAME]?`<br>reference protein: ${esc(g[G_PNAME])}`:''}
    </div>
    <div class="avail">${pills}</div>
    ${g[G_FN]?`<div class="fn"><div class="lab">Gene function (UniProtKB)</div>${esc(g[G_FN])}</div>`:''}
    ${ordered.length?ordered.map(i=>cloneCard(i,g)).join('')
      :`<div class="none">No clone for this gene in any release.${g[G_TYPE]!=='protein-coding'?` This locus is annotated as <b>${esc(g[G_TYPE])}</b>, which the hORFeome does not target.`:''}</div>`}
  </div>`;
}
function cloneOnlyCard(ci){
  const c=D.clones[ci], gi=IDX.c2g.has(ci)?IDX.c2g.get(ci):null;
  if(gi!=null) return geneCard(gi,'clone ID');
  return `<div class="card"><h2>${esc(c[C_ID])}<span class="desc">clone with no current Entrez gene assignment</span></h2>
    ${cloneCard(ci,null)}</div>`;
}
function plateTable(ciList, plate){
  const lib=LIBN[D.clones[ciList[0]][C_LIB]];
  plate = String(D.clones[ciList[0]][C_ID]).split('@')[0];   // original casing
  const rows=ciList.slice().sort((a,b)=>String(D.clones[a][C_ID]).localeCompare(String(D.clones[b][C_ID])))
   .map(ci=>{ const c=D.clones[ci], gi=IDX.c2g.has(ci)?IDX.c2g.get(ci):null, g=gi!=null?D.genes[gi]:null;
    return `<tr><td>${esc(String(c[C_ID]).split('@')[1])}</td>
      <td>${g?`<i>${esc(g[G_SYM])}</i>`:'<span class="n">no gene assignment</span>'}</td>
      <td>${fmt(c[C_ORF])}</td><td>${fmt(c[C_ILEN])} nt</td>
      <td>${esc(CALLTAG[callOf(c)][1])}</td>
      <td>${c[C_RS]>0?regionTxt(c):'—'}</td></tr>`;
   }).join('');
  return `<div class="card"><h2>Plate ${esc(plate)} — hORFeome ${esc(lib)}
    <span class="desc">${ciList.length} clone${ciList.length>1?'s':''} on this plate</span></h2>
    <table class="batch"><thead><tr><th>well</th><th>gene</th><th>ORF ID</th><th>insert</th>
    <th>clone</th><th>expressed region</th></tr></thead><tbody>${rows}</tbody></table></div>`;
}
function batchTable(terms){
  const rows=terms.map(t=>{
    const r=resolve(t);
    const blank=`<td colspan="${LIBN.length+3}" class="n">`;
    if(!r) return `<tr><td>${esc(t)}</td>${blank}not recognised</td></tr>`;
    let gi = r.kind==='gene' ? r.genes[0] : (IDX.c2g.has(r.clones[0])?IDX.c2g.get(r.clones[0]):null);
    if(gi==null) return `<tr><td>${esc(t)}</td>${blank}clone without gene assignment</td></tr>`;
    const g=D.genes[gi], cl=clonesOf(gi), by=perLib(cl), bi=bestOf(cl);
    const bc = bi!=null?D.clones[bi]:null;
    const cells = by.map((arr,li)=>`<td class="${arr.length?'y'+li:'n'}">`+
       `${arr.length?arr.length+' clone'+(arr.length>1?'s':''):'no'}</td>`).join('');
    return `<tr><td>${esc(t)}</td><td><i>${esc(g[G_SYM])}</i></td>${cells}
      <td>${bc?esc(CALLTAG[callOf(bc)][1]):'—'}</td>
      <td>${bc&&bc[C_RS]>0?regionTxt(bc):'—'}</td></tr>`;
  }).join('');
  return `<div class="card"><h2>${terms.length} identifiers<span class="desc">best clone per gene</span></h2>
    <table class="batch"><thead><tr><th>query</th><th>gene</th>
    ${LIBN.map(L=>`<th>${esc(L)}</th>`).join('')}<th>best clone</th><th>expressed region</th></tr></thead>
    <tbody>${rows}</tbody></table></div>`;
}
function render(){
  const raw=document.getElementById('q').value, out=document.getElementById('out');
  const terms=raw.split(/[,;\n\t]+|\s{2,}/).map(s=>s.trim()).filter(Boolean);
  if(!raw.trim()){ out.innerHTML=''; return; }
  if(terms.length>1){ out.innerHTML=batchTable(terms); return; }
  const r=resolve(raw);
  if(!r){ out.innerHTML=`<div class="card"><div class="none">No gene, clone, ORF ID or plate matches
     &ldquo;${esc(raw.trim())}&rdquo;. Try an official symbol, an alias, an Entrez or Ensembl ID,
     a clone ID such as 81024@H06 or GDEh101001@A01, or an ORF ID.</div></div>`; return; }
  if(r.kind==='plate'){ out.innerHTML=plateTable(r.clones, r.plate); return; }
  let html = r.kind==='gene' ? r.genes.map(gi=>geneCard(gi,r.via)).join('')
                             : r.clones.map(ci=>cloneOnlyCard(ci)).join('');
  if(r.alsoOrf && r.alsoOrf.length){
    const ids=[...new Set(r.alsoOrf.map(i=>D.clones[i][C_ID]))].join(', ');
    html=`<div class="card"><div class="meta" style="border-bottom:none">
      ${esc(r.orfTerm)} is also <b>ORF ID ${esc(r.orfTerm)}</b> in the collection
      (clone${r.alsoOrf.length>1?'s':''} ${esc(ids)}) — search that clone ID to see it.</div></div>`+html;
  }
  out.innerHTML=html;
}
function suggest(){
  const v=document.getElementById('q').value.trim().toLowerCase(), ul=document.getElementById('sugg');
  if(v.length<2 || /[,;\n]/.test(v)){ ul.style.display='none'; return; }
  const hits=[];
  for(const [t,gi] of IDX.tokens){ if(t.toLowerCase().startsWith(v)){ hits.push([t,gi]); if(hits.length>=8) break; } }
  if(!hits.length){ ul.style.display='none'; return; }
  ul.innerHTML=hits.map(([t,gi])=>{
    const g=D.genes[gi], by=perLib(clonesOf(gi));
    const tot=by.reduce((a,b)=>a+b.length,0);
    const av = tot ? LIBN.map((L,li)=>`${L}: ${by[li].length||'–'}`).join(' / ') : 'not in any release';
    return `<li data-t="${esc(t)}"><span class="s">${esc(t)}</span>
      <span class="d">${t.toLowerCase()===String(g[G_SYM]).toLowerCase()?'':`→ ${esc(g[G_SYM])} · `}`+
      `${esc(g[G_DESC]).slice(0,52)} · ${av}</span></li>`;
  }).join('');
  ul.style.display='block';
  ul.querySelectorAll('li').forEach(li=>li.onclick=()=>{
    document.getElementById('q').value=li.dataset.t; ul.style.display='none'; render(); });
}
(async function boot(){
  try{
    const b64=document.getElementById('payload').textContent.trim();
    D=JSON.parse(new TextDecoder().decode(await gunzip(b64ToBytes(b64))));
    buildIndex();
    document.getElementById('boot').style.display='none';
    document.getElementById('app').style.display='block';
    document.getElementById('hdrsub').innerHTML =
      LIBN.map(L=>`${fmt(D.meta.counts[L].clones)} clones / ${fmt(D.meta.counts[L].genes)} genes in ${L}`)
          .join(' &nbsp;·&nbsp; ') + ` &nbsp;·&nbsp; index built ${esc(D.meta.built)}`;
    document.getElementById('foot').innerHTML =
      `Clone data: ${LIBN.map(L=>`${L} — ${esc(D.meta.sources[L])}`).join('; ')}.<br>`+
      `Annotation: ${esc(D.meta.annotation)}. Full-length calls are made by translating the `+
      `distributed insert and aligning it to the gene's full-length UniProt canonical protein (Swiss-Prot), `+
      `so "aa X–Y of N" always refers to that protein. A clone that encodes a shorter annotated isoform is `+
      `reported as the part of the full-length protein it covers, with the isoform it matches noted on its card. `+
      `This file is self-contained and works offline.`;
    const q=document.getElementById('q'); let t=null;
    q.addEventListener('input',()=>{ clearTimeout(t); t=setTimeout(()=>{suggest(); render();},110); });
    q.addEventListener('keydown',e=>{
      if(e.key==='Enter'){ document.getElementById('sugg').style.display='none'; render(); }
      if(e.key==='Escape'){ document.getElementById('sugg').style.display='none'; } });
    const h=decodeURIComponent(location.hash.slice(1)); if(h){ q.value=h; render(); }
    q.focus();
  }catch(err){ document.getElementById('boot').textContent='Could not load the embedded index: '+err; }
})();
