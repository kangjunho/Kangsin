(()=>{
'use strict';
function indicators(r){
 const m=r.metrics;
 if(!m||!/^\d+$/.test(r.pmid))return '';
 const a=(url,label)=>'<a target="_blank" rel="noopener noreferrer" href="'+encodeURI(url)+'">'+label+'</a>';
 const citation=a('https://europepmc.org/article/MED/'+r.pmid+'#impact','인용 <span id="cit-'+r.pmid+'">조회 ↗</span>');
 const impact=a(m.ifUrl,m.jif?'IF '+m.jif.toFixed(1):'IF · JCR 미제공');
 const quartile=m.q?a(m.qUrl||m.ifUrl,'JCR '+m.q+(m.pct?' (추정)':'')):'';
 const details=m.cats?m.cats.join(' · '):m.pct?'최고 백분위 '+m.pct+'% 기준':'';
 return '<div class="pub-indicators">'+citation+impact+quartile+(details?'<small>'+details.replaceAll('&','&amp;').replaceAll('<','&lt;')+'</small>':'')+'</div>';
}
const citations=new Map();
function showCounts(){
 for(const [id,n] of citations){
  const el=document.getElementById('cit-'+id);
  if(!el)continue;
  if(typeof n==='number'){el.textContent=n+'회 · Europe PMC';continue}
  el.textContent=n.count===null?'수 미표기 · Scholar · '+n.date:n.count+'회 · Scholar · '+n.date;
  el.closest('a').href=n.id.startsWith('search:')?'https://scholar.google.com/scholar?q='+encodeURIComponent('"Profiling Cytokines According to the Presence or Absence" "Preeclampsia"'):'https://scholar.google.com/citations?view_op=view_citation&user=Q2EsteoAAAAJ&citation_for_view='+encodeURIComponent(n.id);
 }
}
async function loadCounts(articles){
 const ids=articles.map(r=>r.pmid).filter(id=>/^\d+$/.test(id));
 for(let i=0;i<ids.length;i+=21){
  const batch=ids.slice(i,i+21);
  const query='SRC:MED AND ('+batch.map(id=>'EXT_ID:'+id).join(' OR ')+')';
  try{
   const res=await fetch('https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=50&query='+encodeURIComponent(query),{referrerPolicy:'no-referrer',signal:AbortSignal.timeout(12000)});
   if(!res.ok)continue;
   for(const hit of (await res.json()).resultList.result){
    if(!citations.has(hit.id)&&batch.includes(hit.id)&&Number.isInteger(hit.citedByCount)&&hit.citedByCount>=0)citations.set(hit.id,hit.citedByCount);
   }
   showCounts();
  }catch{ /* The linked Europe PMC record remains available. */ }
 }
}
function paper(r){
  const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
  const lessons={variant:['theory/genomics/03_variant_analysis.html','유전체 변이 분석 이론'],single:['transcriptomics/scrna/','단일세포 분석 실습'],bulk:['theory/transcriptomics/02_bulk_transcriptomics.html','전사체 분석 이론']};
  const lesson=lessons[r.lesson];
  const url=/^10\.\d+\//.test(r.doi)?'https://doi.org/'+esc(r.doi):'';
  const pm=/^\d+$/.test(r.pmid)?'https://pubmed.ncbi.nlm.nih.gov/'+r.pmid+'/':'';
  const link=(u,t)=>'<a target="_blank" rel="noopener noreferrer" href="'+u+'">'+t+'</a>';
  const authors=r.authors.split(', ').map(n=>'<span itemprop="author" itemscope itemtype="https://schema.org/Person"><span itemprop="name">'+(n==='Junho Kang'?'<strong>Junho Kang</strong>':esc(n))+'</span></span>').join(', ');
  const dateLabel=r.dateKind==='issue'?'학술지 발행월':r.dateKind==='publisher'?'온라인 공개일':'논문 공개일';
  const journalDate=r.issue && r.issue!==r.date && r.issue.length>4?' · 학술지 발행 '+esc(r.issue):'';
  const full=r.pmcid && /^PMC\d+$/.test(r.pmcid)?'https://pmc.ncbi.nlm.nih.gov/articles/'+r.pmcid+'/':r.source?.startsWith('https://www.europeanreview.org/')?r.source:'';
  return `<article class="pub-entry" id="pmid-${esc(r.pmid)}" itemscope itemtype="https://schema.org/ScholarlyArticle">
  <div class="pub-date"><small>${dateLabel}</small><time itemprop="datePublished" datetime="${esc(r.date)}">${esc(r.date)}</time></div>
  <div><div class="tags"><span class="role ${r.role==="Corresponding Author"?"corresp":"r"+esc(r.role[0])}">${esc(r.role)}</span>${r.type==='Correction'?'<span>정정 공지</span>':''}${(r.topics||[]).map(t=>'<span>'+esc(t)+'</span>').join('')}</div>
  <h3 itemprop="headline">${esc(r.title)}</h3>
  <p class="pub-journal"><span itemprop="isPartOf">${esc(r.journal)}</span>${journalDate}</p>
  ${indicators(r)}
  <p>${authors}${r.initials?' <small>(일부 이름은 원문 이니셜 표기)</small>':''}</p>
  <div class="pub-links">${url?link(url,'DOI '+esc(r.doi)):'<small>DOI 미확인</small>'}${pm?link(pm,'PMID '+esc(r.pmid)):''}${full?link(full,'원문 ↗'):''}${r.relatedPMID?link('https://pubmed.ncbi.nlm.nih.gov/'+esc(r.relatedPMID)+'/',r.type==='Correction'?'원 논문 ↗':'정정 공지 ↗'):''}${lesson?link(lesson[0],'관련 학습 · '+lesson[1]):''}</div></div></article>`;
}
const $=id=>document.getElementById('pub-'+id);
const roles=['First Author','Corresponding Author','Co-author'];
const norm=s=>s.toLowerCase().normalize('NFKC').replace(/[^\p{L}\p{N}]+/gu,' ').trim();
async function fetchData(path){const res=await fetch('data/'+path+'.json'+(path==='publications'?'?v=20270102c':''));if(!res.ok)throw Error();return res.json()}
function init(rows){
 if(!Array.isArray(rows)||!rows.length)throw Error();
 const articles=rows.filter(r=>r.type==='Article');
 const years=[...new Set(rows.map(r=>(r.issue||r.date).slice(0,4)))].sort();
 const counts=arr=>roles.map(role=>arr.filter(x=>x.role===role).length);
 const totals=counts(articles);
 const annual=years.map(y=>articles.filter(x=>(x.issue||x.date).startsWith(y)));
 const max=Math.max(1,...annual.map(a=>a.length));
 const controls=['year','role','topic','type'];
 const add=(id,values)=>values.forEach(v=>$(id).add(new Option(v,v)));
 add('year',years.slice().reverse());add('topic',[...new Set(rows.flatMap(x=>x.topics||[]))].sort((a,b)=>a.localeCompare(b,'ko')));
 const metric=(n,label)=>{const m=document.createElement('div');m.className='pub-metric';const b=document.createElement('b');b.textContent=n;m.append(b,label);$('metrics').append(m)};
 metric(articles.length,'Articles');metric(totals[0],'First-author papers');metric(totals[1],'Corresponding-author papers');
 fetch('https://raw.githubusercontent.com/kangjunho/Kangsin/main/data/scholar-metrics.json',{cache:'no-cache',signal:AbortSignal.timeout(8000)}).then(res=>{if(!res.ok)throw Error();return res.json()}).catch(()=>fetchData('scholar-metrics')).then(m=>{
 for(const [id,p] of Object.entries(m.papers||{})){
  if(/^(Q2EsteoAAAAJ|search):[\w-]+$/.test(p.id)&&(p.count===null||(Number.isInteger(p.count)&&p.count>=0)))citations.set(id,p);
 }
 showCounts();
 metric(m.citations,'Citations');metric(m.hIndex,'h-index');metric(m.i10Index,'i10-index');$('snapshot').textContent='Google Scholar · '+m.updated+' 기준';
 }).catch(()=>{$('snapshot').textContent='인용 지표를 불러오지 못했습니다.'}).finally(()=>loadCounts(articles.filter(r=>!citations.has(r.pmid))));
 const stacks=nums=>nums.map((n,i)=>'<i class="c'+i+'" style="flex:'+n+'"></i>').join('');
 const summary=nums=>roles.map((r,i)=>r+' '+nums[i]).join(', ');
 const button=(id,value,html,label)=>{const b=document.createElement('button');b.type='button';b.innerHTML=html;b.title=label;b.setAttribute('aria-label',label);b.dataset.key=id;b.dataset.val=value;b.onclick=()=>{$(id).value=$(id).value===value?'':value;render()};return b};
 years.forEach((y,i)=>{const n=annual[i].length,nums=counts(annual[i]);$('bars').append(button('year',y,'<b>'+n+'</b><span style="height:'+100*n/max+'px">'+stacks(nums)+'</span>'+y,y+'년 '+n+'편 · '+summary(nums)))});
 $('split').innerHTML=stacks(totals);
 roles.forEach((r,i)=>$('legend').append(button('role',r,'<i class="c'+i+'"></i>'+r+'<b>'+totals[i]+'편 · '+Math.round(100*totals[i]/articles.length)+'%</b>',r+' '+totals[i]+'편')));
 const records=rows.map(r=>({r,html:paper(r),terms:norm([r.title,r.journal,r.authors,r.doi,r.pmid,r.alternateTitle,r.pmcid,r.metrics?.q,...(r.topics||[])].join(' '))}));
 function render(){
 const q=norm($('search').value.replace(/https?:\/\/(dx\.)?doi.org\//i,'')).split(' ');
 const [year,role,topic,type]=controls.map(id=>$(id).value);
 const list=records.filter(({r,terms})=>(!year||(r.issue||r.date).startsWith(year))&&(!role||r.role===role)&&(!topic||r.topics?.includes(topic))&&(!type||type===r.type)&&q.every(t=>terms.includes(t)));
 const n=list.filter(x=>x.r.type==='Article').length;
 $('count').textContent='논문 '+n+'편 · 정정 기록 '+(list.length-n)+'건';
 $('trend').querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',String($(b.dataset.key).value===b.dataset.val)));
 let last='';
 $('list').innerHTML=list.map(({r,html})=>{const y=(r.issue||r.date).slice(0,4);let header=last===y?'':'<h2 class="pub-year">'+Number(y)+'</h2>';last=y;return header+html}).join('')||'<p class="empty">조건에 맞는 논문이 없습니다. 검색어나 필터를 변경해 보세요.</p>';
 showCounts();
 }

 $('search').oninput=render;controls.forEach(id=>$(id).onchange=render);
 $('reset').onclick=()=>{[...controls,'search'].forEach(id=>$(id).value='');render();$('search').focus()};
 render();$('controls').hidden=false;$('impact').hidden=false;
}
fetchData('publications').then(init).catch(()=>{$('count').textContent='저장된 논문 목록을 표시합니다. 최신 목록은 새로고침해 주세요.'});
})();