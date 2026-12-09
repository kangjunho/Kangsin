(() => {
  'use strict';
  const base = new URL('../../', document.currentScript.src);
  const path = decodeURIComponent(location.pathname).slice(decodeURIComponent(base.pathname).length) || 'index.html';
  const tabs = [['Home','index.html'],['About','about.html'],['Members','members.html'],['Publications','publications.html'],['Research & Code','research-code.html'],['E-learning','e-learning.html'],['Bioinformatics Analysis','bioinformatics-analysis.html'],['Contact','contact.html']];
  const active = path.startsWith('research/') ? 'research-code.html' : /^(theory[/-]|transcriptomics\/|wgs\/|public\/|e-learning)/.test(path) ? 'e-learning.html' : path.startsWith('tools/') ? 'bioinformatics-analysis.html' : path === 'Highlighted_Publications.html' ? 'publications.html' : path.startsWith('index_') ? 'index.html' : path;
  function links(isNav) {
    const box = document.createElement('div'); box.className='ks-links';
    for (const [label, target] of tabs) {
      const a=document.createElement('a'); a.href=new URL(target,base).href; a.textContent=label;
      if(isNav && active===target) a.setAttribute('aria-current',path===target?'page':'location');
      box.append(a);
    } return box;
  }
  function init(){
    const nav=document.getElementById('kang-site-nav'), footer=document.getElementById('kang-site-footer');
    if(nav){
      const inner=document.createElement('div'); inner.className='ks-inner';
      const brand=document.createElement('a'); brand.className='ks-brand'; brand.href=new URL('index.html',base).href;
      const logo=document.createElement('img'); logo.src=new URL('assets/images/logo.png',base).href; logo.alt='';
      const name=document.createElement('span'); name.textContent="Kang's Bioinformatics"; brand.append(logo,name);
      const menu=links(true); menu.id='ks-main-links';
      const toggle=document.createElement('button'); toggle.type='button'; toggle.className='ks-toggle'; toggle.textContent='☰ Menu'; toggle.setAttribute('aria-controls',menu.id); toggle.setAttribute('aria-expanded','false');
      toggle.addEventListener('click',()=>toggle.setAttribute('aria-expanded',String(menu.classList.toggle('ks-open'))));
      inner.append(brand,toggle,menu); nav.replaceChildren(inner);
    }
    if(footer){const inner=document.createElement('div');inner.className='ks-inner';const info=document.createElement('div');info.innerHTML="<strong>Kang's Bioinformatics</strong><p>Bioinformatics Research · Education · Data Analysis</p><p>© 2026 Kang's Bioinformatics. All rights reserved.</p>";inner.append(info,links(false));footer.replaceChildren(inner);}
  }
  if(document.readyState==='loading') document.addEventListener('DOMContentLoaded',init); else init();
})();
