(()=>{'use strict';
const get=async p=>{const r=await fetch(p);if(!r.ok)throw Error(p);return r.json()};
const el=(tag,cls,txt)=>{const n=document.createElement(tag);if(cls)n.className=cls;if(txt)n.textContent=txt;return n};
const norm=s=>String(s||'').trim().toLowerCase();
const safePage=p=>typeof p==='string'&&/^research\/[a-z0-9-]+\/index\.html$/i.test(p);
get('data/home-featured.json').then(cfg=>{
get('data/publications.json').then(data=>{const rows=cfg.publications.map(t=>data.find(p=>norm(p.title)===norm(t))).filter(Boolean);if(rows.length!==cfg.publications.length)return;const f=document.createDocumentFragment();for(const p of rows){const a=el('article','pub');a.append(el('strong','',p.title),el('span','',p.journal+' · '+String(p.date||'').slice(0,4)));f.append(a)}document.querySelector('#home-selected-publications').replaceChildren(f)}).catch(()=>{});
get('data/research-projects.json').then(data=>{const rows=cfg.projects.map(id=>data.find(p=>p.id===id)).filter(p=>p&&safePage(p.page));if(rows.length!==cfg.projects.length)return;const f=document.createDocumentFragment();for(const p of rows){const a=el('a','home-project');a.href=p.page;a.append(el('span','project-category',p.category),el('h3','',p.title),el('p','',p.description),el('span','project-meta',[p.status,p.access].filter(Boolean).join(' · ')));f.append(a)}document.querySelector('#home-projects').replaceChildren(f)}).catch(()=>{});
}).catch(()=>{});})();