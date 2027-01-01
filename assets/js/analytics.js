(function () {
  'use strict';

  const measurementId = 'G-9S41Y6NWFB';
  const localHosts = new Set(['localhost', '127.0.0.1', '0.0.0.0']);

  if (window.__kangAnalyticsLoaded || location.protocol === 'file:' || localHosts.has(location.hostname)) {
    return;
  }

  window.__kangAnalyticsLoaded = true;
  // Scope the preference to this site on the shared GitHub Pages origin.
  let excluded = navigator.webdriver === true || location.pathname.endsWith('/visitor-settings.html');
  const preview = new URLSearchParams(location.search).get('ks_preview');
  try {
    if (preview === '1') sessionStorage.setItem('kangsin.preview','1');
    if (preview === '0') sessionStorage.removeItem('kangsin.preview');
    excluded ||= sessionStorage.getItem('kangsin.preview') === '1';
    excluded ||= localStorage.getItem('kangsin.exclude') === '1';
  } catch (_) { excluded = true; }
  if (excluded) {
    window['ga-disable-' + measurementId] = true;
    return;
  }
  window.addEventListener('storage', e => {
    if(e.key === 'kangsin.exclude' && e.newValue === '1') window['ga-disable-' + measurementId] = true;
  });
  window.dataLayer = window.dataLayer || [];
  window.gtag = window.gtag || function () {
    window.dataLayer.push(arguments);
  };

  const googleTag = document.createElement('script');
  googleTag.async = true;
  googleTag.src = `https://www.googletagmanager.com/gtag/js?id=${measurementId}`;
  document.head.appendChild(googleTag);

  window.gtag('js', new Date());
  window.gtag('config', measurementId, { send_page_view: false });

  function currentPagePath() {
    return location.pathname.replace(/\/index\.html$/, '/');
  }

  window.gtag('event', 'page_view', {
    page_title: document.title,
    page_location: location.origin + currentPagePath(),
    page_path: currentPagePath()
  });

  function recordClick(e) {
    if (e.type === 'auxclick' && e.button !== 1) return;
    const el = e.target.closest?.('a[href],button,.copy-btn');
    if (!el) return;
    const send = name => window.gtag('event', name, {page_path: currentPagePath()});
    if (el.matches('.copy-btn,button[onclick*="copyCode"]')) return send('code_copy_click');
    if (!el.matches('a[href]')) return;
    let url;
    try { url = new URL(el.href, location.href); } catch (_) { return; }
    const publication = /\/publications\.html$/.test(location.pathname);
    if (['doi.org','dx.doi.org'].includes(url.hostname)) return send(publication ? 'publication_doi_click' : 'reference_doi_click');
    if (url.hostname === 'pubmed.ncbi.nlm.nih.gov') return send(publication ? 'publication_pubmed_click' : 'reference_pubmed_click');
    if (el.hasAttribute('download') || /\.(zip|gz|r|rmd|qmd|py|ipynb|csv|tsv|xlsx?|pdf|rds|rdata|sh)$/i.test(url.pathname)) return send('resource_download_click');
    if (url.hostname === 'github.com') send('github_link_click');
  }
  ['click','auxclick'].forEach(type => document.addEventListener(type, recordClick, true));

  document.addEventListener('shown.bs.tab', function (event) {
    const target = event.target.getAttribute('data-bs-target') || event.target.getAttribute('href') || '';
    const sectionName = target.replace(/^#/, '') || event.target.textContent.trim();

    window.gtag('event', 'section_view', {
      section_name: sectionName,
      page_title: document.title,
      page_path: currentPagePath()
    });
  });
})();
