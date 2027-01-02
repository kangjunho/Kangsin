import json, os, re, unicodedata
from datetime import datetime, timezone, timedelta
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

AUTHOR = 'Q2EsteoAAAAJ'
def norm(s):
    return ''.join(c for c in unicodedata.normalize('NFKC', s).casefold() if c.isalnum())

def sync(data, rows, old, date):
    articles = data['articles']
    totals = [next(iter(row.values()))['all'] for row in data['cited_by']['table']]
    if len(totals)!=3 or not all(type(x) is int and x>0 for x in totals):
        raise ValueError('Invalid summary')
    by_id = {}
    titles = {}
    for a in articles:
        key = a['citation_id']
        if not re.fullmatch(AUTHOR+r':[a-zA-Z0-9_-]+',key):
            raise ValueError('Unexpected profile')
        by_id[key] = a
        titles.setdefault(norm(a['title']),set()).add(key)
    papers = {}
    used = set()
    for row in rows:
        if row['type']!='Article':
            continue
        pmid = row['pmid']
        previous = old.get('papers',{}).get(pmid,{})
        key = previous.get('id')
        if key not in by_id:
            choices = titles.get(norm(row['title']),set())
            if len(choices)!=1:
                continue
            key = next(iter(choices))
        n = (by_id[key].get('cited_by') or {}).get('value')
        if n is None and previous.get('count') is not None:
            continue
        if (n is not None and (type(n) is not int or n<0)) or key in used:
            continue
        used.add(key)
        papers[pmid] = dict(id=key,count=n,date=date)
    for key,a in by_id.items():
        if key not in used:
            print('Unmatched Scholar:',key,repr(a['title'])[:250])
    print('Current matches:',len(papers),'of',sum(r['type']=='Article' for r in rows))
    if len(papers)<20 or len(papers)<0.8*len(old.get('papers',{})):
        raise ValueError('Too few matches, preserving previous snapshot')
    for pmid,record in old.get('papers',{}).items():
        if pmid not in papers and record['id'] not in used:
            papers[pmid]=record
    return dict(old,citations=totals[0],hIndex=totals[1],i10Index=totals[2],updated=date,papers=papers)

if __name__=='__main__':
    key=os.environ.get('SERPAPI_KEY')
    if not key:
        raise SystemExit('Missing SERPAPI_KEY')
    query=urlencode(dict(engine='google_scholar_author',author_id=AUTHOR,hl='en',num=100,api_key=key))
    try:
        with urlopen('https://serpapi.com/search.json?'+query,timeout=60) as response:
            data=json.load(response)
    except Exception:
        raise SystemExit('SerpApi request failed. Check key and quota.') from None
    path=Path('data/scholar-metrics.json')
    rows=json.loads(Path('data/publications.json').read_text())
    date=datetime.now(timezone(timedelta(hours=9))).date().isoformat()
    result=sync(data,rows,json.loads(path.read_text()),date)
    # Look up the JKMS paper by title only when missing from the author profile.
    pmid='40891161'
    if result['papers'].get(pmid,{}).get('date')!=date:
        row=next(r for r in rows if r['pmid']==pmid)
        query=urlencode(dict(engine='google_scholar',q='"Profiling Cytokines According to the Presence or Absence" "Preeclampsia"',hl='en',api_key=key))
        try:
            with urlopen('https://serpapi.com/search.json?'+query,timeout=45) as response:
                hits=json.load(response).get('organic_results',[])
            for a in hits[:3]:
                print('Title match candidate:',repr(a.get('title',''))[:220])
            def truncated(a):
                prefix=norm(a.get('title',''))
                info=norm(a.get('publication_info',{}).get('summary',''))
                return (len(prefix)>=110 and norm(row['title']).startswith(prefix)
                        and '2025' in info and 'shin' in info)
            valid=[a for a in hits if (truncated(a) or norm(a.get('title',''))==norm(row['title']) or
                   (norm(a.get('title','')).startswith('profilingcytokinesaccordingtothepresence') and
                    (row['doi'] in a.get('link','') or pmid in a.get('link','') or 'PMC12401738' in a.get('link','')))) and
                   re.fullmatch(r'[A-Za-z0-9_-]+',a.get('result_id',''))]
            print('Exact Scholar search matches:',len(valid))
            if len(valid)==1:
                hit=valid[0]
                n=hit.get('inline_links',{}).get('cited_by',{}).get('total')
                if (type(n) is int and n>=0) or (n is None and result['papers'].get(pmid,{}).get('count') is None):
                    result['papers'][pmid]=dict(id='search:'+hit['result_id'],date=date,count=n,doi=row['doi'])
        except Exception:
            print('DOI lookup unavailable, keeping prior data')
    path.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
