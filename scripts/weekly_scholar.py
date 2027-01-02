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
    path.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
