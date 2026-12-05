"""Check numbering, cross-references, the roadmap and display punctuation in the revised article."""
from pathlib import Path
import re
from collections import Counter
def check():
    root=Path(__file__).resolve().parents[1]
    t=(root/'PAPER_COMPLETE.md').read_text(encoding='utf8')
    body,bib=t.split('## References\n')
    ids=re.findall(r'<a id="([^"]+)"></a>',t)
    assert len(set(ids))==len(ids)
    links=re.findall(r'\[([^]\n]+?)\]\(#([^)]+)\)',t)
    assert not set(k for a,k in links)-set(ids)
    assert not re.findall(r'[\x00-\x08\x0b-\x1f]|@@|TODO|FIXME|TBD',t)
    rom="I II III IV V VI VII VIII".split()
    assert re.findall(r'^## ([IVX]+)\. ',body,re.M)==rom
    assert re.findall(r'^## Appendix ([A-Z])\. ',body,re.M)==list('ABCDEFGHIJ')
    intro=body.split('## I. Introduction')[1].split('## II.')[0]
    road=intro.split('<a id="fig-overview">')[0].strip().split('\n\n')[-1]
    assert re.findall(r'\[([IVX]+)\]\(#sec-',road)==rom[1:]
    assert t.splitlines()[2]=='Qiwei Zhang' and t.count('Qiwei Zhang')==1
    assert 150<=len(body.split('## Abstract\n')[1].split('<a id="sec-intro">')[0].split())<=220
    assert not re.search(r'\b(?:colour|teal|green|IX)\b',body,re.I)
    assert 'https://arxiv.org/abs/2611.08247' in bib and 'arxiv.org/html/' not in bib
    assert t.count('## Declaration of AI use')==1
    assert 'The author takes full responsibility' in t
    for key,n in [('Theorem',8),('Lemma',2),('Corollary',2),('Proposition',4),('Figure',5),('Table',9)]:
        seq=re.findall(r'^\*\*'+key+r' (\d+)\b',body,re.M)
        assert list(map(int,seq))==list(range(1,n+1)),(key,seq)
        assert all(int(x)<=n for x in re.findall(key+r' (\d+)\b',body))
    for part in re.split(r'^## ',body,flags=re.M):
        nums=re.findall(r'^### (?:([A-J])\.)?([A-Z]|\d+)\. ',part,re.M)
        if not nums:continue
        for i,(a,k) in enumerate(nums,1):
            if a:assert part.startswith('Appendix '+a+'.') and k==str(i),(part[:30],nums)
            else:assert k==chr(i+64),(part[:30],nums)
    assert len(re.findall(r'^\|[ :|-]+\|$',body,re.M))==9
    assert len(re.findall(r'!\[[^]]+\]\(figures/\w+\.png\)',body))==5
    for a,k in links:
        near=t.split('<a id="'+k+'"></a>')[1].lstrip()[:550]
        if k.startswith('ref-'):assert a.lstrip('[')==k[4:] and near.startswith('['+k[4:]+'] '),(a,k)
        elif k.startswith('fig-'):assert '**Figure '+a+'.' in near,(a,k)
        elif k.startswith('tab-'):assert near.startswith('**Table '+a+'.'),(a,k)
        elif k.startswith('sec-'):
            if re.fullmatch(r'[IVX]+ [A-Z]',a):
                section,sub=a.split()
                parent=re.findall(r'^## ([IVX]+)\. ',body.split('<a id="'+k+'">')[0],re.M)[-1]
                assert parent==section and near.startswith('### '+sub+'. '),(a,k,parent,near[:60])
            elif k=='sec-upper' and a=='G.1':assert '### G.1.' in near
            else:assert re.match(r'##+ (?:Appendix )?'+re.escape(a)+r'\.',near),(a,k,near[:70])
        elif k.startswith('eq-'):assert r'\tag{'+a.strip('()')+'}' in near,(a,k)
        elif k.startswith(('lem-','thm-','cor-','prop-')):assert re.search(r'\*\*(?:Theorem|Corollary|Lemma|Proposition) '+a+r'\b',near),(a,k)
    tags=re.findall(r'\\tag\{([A-Z]?\d+)\}',body)
    assert tags==[str(i) for i in range(1,20)]+[a+str(i) for a,n in [('A',2),('B',5),('D',3),('E',1),('G',5),('H',1),('I',1)] for i in range(1,n+1)],tags
    displays=list(re.finditer(r'\$\$(.*?)\$\$',body,re.S))
    for m in displays:
        z=re.sub(r'\\(?:end\{(?:aligned|cases)\}|tag\{.*?\})','',m[1]).strip()
        after=body[m.end():].strip()
        assert z[-1] in '.,' and not (z[-1]=='.' and after[0].islower()) and not (z[-1]==',' and after[0].isupper()),(z,after[:35])
    prose=re.sub(r'\$\$.*?\$\$|\$[^$\n]+\$','',body,flags=re.S)
    assert not re.search(r'(?:Section|Sec\.) [1-9]|§\d|\(10[abc]\)',prose)
    assert not set(re.findall(r'\(([A-Z]?\d+)\)',prose))-set(tags)
    assert not re.search(r'(?<!\[)\([A-Z]?\d+\)',prose)
    for match in re.finditer(r'\[\([A-Z]?\d+\)\]\(#eq-[^)]+\)',prose):
        assert re.search(r'(?:Equation |Eqs?\. |Eqs\. \[\(\d+\)\]\(#eq-[^)]+\) and )$',prose[:match.start()]),match[0]
    verify_tables(root,body)
    refs=re.findall(r'^\[(\d+)\] ',bib,re.M)
    seq=list(dict.fromkeys(re.findall(r'\]\(#ref-(\d+)\)',body)))
    assert 55<=len(refs)<=75 and refs==seq==[str(i+1) for i in range(len(refs))]
    urls=re.findall(r'\]\((https://[^)]+)\)',bib)
    assert len(urls)==len(set(urls))==len(refs)
    assert len(re.findall(r'<a id="ref-\d+"></a>',bib))==len(refs)
    print('Roadmap II-VIII, appendices A-J, all subsections, 8 theorems, 4 propositions, 5 figures, 9 tables,',len(displays),'display equations,',len(tags),'tags,',len(links),'internal links and',len(refs),'ordered references verified.')
def verify_tables(root,body):
    """Compare the reported 95% limits and raw counts with all paired cases."""
    import json
    from decimal import Decimal, ROUND_CEILING
    def cases(name):
        return json.loads((root/'code'/'circuit'/name).read_text(encoding='utf8'))
    def rows(index):
        table=body.split('**Table '+str(index)+'.')[1].split('\n\n')[1]
        for row in table.splitlines()[2:]:
            label,T,*data=[x.strip().replace(',','') for x in row.strip('|').split('|')]
            yield ({'Gross':144,'Two-Gross':288}[label],int(T)),data
    def check_bound(label,raw):
        if raw==1:
            assert label=='1'
            return
        m=re.fullmatch(r'\$([1-9]\.\d{2,3})\\times10\^\{(-\d+)\}\$',label)
        assert m,label
        shown=Decimal(m[1]).scaleb(int(m[2]))
        assert Decimal(str(raw)).quantize(shown,rounding=ROUND_CEILING)==shown,(label,raw)
    replay={(r['n'],r['cycles']):r for r in cases('replay_results.json')}
    pairs={(r['n'],r['T']):r for r in cases('planning.json')}
    wt={(r['data_qubits'],r['noisy_cycles']):r for r in cases('parallel_audit_exact.json')['cases'] if r['p']=='1/1000'}
    assert len(list(rows(5)))==len(replay)==6 and len(list(rows(4)))==len(pairs)==4
    for key,(shots,term,full,tb,fb) in rows(5):
        r=replay.pop(key)
        assert [int(shots),int(term),int(full)]==[r['shots'],r['terminal']['misses'],r['full']['misses']]
        check_bound(tb,r['terminal']['upper95'])
        check_bound(fb,r['full']['upper95'])
    for key,(pb,bits,count,wb) in rows(4):
        r=pairs.pop(key)
        w=wt.pop(key)
        assert int(count)==w['exact_additive_planning_count_quantile'] and [int(bits)]*2==w['readouts_X_Z']
        check_bound(pb,r['finite_shot_bound_at_design_count'])
        check_bound(wb,w['exact_additive_planning_block_cap'])
    assert not (pairs or replay or wt)
    print('Tables 4 and 5 match the stored counts and outward-rounded upper bounds.')
if __name__=='__main__':check()

