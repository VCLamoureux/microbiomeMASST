"""Rebuild the microbiomeMASST app references and optionally replay saved searches.
Python 3.9+ with standard library only. See README.md. No network access.
"""
from pathlib import Path
import argparse, csv, hashlib, json, re
from collections import Counter, defaultdict

def stem(path):
    return re.sub(r'\.[^.]*$', '', path.rsplit('/',1)[-1])

def hitkey(usi):
    parts=usi.rsplit(':scan',1)[0].split(':')
    if len(parts)<3:
        raise ValueError(f'Invalid spectrum identifier {usi}')
    return parts[1],stem(parts[-1])

def read_rows(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)

def write_rows(path,head,rows):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.writer(f)
        w.writerow(head)
        w.writerows(rows)

def dump(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,separators=(',',':')),encoding='utf-8')

def load(path):
    return json.loads(path.read_text(encoding='utf-8'))

def sha(path):
    digest=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1048576),b''):
            digest.update(chunk)
    return digest.hexdigest()

def rollup(direct,meta):
    total=Counter()
    for start,count in direct.items():
        n=start
        while n in meta:
            total[n]+=count
            n=meta[n]['Parent_ID']
    return total

def build(source,tree,out):
    out.mkdir(parents=True,exist_ok=True)
    metadata={}
    children=defaultdict(list)
    for r in read_rows(tree):
        group=r['ID']
        if group in metadata or group in ('NA',''):
            raise ValueError('Missing or repeated tree ID '+group)
        metadata[group]=r
        children[r['Parent_ID']].append(group)
    roots=[n for n,r in metadata.items() if r['Parent_ID'] not in metadata]
    if roots!=['1']: raise ValueError('Review the root or unresolved parents')
    for n in metadata:
        seen=set()
        while n in metadata:
            if n in seen: raise ValueError('Tree cycle at '+n)
            seen.add(n)
            n=metadata[n]['Parent_ID']
    # Preserve all explicit assignments, including valid IDs on internal nodes.
    # This file key is the same one used by fileUsi() in the archived client.
    groups=defaultdict(set)
    inventory=set()
    paths=set()
    accessions=set()
    unresolved=defaultdict(set)
    for r in read_rows(source):
        a,path,node=r['MassIVE'],r['Filepath'],r['ID']
        k=a,stem(path)
        if not a or not k[1]: raise ValueError('Incomplete file key')
        paths.add(path)
        accessions.add(a)
        inventory.add(k)
        if node in metadata:
            groups[k].add(node)
        else:
            unresolved[node].add(k)
    # No inferred membership. Every eligible key, including common ones, is present.
    ref={a:{'d':None,'e':{}} for a in sorted(accessions)}
    direct=Counter()
    for (a,file),ids in sorted(groups.items()):
        members=sorted(ids)
        ref[a]['e'][file]=members if len(members)>1 else members[0]
        direct.update(members)
    denom=rollup(direct,metadata)
    def clean(s):return None if s in ('NA','') else s
    def make(n):
        r=metadata[n]
        t={'ID':n,'name':r['SampleType'],'NCBI':clean(r['NCBITaxonomy']),
           'Interventions':clean(r['Interventions']),'Community_composition':clean(r['Community_composition']),
           'type':'node','children':[make(c) for c in children[n]]}
        if clean(r['NCBIRank']):t['Rank']=r['NCBIRank']
        t['group_size']=denom[n]
        return t
    dump(out/'microbiomemasst_map.json',ref)
    dump(out/'microbiomemasst_tree.json',make('1'))
    stats={'file_info_sha256':sha(source),'tree_df_sha256':sha(tree),'dataset_accessions':len(accessions),
       'distinct_paths':len(paths),'distinct_file_keys':len(inventory),'keys_with_a_valid_group':len(groups),
       'tree_nodes':len(metadata),'root_group_assignments':denom['1'],
       'keys_by_unresolved_ID_including_keys_with_other_memberships':{i:len(v) for i,v in sorted(unresolved.items())}}
    dump(out/'reference_checks.json',stats)
    return metadata,children,groups,inventory,denom

def replay(raw,meta,children,groups,inventory,denom,out):
    data=load(raw)
    hits=data['results']
    if data.get('truncated_reason') or data.get('total_results') not in (None,len(hits)):
        raise ValueError('Incomplete results in '+str(raw))
    best={}
    for hit in hits:
        if hit['Cosine']<0.7 or hit['Matching Peaks']<4 or abs(hit['Delta Mass'])>0.02001:
            raise ValueError('Unexpected search filters in '+str(raw))
        key=hitkey(hit['USI'])
        if key not in best or hit['Cosine']>best[key]['Cosine']: best[key]=hit
    matched=defaultdict(list)
    for key,h in best.items():
        for group in sorted(groups.get(key,())):
            matched[group].append(h)
    branch=rollup({n:len(v) for n,v in matched.items()},meta)
    if any(v>denom[n] for n,v in branch.items()):raise ValueError('Numerator above denominator')
    panel=raw.name[:-len('_raw.json')]
    rows=[]
    for n in sorted(matched,key=lambda n:(-len(matched[n]),n)):
        matched[n].sort(key=lambda s:-s['Cosine'])
        h=matched[n][0]
        rows.append([n,meta[n]['SampleType'],len(matched[n]),denom[n],format(h['Cosine'],'.4f'),
            h['USI'],branch[n],format(branch[n]/denom[n],'.4g') if denom[n] else ''])
    out.mkdir(parents=True,exist_ok=True)
    write_rows(out/(panel+'_nodes.csv'),['Group','Sample group','MatchedFiles','ReferenceFiles','BestCosine',
        'ExampleUSI','SubtreeMatchedFiles','Occurrence'],rows)
    def pruned(n):
        return {'id':n,'name':meta[n]['SampleType'],'group':denom[n],
           'direct':len(matched.get(n,[])),'matched':branch[n],
           'children':[pruned(c) for c in children[n] if branch[c]]}
    dump(out/(panel+'_tree.json'),pruned('1'))
    dump(out/(panel+'_mapped.json'),matched)
    return branch,matched,best

if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('file_info',type=Path)
    args.add_argument('tree_df',type=Path)
    args.add_argument('out',type=Path)
    args.add_argument('--searches',type=Path,help='Folder with the saved *_raw.json searches')
    opt=args.parse_args()
    state=build(opt.file_info,opt.tree_df,opt.out/'reference')
    print('Reference built.',len(state[0]),'nodes.',state[-1]['1'],'assignments.')
    if opt.searches:
        for raw in sorted(opt.searches.glob('*_raw.json')):
            branch,matched,best=replay(raw,*state,opt.out/'panels')
            print(raw.stem,len(best),'hit keys,',len(matched),'direct groups,',branch['1'],'branch assignments.')
