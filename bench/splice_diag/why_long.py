import re, collections, sys
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
sam, d = sys.argv[1], sys.argv[2]
truth={}
with open(f'{d}/reads.truth.tsv') as f:
    next(f)
    for l in f:
        x=l.rstrip('\n').split('\t'); truth[x[0]]=(x[7],[tuple(map(int,b.split('-'))) for b in x[8].split(';')])
def parse(pos,cig):
    r=pos; introns=[]; bl=[]
    for n,op in CIG.findall(cig):
        n=int(n)
        if op in 'M=XD':
            if bl and bl[-1][1]==r: bl[-1][1]+=n
            else: bl.append([r,r+n])
            r+=n
        elif op=='N': introns.append((r,r+n)); r+=n
    return bl,introns
recs=collections.defaultdict(list)
for l in open(sam):
    if l[0]=='@': continue
    p=l.split('\t'); fl=int(p[1])
    if fl&0x104: continue
    recs[p[0]].append((fl,int(p[3])-1,p[5],int(p[4])))
cat=collections.Counter(); exlen=collections.Counter()
for r,(gs,bb) in truth.items():
    tin=[(bb[i][1],bb[i+1][0]) for i in range(len(bb)-1)]
    if not tin: continue
    R=recs.get(r,[])
    prim=[x for x in R if not x[0]&2048]
    if not prim: cat['unmapped']+=len(tin); continue
    fl,pos,cig,mq=prim[0]
    if bool(fl&16)!=(gs=='-'): cat['wrong strand']+=len(tin); continue
    bl,ins=parse(pos,cig)
    sup=[parse(x[1],x[2]) for x in R if x[0]&2048 and bool(x[0]&16)==(gs=='-')]
    lo,hi=bl[0][0],bl[-1][1]
    for i,(a,b) in enumerate(tin):
        ex_l=bb[i][1]-bb[i][0]; ex_r=bb[i+1][1]-bb[i+1][0]
        if (a,b) in ins: cat['exact']+=1; continue
        near=[y for y in ins if abs(y[0]-a)<=20 and abs(y[1]-b)<=20]
        if near: cat['shifted<=20']+=1; continue
        if lo < a and hi > b:
            cat['spanned, no junction (D/other N)']+=1
        elif any(any((y==(a,b)) for y in s[1]) for s in sup): cat['in supplementary']+=1
        elif hi <= a+5 or lo >= b-5:
            # primary stops before the intron
            insup = any(s[0][0][0] < b+50 and s[0][-1][1] > a-50 for s in sup)
            cat['outside primary'+(' (supp covers)' if insup else '')]+=1
            exlen[min(min(ex_l,ex_r)//25*25,200)]+=1
        else: cat['partial']+=1
tot=sum(cat.values())
for k,v in cat.most_common(): print(f'{v:8d} {100*v/tot:6.2f}% {k}')
print('min flanking exon len for outside-primary misses:', sorted(exlen.items()))
