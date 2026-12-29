"""Predict genes with Pyrodigal and search them for repair and replication genes with PyHMMER.

Usage: CS_WORKDIR=<working folder> python search_repair_genes.py <part>
Reads genomes and tables from <working folder>/.cache and writes proteins and gene calls there.
"""
import pyrodigal,pyhmmer,gzip,os,sys,pickle,time,numpy as np,pandas as pd
WD=os.environ['CS_WORKDIR']+'/.cache/'; G=WD+'genomes/'; part=int(sys.argv[1]); 
R=pd.read_pickle(WD+'gtdb/R.pkl');PA=pd.read_pickle(WD+'gtdb/PA.pkl'); need=[int(x) for x in pickle.load(open(WD+'gl.pkl','rb'))]
g2h=pickle.load(open(WD+'hmm/g2h.pkl','rb'));cut=pickle.load(open(WD+'hmm/cut.pkl','rb')); h2g={h:k for k,v in g2h.items() for h in v}
hm=list(pyhmmer.plan7.HMMFile(WD+'hmm/repair.hmm')); alpha=pyhmmer.easel.Alphabet.amino()
tt=R.ncbi_translation_table.astype(str).values; phy=R.phylum.astype(str).values
P=WD+'prot/'; os.makedirs(P,exist_ok=True)
from collections import Counter
def one(i):
    CC=Counter();ST=Counter()
    f=G+R.accession.values[i]+'.fna.gz'
    seqs=[];cur=[]
    for l in gzip.open(f,'rt'):
        if l[0]=='>':
            if cur: seqs.append(''.join(cur).upper()); cur=[]
        else: cur.append(l.strip())
    seqs.append(''.join(cur).upper()); seqs=[s for s in seqs if len(s)>=200]
    tot=sum(map(len,seqs)); 
    if tot<100000: return None
    def call(table):
        gf=pyrodigal.GeneFinder(meta=False); gf.train(*[s.encode() for s in seqs],translation_table=table); return [gf.find_genes(s.encode()) for s in seqs]
    gs=call(11); cb=sum(g.end-g.begin+1 for x in gs for g in x); tab=11
    if cb/tot<0.75 and tt[i] in ("4","25","4.0","25.0") or phy[i] in ("p__Bacillota_I","p__Mycoplasmatota"):
        g4=call(4); c4=sum(g.end-g.begin+1 for x in g4 for g in x)
        if c4>cb*1.08 : gs=g4;cb=c4;tab=4
    out=[];prots=[];gcs=[];codgc=0;codn=0
    for ci,x in enumerate(gs):
        for gi,g in enumerate(x):
            s=g.sequence(); codgc+=s.count('G')+s.count('C'); codn+=len(s)
            aa=g.translate().rstrip('*'); out.append(f'>{i}_{ci}_{gi}\n{aa}\n'); CC.update(s[k:k+3] for k in range(3,len(s)-3,3)); ST[s[-3:]]+=1; prots.append(pyhmmer.easel.TextSequence(name=f'{ci}_{gi}'.encode() if BY else f'{ci}_{gi}',sequence=g.translate().rstrip('*')).digitize(alpha))
    gzip.open(P+f'{i}.faa.gz','wt',compresslevel=3).write(''.join(out)); allgc=sum(s.count('G')+s.count('C') for s in seqs); acgt=sum(len(s)-s.count('N') for s in seqs)
    best={}
    for hits in pyhmmer.hmmsearch(hm,prots,cpus=1,E=1e-5,Z=4000):
        a=hits.query.accession; a=a.decode() if isinstance(a,bytes) else a; fam=h2g.get(a); 
        if fam is None: continue
        for h in hits:
            r=h.score/cut[a]; n=h.name; b=best.setdefault(n,{}); 
            if r>b.get(fam,(0,0))[0]: b[fam]=(r,h.score)
    pres={}
    for n,b in best.items():
        fam=max(b,key=lambda k:b[k][0]); pres[fam]=max(pres.get(fam,0),b[fam][0])
    return dict(cod=dict(CC),stop=dict(ST),i=i,tab=tab,size=tot,ngene=len(prots),cd=cb/tot,gc=100*allgc/acgt,gc_cod=100*codgc/max(codn,1),gc_nc=100*(allgc-codgc)/max(acgt-codn,1),**{'h_'+k:v for k,v in pres.items()})
BY=True
try: pyhmmer.easel.TextSequence(name=b'x',sequence='MK')
except TypeError: BY=False
mine=need[part::2]; done={};t0=time.time();pend=list(mine);fail=[]
while pend:
    fin=os.path.exists(G+'DONE'); rest=[]
    for i in pend:
        f=G+R.accession.values[i]+'.fna.gz'
        if os.path.exists(f) and time.time()-os.path.getmtime(f)>5:
            try: done[i]=one(i)
            except Exception as e: fail.append((i,repr(e)[:200]))
            if len(done)%20==0: pickle.dump((done,fail),open(WD+f'hmm2_{part}.pkl','wb')); print(len(done),len(fail),round(time.time()-t0),fail[-1:],flush=True)
        else: rest.append(i)
    if fin and len(rest)==len(pend): break
    pend=rest; time.sleep(2)
pickle.dump((done,fail),open(WD+f'hmm2_{part}.pkl','wb')); open(WD+f'hmm2_{part}.done','w').write(str(len(done)))
