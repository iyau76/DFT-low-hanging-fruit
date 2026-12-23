"""Recheck every endpoint, cross term and slope bound. Includes threshold from below."""
from .panels import *
import hashlib, argparse
L,R=F('1.25'),F('.9')
# Adjacent panels share coefficients. At a degree change either endpoint suffices.
GRIDS={
    'h':(34,'2','4',20,'1'),
    'i':(20,'2','4',14,'.5 .56 .62 .68 .74 .79 .84'),
    'j':(23,'2','4',17,'.84 .88 .92 .95 .975 .995'),
    'k':(26,'2','4',18,'.995 1.01 1.024 1.038 1.052'),
    'l':(32,'1.75','3.5',20,'1.052 1.060 1.068 1.075'),
    'm':(36,'1.5','3.5',19,'1.075 1.083 1.089'),
    'n':(44,'1.5','3.5',21,'1.089 1.093 1.096'),
    'o':(52,'1.25','3',22,'1.096 1.097661'),
}
def endpoints(tag):
    n,A,C,p,g=GRIDS[tag]
    return [F(t) for t in g.split()]

def provepair(ds):
    c=prove(ds[0],L,R,pair=ds[1])
    assert c>0,c
    return b.out(c,False,8)

def sol(d1,d2,pair1,pair2,signs):
    z=bound(d1,d2)
    w=solve(z,L,R,parts=16)
    f=lambda m:{k:b.out(v,k not in ('m0','amp','vmin','imin','b0'),14)for k,v in m.items()}
    print('panel',float(z['b0']),float(z['b1']),None if w is None else f(w)['worst'],flush=True)
    assert w is not None and w['worst']<3
    # Kinetic inequality on the sum is insufficient. Test the mixed term as well.
    v=dict(d1)
    v['P']=d1['P']+d2['P']
    combi=dots(v)
    cross=tuple(t-a-c for t,a,c in zip(combi,pair1,pair2))
    signs.append(provepair((d1,cross)))
    return dict(bounds=f(z),certificate=f(w),slice=signs)

def group(tag,make=False):
    folder=ROOT/'trials'
    n,A,C,p,g=GRIDS[tag]
    solns=[]
    st=time.monotonic()
    if make:folder.mkdir(exist_ok=True)
    digests={}
    for j,t in enumerate(endpoints(tag)):
        fn=folder/f'{tag}{j}.json'
        if make and not fn.exists():
            rec=trial(t,n,F(A),F(C),border=p)
            fn.write_bytes((json.dumps(rec,separators=(',',':'))+'\n').encode())
        raw=fn.read_bytes()
        rec=json.loads(raw)
        digests[fn.name]=hashlib.sha256(raw).hexdigest()
        assert (F(rec['beta']),rec['N'],F(rec['A']),F(rec['C']))==(t,n,F(A),F(C))
        d=full(data(rec))
        assert d['vol'][0,0,0]>0
        if tag=='h':
            finite_hydrogen(d)
            solns.append(dict(i=b.out(d['i'],False),sigma=b.out(d['norms'][0]),
                overlap_sq=b.out(F(d['vol'][0,0,0],d['jd'])**2/d['mass'],False)))
            break
        pair=dots(d)
        sign=provepair((d,pair))
        print(tag,j,t,'slice',sign,round(time.monotonic()-st,1),flush=True)
        if j:
            solns.append(sol(prev,d,ppair,pair,[psign,sign]))
        prev,ppair,psign=d,pair,sign
    fn=ROOT/('verified_'+tag+'.json')
    result=dict(trials=digests,rows=solns)
    if make and not fn.exists():fn.write_bytes((json.dumps(result,indent=2)+'\n').encode())
    assert json.loads(fn.read_bytes())==result
    print('verified',tag,len(solns),round(time.monotonic()-st,1),flush=True)

def cover():
    pts=[]
    for k in GRIDS:
        if k=='h':continue
        p=endpoints(k)
        assert all(x<y for x,y in zip(p,p[1:]))
        if pts:assert pts[-1]==p[0]
        pts+=p
    assert pts[0]==F('.5') and pts[-1]*F('.91102821')>1

if __name__=='__main__':
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('--make',action='store_true')
    pa.add_argument('groups',nargs='?',default=''.join(GRIDS))
    args=pa.parse_args()
    cover()
    for t in args.groups:group(t,args.make)
