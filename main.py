import glob
f,=glob.glob('/input/*')
data=list(map(int,open(f,'rb').read().split()))
out=open('/output/'+f.rsplit('/',1)[1][:-2]+'out','w')
it=iter(data); T=next(it)
def mis(adj,n):
    full=(1<<n)-1
    comp=[full^adj[i]^(1<<i) for i in range(n)]
    best=0
    for _ in range(3):
        cand=full;c=0
        while cand:
            v=-1;bd=-1;m=cand
            while m:
                b=m&-m;i=b.bit_length()-1;d=(comp[i]&cand).bit_count()
                if d>bd:bd=d;v=i
                m^=b
            c+=1;cand&=comp[v]
        if c>best:best=c
        # perturb: remove max degree vertex for next seed
        if comp:
            v=max(range(n),key=lambda i:comp[i].bit_count());full&=~(1<<v)
    full=(1<<n)-1
    def color_sort(P):
        verts=[];cols=[];color=0
        while P:
            color+=1;avail=P
            while avail:
                b=avail&-avail;v=b.bit_length()-1
                verts.append(v);cols.append(color);P&=~b;avail&=~b;avail&=~comp[v]
        return verts,cols
    def expand(R,P):
        nonlocal best
        verts,cols=color_sort(P)
        for i in range(len(verts)-1,-1,-1):
            if R+cols[i]<=best:return
            v=verts[i];newP=P&comp[v]
            if newP:expand(R+1,newP)
            elif R+1>best:best=R+1
            P&=~(1<<v)
    P=full
    changed=True
    while changed:
        changed=False;m=P
        while m:
            b=m&-m;i=b.bit_length()-1;m^=b
            if (comp[i]&P).bit_count()<best:P&=~b;changed=True
    expand(0,P)
    return best
def solve(adj,n):
    seen=0;ans=0
    for s in range(n):
        if seen>>s&1 or adj[s]==0:
            seen|=1<<s;continue
        # component
        stack=[s];seen|=1<<s;comp=[]
        while stack:
            v=stack.pop();comp.append(v);m=adj[v]&~seen
            while m:
                b=m&-m;u=b.bit_length()-1;seen|=b;stack.append(u);m^=b
        if len(comp)==1:continue
        # bipartite?
        color={comp[0]:0};stack=[comp[0]];bip=True
        while stack and bip:
            v=stack.pop();m=adj[v]
            while m:
                b=m&-m;u=b.bit_length()-1;m^=b
                if u not in color:color[u]=color[v]^1;stack.append(u)
                elif color[u]==color[v]:bip=False;break
        if bip:
            # König = max matching, Kuhn
            match={}
            def aug(v,vis):
                m=adj[v]
                while m:
                    b=m&-m;u=b.bit_length()-1;m^=b
                    if u in vis:continue
                    vis.add(u)
                    if u not in match or aug(match[u],vis):
                        match[u]=v;return True
                return False
            ans+=sum(aug(v,set()) for v in comp if color[v]==0)
        else:
            idx={v:i for i,v in enumerate(comp)};m=len(comp);sub=[0]*m
            for v in comp:
                mm=adj[v]
                while mm:
                    b=mm&-mm;u=b.bit_length()-1;mm^=b;sub[idx[v]]|=1<<idx[u]
            ans+=m-mis(sub,m)
    return ans
res=[]
for _ in range(T):
    n=next(it);m=next(it);adj=[0]*n
    for i in range(m):
        u=next(it);v=next(it);adj[u]|=1<<v;adj[v]|=1<<u
    res.append(str(solve(adj,n)))
out.write('\n'.join(res)+'\n');out.close()
