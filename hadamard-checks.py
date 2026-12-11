"""Fixed dimensions for the alternating-form examples. Standard Python, exact arithmetic."""
from itertools import combinations, permutations, product
from functools import lru_cache
from math import gcd
from collections import Counter

def entries(t):
    while t:
        x = t & -t
        yield x.bit_length()-1
        t ^= x

@lru_cache(None)
def pairs(n):
    return tuple(combinations(range(n), 2))

def rank2(data):
    basis = {}
    for x in data:
        while x:
            j = x.bit_length()
            if j not in basis:
                basis[j] = x
                break
            x ^= basis[j]
    return len(basis)

def lists(n, d=0):
    """All ordered vector lists in coordinates of the first independent members."""
    if n == 0:
        yield (),d
    else:
        for a in range((1<<d)+1):
            for t,r in lists(n-1,d+int(a==(1<<d))):
                yield (a,)+t,r

@lru_cache(None)
def forms(d,m):
    ans=[]
    for mask in range(1<<len(pairs(d))):
        mat=[0]*d
        for j in entries(mask):
            a,b=pairs(d)[j]
            mat[a]|=1<<b
            mat[b]|=1<<a
        if 2*d-rank2(mat)<=2*m:
            ans.append(tuple(mat))
    return ans

def mult(rows,t):
    x=0
    for j in entries(t):
        x ^= rows[j]
    return x

def labels(n,m):
    for v,d in lists(n):
        for b in forms(d,m):
            gram=0
            for j,(a,c) in enumerate(pairs(n)):
                gram|=(((mult(b,v[a])&v[c]).bit_count()&1)<<j)
            yield v,gram

@lru_cache(None)
def canonical(v):
    span={0:0}
    for x in v:
        if x not in span:
            n=len(span)
            span.update({u^x:i+n for u,i in span.items()})
    return tuple(span[x] for x in v)

def reduced(f,s):
    stack=[]
    for j in entries(s):
        j=(f>>j)&1
        if stack and stack[-1]==j:
            stack.pop()
        else:
            stack.append(j)
    return stack

class ExactRank:
    def __init__(self):
        self.basis = {}
    def add(self,row):
        while row:
            j=min(row)
            if j not in self.basis:
                self.basis[j]=row
                return
            other=self.basis[j]
            a,b=row[j],other[j]
            row={i:b*row.get(i,0)-a*other.get(i,0) for i in row.keys()|other.keys()}
            g=gcd(*row.values()) or 1
            row={i:c//g for i,c in row.items() if c}

def dimensions(k,m):
    n=k-1
    labels_full={t:j for j,t in enumerate(labels(n,m))}
    rank=ExactRank()
    for f in range(1,1<<n):
        # Position 0 is the origin. Bit i of f refers to position i+1.
        # Classical translations and transvections kill odd Walsh parity for either label.
        tests=[s for s in range(1<<k) if not s.bit_count()%2
               and not (s&(f<<1)).bit_count()%2 and reduced(f<<1,s)]
        if not tests: continue
        j=next(entries(f))
        flip=[sum(((((f>>a)&(t>>b))^((f>>b)&(t>>a)))&1)<<h
                  for h,(a,b) in enumerate(pairs(n))) for t in range(1<<n)]
        signs=[[1-2*((t&(s>>1)).bit_count()%2) for t in range(1<<n)] for s in tests]
        # h is chosen so that w at the first position labeled 1 vanishes.
        for w,B in labels(n-1,m-1):
            base=w[:j]+(0,)+w[j:]
            z=tuple(4*x+2*((f>>i)&1) for i,x in enumerate(base))
            G=sum(((B>>l)&1)<<pairs(n).index((a+int(a>=j),b+int(b>=j)))
                  for l,(a,b) in enumerate(pairs(n-1)))
            idx=[labels_full[canonical(tuple(x+((t>>i)&1) for i,x in enumerate(z))),G^flip[t]]
                 for t in range(1<<n)]
            for sig in signs:
                row=Counter()
                for a,b in zip(idx,sig):
                    row[a]+=b
                rank.add({a:b for a,b in row.items() if b})
    return len(labels_full),len(rank.basis),len(labels_full)-len(rank.basis)

def check_small_orders():
    # Exponents of dephased order-p rows, omitting the zero exponent.
    for p in (3,5,7):
        rows=[t for t in permutations(range(1,p))
              if len({(x-i)%p for i,x in enumerate(t,1)}-{0})==p-1]
        assert len(rows)=={3:1,5:3,7:19}[p]
        if p==5:
            assert rows==[tuple(a*i%p for i in range(1,p)) for a in (2,3,4)]
        if p==7:
            # Common neighbors with the identity, i.e. edges in its neighborhood.
            def adjacent(f,g):
                return len({(a-b)%p for a,b in zip(f,g)}-{0}) == p-1
            linear={tuple(t*j%p for j in range(1,p)) for t in range(2,p)}
            assert linear<=set(rows)
            for f in rows:
                friends={g for g in rows if adjacent(f,g)}
                assert friends==(linear-{f} if f in linear else set())
                print("".join(map(str,f)),len(friends))
            assert len(list(permutations(range(1,p))))**2//(p-1)==86400
        print("Order",p,"degree",len(rows))
    S=[(0,)+a for a in permutations(range(1,5))]
    arrays={tuple(x*y%5 for x in a for y in b) for a,b in product(S,S)}
    assert len(arrays)==144
    def group(generators):
        identity=tuple(range(5))
        seen={identity}
        todo=[identity]
        while todo:
            x=todo.pop()
            for y in generators:
                z=tuple(x[j] for j in y)
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
        return frozenset(seen)
    copies={group([tuple(a.index((a[i]+1)%5) for i in range(5))]) for a in S}
    assert len(copies)==6
    for x,y in combinations(copies,2):
        G=group(x|y)
        assert len(G)==60
        counts=[sum(sum(x==j for j,x in enumerate(g))**k for g in G) for k in range(1,6)]
        assert counts==[60*c for c in (1,2,5,16,63)]
    print(len(arrays),"dephased arrays and",len(copies),"translation groups; all pair tests passed.")
    circular=[v for v in permutations(range(5))
              if len({(v[i]+v[(i+1)%5])%5 for i in range(5)})==5]
    assert len(circular)==20 and all((v[1]-v[0])*i%5==(v[i]-v[0])%5 for v in circular for i in range(5))
    print(len(circular),"cyclic lists at order 5")

def check_directions():
    # Even subsets on 2m+1 letters with parity of intersection as symplectic form.
    for m in range(2,6):
        vectors={3<<i for i in range(2*m)}|{15}
        todo=list(vectors)
        while todo:
            x=todo.pop()
            for y in list(vectors):
                if (x&y).bit_count()%2 and x^y not in vectors:
                    vectors.add(x^y)
                    todo.append(x^y)
        assert len(vectors)==4**m-1
        print("Order",4**m,"directions obtained from",2*m+1,"directions:",len(vectors))

def check_word_counts():
    for n in (2,3,4):
        for q in (2,3,4):
            # Each weight is the exponent vector for the n-1 independent cyclic parameters.
            # Walk on alternating words, recording their folded weights modulo q.
            zero=(0,)*n
            current=Counter({(0,zero):1})
            seen=set(current)
            for k in range(1,10):
                new=Counter()
                for (parity,b),value in current.items():
                    new[parity,b]+=n*value
                    for j in range(n):
                        c=list(b)
                        c[j]+=(-1)**parity
                        new[1-parity,tuple((i-c[0])%q for i in c)]+=value
                current=new
                seen.update(current)
                if k<=4:
                    count=0
                    for word in product(range(2*n),repeat=k):
                        w=[i-n for i in word if i>=n]
                        if len(w)%2: continue
                        b=[w[::2].count(i)-w[1::2].count(i) for i in range(n)]
                        count+=all((b[i]-b[(i+r)%n])%q==0 for i in range(n) for r in range(n))
                    assert count==current[0,zero]
            assert len(seen)==2*q**(n-1)//gcd(n,q)
    print("Folded word dimensions and counts passed.")

def tableaux(k,d):
    @lru_cache(None)
    def paths(t):
        if not sum(t): return 1
        return sum(paths(t[:i]+(t[i]-1,)+t[i+1:]) for i in range(d)
                   if t[i]>(t[i+1] if i+1<d else 0))
    def partitions(s,depth,bound):
        if not depth:
            if s==0:yield ()
            return
        for l in range(min(bound,s)+1):
            for rest in partitions(s-l,depth-1,l):
                yield (l,)+rest
    return sum(paths(a)**2 for a in partitions(k,d,k))

def check_shifts():
    """Construct the shift and its lift directly in binary coordinates.

    Test all normalized symmetric sign lists for orders 4,8,...,20.
    The center is written additively modulo 4, with 1 representing i.
    """
    def xor(v, basis):
        out = 0
        for j in entries(v):
            out ^= basis[j]
        return out
    def eliminate(v, key, rows):
        while v:
            j = v.bit_length()-1
            if j not in rows:
                break
            a,b = rows[j]
            v ^= a
            key ^= b
        return v,key
    def relations(columns):
        rows = {}
        for j,v in enumerate(columns):
            z,h = eliminate(v, 1<<j, rows)
            if z:
                rows[z.bit_length()-1] = (z,h)
            else:
                yield h
    counts=Counter()
    for n in range(4,21,4):
        for middle in product(range(2),repeat=n//2-1):
            eps = (0,0)+middle+middle[-2::-1]+(0,)
            assert len(eps)==n and all(eps[i]==eps[-i] for i in range(n))
            pair=[sum((eps[i-j]^eps[i]^eps[j])<<j for j in range(n)) for i in range(n)]
            rows={}
            ind=[]
            p=[]
            for i,v in enumerate(pair):
                z,h = eliminate(v,0,rows)
                if z:
                    unit=1<<len(ind)
                    ind.append(i)
                    rows[z.bit_length()-1]=(z,h^unit)
                    h=unit
                p.append(h)
            dim=len(ind)
            assert dim%2==0
            T=[p[(i+1)%n]^p[1] for i in ind]
            D=[t^(1<<j) for j,t in enumerate(T)]
            for i,v in enumerate(p):
                assert xor(v,T)==p[(i+1)%n]^p[1]
            powers=[1<<j for j in range(dim)]
            for step in range(dim):
                powers=[xor(x,D) for x in powers]
            l=dim-rank2(powers)
            # Representatives of the basis vectors are involutions, ordered by index.
            lower=[sum(((pair[i]>>ind[k])&1)<<k for k in range(j)) for j,i in enumerate(ind)]
            def c(v,w):
                return sum((lower[j]&w).bit_count() for j in entries(v))%2
            phases=[c(t,t) for t in T]
            def lift(x):
                out=phase=0
                for j in entries(x):
                    phase += phases[j]+2*c(out,T[j])
                    out ^= T[j]
                return out,phase%4
            # Correct the signs of the images to fix the whole fixed subspace.
            fixed=list(relations(D))
            eq={}
            for x in fixed:
                out,u=lift(x)
                assert out==x and u%2==0
                z,b=eliminate(x,u//2,eq)
                assert z
                eq[z.bit_length()-1]=(z,b)
            for j in sorted(eq):
                z,b=eq[j]
                correction=b^sum(phases[i]//2 for i in entries(z))%2
                phases[j]+=2*correction
            assert all(lift(x)==(x,0) for x in fixed)
            for r,v in enumerate(p[1:],1):
                t=v
                angle=0
                for k in range(1,n+1):
                    t,u=lift(t)
                    angle=(angle+u)%4
                    if t==v:
                        exceptional=(l>0 and k&-k==l and r%2==1)
                        assert angle==2*exceptional, (n,eps,r,k,l,angle)
                        if l and (l&(l-1))==0 and r%l:
                            assert k%l==0
                        counts[exceptional]+=1
    print("Shift lemma, signs + and -:",counts[False],counts[True])
    assert counts[True]>0

def check_williamson():
    half=[(1,5,9,10,12),(2,3,6,8,13,14),(1,2,5,6,7,8,10),(1,2,4,5,6,8,10,11)]
    neg=[set(a)|{29-i for i in a} for a in half]
    signs=[[1-2*(j in t) for j in range(29)] for t in neg]
    for k in range(29):
        assert sum(x[j]*x[(j+k)%29] for x in signs for j in range(29))==116*(k==0)
    print("Williamson identity at length 29 verified.")

def check_fourth_moment():
    def test(x):
        a=b=0
        for mask in product((0,1),repeat=4):
            u,v,w,z=(p^q for p,q in zip(x,mask))
            sign=(-1)**sum(mask)
            a+=sign*(u==w and v==z)
            b+=sign*((u^v^w^z)==0)
        return a,b
    assert test((0,2,4,6))==(0,8)
    assert test((0,2,0,2))==(4,8)
    print("Two fourth-moment Walsh tests verified.")


if __name__=='__main__':
    check_small_orders()
    check_shifts()
    check_williamson()
    check_fourth_moment()
    check_word_counts()
    check_directions()
    for k in range(1,6):
        for m in range(2,max(k,3)):
            orbit_count,equations,c=dimensions(k,m)
            assert c==tableaux(k,2**m)
            print("k=%d m=%d: classical %d, rank %d, moment %d" % (k,m,orbit_count,equations,c))
    assert [tableaux(6,d) for d in (4,8)]==[694,720]
