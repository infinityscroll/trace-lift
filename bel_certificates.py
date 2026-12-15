#!/usr/bin/env python3
"""Construct the output basis and verify all split blocks in trace-lift.tex.

Each run uses a reproducible sequence of trial field elements. The assertions
certify the resulting choices. Search is only for these finite illustrations,
not used by the existence proof. Python 3.10+, standard library only.
"""
import random

def primes(n):
    d=2
    while d*d<=n:
        if n%d==0:
            yield d
            while n%d==0:n//=d
        d+=1
    if n>1:yield n

def digits(a,p):
    out=[]
    while a:
        a,r=divmod(a,p)
        out.append(r)
    return out

class Field:
    def __init__(self,p,N,primitive_modulus=0):
        self.p=p
        self.N=N
        self.size=p**N
        self.binary=p==2
        factors=list(primes(self.size-1))
        for v in ([primitive_modulus] if primitive_modulus else range(1,self.size)):
            if v%p==0:continue
            self.mod=self.size+v
            self.tail=tuple((j,c) for j,c in enumerate(digits(v,p)) if c)
            # The polynomial basis element X has exact order p^N-1.
            if self.power(p,self.size-1)==1 and all(self.power(p,(self.size-1)//r)!=1 for r in factors):
                break
        else:raise AssertionError("modulus not primitive")
    def add(self,a,b):
        if self.binary:return a^b
        p=self.p; z=0; v=1
        while a or b:
            z+=((a%p+b%p)%p)*v
            v*=p; a//=p; b//=p
        return z
    def neg(self,a):
        if self.binary:return a
        p=self.p; z=0; v=1
        while a:
            z+=(-a%p)*v
            v*=p; a//=p
        return z
    def sub(self,a,b):return self.add(a,self.neg(b))
    def mul(self,a,b):
        if not a or not b:return 0
        if a==1:return b
        if b==1:return a
        if self.binary:
            z=0
            while b:
                if b&1:z^=a
                b>>=1; a<<=1
                if a>=self.size:a^=self.mod
            return z
        p=self.p
        aa=digits(a,p)
        bb=digits(b,p)
        v=[0]*(len(aa)+len(bb)-1)
        for i,c in enumerate(aa):
            if c:
                for j,t in enumerate(bb):v[i+j]+=c*t
        for i in range(len(v)-1,self.N-1,-1):
            c=v[i]%p
            if c:
                for j,t in self.tail:v[i-self.N+j]-=c*t
        z=0
        for a in v[:self.N][::-1]:z=z*p+a%p
        return z
    def power(self,a,d):
        assert d>=0
        z=1
        while d:
            if d&1:z=self.mul(z,a)
            d>>=1
            if d:a=self.mul(a,a)
        return z
    def inv(self,a):
        assert a
        return self.power(a,self.size-2)
    def div(self,a,b):return self.mul(a,self.inv(b))
    def total(self,xs):
        z=0
        for a in xs:z=self.add(z,a)
        return z
    def dot(self,v,w):return self.total(self.mul(a,b) for a,b in zip(v,w))
    def times(self,*args):
        r=1
        for x in args:r=self.mul(r,x)
        return r
    def primitive(self,n):
        assert self.N%n==0
        return self.power(self.p,(self.size-1)//(self.p**n-1))
    def basis(self,n):
        a=self.primitive(n)
        return [self.power(a,i) for i in range(n)]
    def rank_p(self,cols):
        piv={}
        if self.binary:
            for x in cols:
                while x:
                    j=x.bit_length()
                    if j in piv:x^=piv[j]
                    else:
                        piv[j]=x
                        break
        else:
            p=self.p
            for x in cols:
                v=digits(x,p)
                while v:
                    if not v[-1]:v.pop();continue
                    j=len(v)
                    if j in piv:
                        v=[(u-v[-1]*w)%p for u,w in zip(v,piv[j])]
                    else:
                        t=pow(v[-1],-1,p)
                        piv[j]=[u*t%p for u in v]
                        break
        return len(piv)
    def rank(self,M):
        B=[row[:] for row in M]
        n=len(M);t=0
        for j in range(n):
            i=next((i for i in range(t,n) if B[i][j]),None)
            if i is None:continue
            B[i],B[t]=B[t],B[i]
            for i in range(t+1,n):
                B[i]=[self.sub(self.mul(x,B[t][j]),self.mul(a,B[i][j])) for x,a in zip(B[i],B[t])]
            t+=1
        return t
    def polynomial(self,roots):
        v=[1]
        for r in roots:
            v=[self.sub(x,self.mul(y,r)) for x,y in zip([0]+v,v+[0])]
        return v
    def scaled(self,c,v):return [self.mul(c,x) for x in v]
    def added(self,*args):
        n=max(map(len,args))
        return [self.total(v[i] for v in args if i<len(v)) for i in range(n)]

class Certificate:
    def __init__(self,p,e,s,power,modulus=0):
        self.p=p; self.e=e; self.s=s; self.step=power
        self.t=s//3
        self.q=q=p**e
        self.rng=random.Random(((p*101+e)*101+s)*101+power)
        self.F=F=Field(p,6*e*s,modulus)
        self.K=K=F.basis(3*e)
        self.L=L=F.basis(6*e)
        base=F.primitive(2*e)
        self.z=z=F.div(base,F.add(base,F.power(base,q)))
        self.zq=zq=F.power(z,q)
        assert z!=zq and F.add(z,zq)==1
        y=F.primitive(2*e*s)
        self.roots=[[F.power(y,q**((j+2*i)%(2*s))) for i in range(s)] for j in (0,1)]
        assert all(len(set(roots))==s for roots in self.roots)
        F0=F.polynomial(self.roots[0])[0]
        target=F.inv(F.mul(z,F0))
        w_exp=next(i for i in range(q*q-1) if F.power(base,i)==target)
        self.w=w=F.power(F.primitive(6*e),w_exp)
        assert F.power(w,q**4+q**2+1)==target
        self.conj=lambda x:[F.power(x,q**((power*j+h)%6)) for h in (0,3) for j in range(3)]
        self.ktrips=[self.conj(a)[:3] for a in K]
        self.lsext=[self.conj(a) for a in L]
        if s%3==2:self.v=[z,zq,0]
        else:
            h=F.div(z,F.sub(1,F.mul(3%p,z)))
            self.v=F.scaled(F.inv(w),[F.add(1,h),h,h])
        zz=[z,zq]
        self.top=[[F.mul(a,F.sub(b,F.mul(c,F.total(self.v)))) for a,b in zip(self.conj(w)[3*j:3*j+3],self.v)] for j,c in enumerate(zz)]
        assert (self.top[0]==[1,0,0] and all(self.top[1])) if s%3!=2 else (self.top[0][0]==self.top[1][1]==0 and all([*self.top[0][1:],self.top[1][0],self.top[1][2]]))
        self.values={}
        self.coords=[s]
        self.trials=0
        self.polys=self.prepare()
        self.form()

    def prepare(self):
        T=self.t; s=self.s; p=self.F.polynomial
        x,y=self.roots
        if s%3==2:return [(p(v[:T]),p(v[T:2*T+1])) for v in (x,y)]
        if s%3==1:return p(x[:T]),p(y[:T]),p(y[T:2*T]),p(y[2*T:3*T])
        return p(x[::3]),p(y[:T]),p(y[T:2*T-1]),p(y[2*T-1:3*T-1])

    def data(self):
        F=self.F; t=self.t; s=self.s
        d=[[[0]*3 for i in range(s+1)] for h in (0,1)]
        def put(sign,row,col,coeffs):
            for j,v in enumerate(coeffs):
                if v:
                    i=3*j+col-row
                    assert 0<=i<=s and not d[sign][i][row],(i,row,col,j,v)
                    d[sign][i][row]=v
        P=self.polys; a=self.values
        U=[a.get(('U',j),0) for j in range(t)]
        V=[a.get(('V',j),0) for j in range(t)]
        D=[a.get(('D',j),0) for j in range(t)]
        sc=F.scaled; add=F.added
        if s%3==1:
            P,P0,P1,P2=P
            c0,c1,c2=self.top[1]
            A=a['A']
            l=F.div(A,P1[0])
            put(0,0,1,P)
            put(0,1,1,sc(F.div(A,P[0]),P))
            put(1,0,0,[0]+U)
            put(1,0,1,add(sc(c0,P0),D))
            put(1,0,2,sc(F.div(c1,l),D))
            put(1,1,0,[0]+V)
            put(1,1,1,sc(l,P1))
            put(1,1,2,sc(c1,P1))
            put(1,2,0,[0]+sc(c2,P2))
        elif s%3==0:
            P,P0,P1,P2=P
            c0,c1,c2=self.top[1]
            D=F.neg(F.mul(c2,P2[0]))
            G=F.mul(c1,D)
            l=a['lambda']
            U[0]=F.div(F.sub(P[0],F.mul(c0,P0[0])),l)
            put(0,0,0,P)
            put(1,0,0,add(sc(c0,P0),sc(l,U)))
            put(1,0,1,U)
            put(1,0,2,V)
            put(1,1,0,[0]+sc(F.mul(l,c1),P1))
            put(1,1,1,[0]+sc(c1,P1))
            put(1,1,2,P1)
            put(1,2,0,[0,F.mul(l,G)])
            put(1,2,1,[0,G])
            put(1,2,2,add(sc(c2,P2),[D]))
        else:
            for h,(P0,P1) in enumerate(P):
                c=self.top[h][1-h]
                c2=self.top[h][2]
                A,B=a['A'],a['B']
                aa=F.div(A,P0[0])
                b=F.neg(F.div(F.mul(A,B),F.times(c2,P0[0],P1[0])))
                l=F.div(c,b)
                U=sc(b,P0); V=sc(aa,P0)
                Z=(D if h==0 else [0]*t)+[c2]
                W=sc(F.div(b,aa),add([0]+Z,sc(F.neg(c2),P1)))
                assert W[0]==B and W[-1]==0
                put(h,1,1,V); put(h,1,2,U)
                put(h,2,1,[0]+Z); put(h,2,2,W)
                if h:
                    put(h,0,1,sc(l,V)); put(h,0,2,sc(l,U))
                else:
                    put(h,1,0,[0]+sc(l,U)); put(h,2,0,[0]+sc(l,W))
                    self.independence=[1,F.div(b,aa),F.div(c,aa)]
        assert d[0][0]==d[1][0]
        assert [d[0][-1],d[1][-1]]==self.top
        return d
    def evals(self,d,coords):
        out=[]
        for i in coords:
            if i==self.s:out.extend(self.F.dot(self.v,w) for w in self.ktrips)
            elif i==0:out.extend(self.F.dot(d[0][0],w) for w in self.ktrips)
            else:out.extend(self.F.dot(d[0][i]+d[1][i],w) for w in self.lsext)
        return out

    def select(self,keys,indices,filterfun=None):
        for _ in range(400):
            self.trials+=1
            for key in keys:self.values[key]=self.rng.randrange(1,self.F.size)
            d=self.data()
            if filterfun is not None and not filterfun():continue
            image=self.evals(d,self.coords+indices)
            if self.F.rank_p(image)==len(image):
                self.coords+=indices
                return
        raise ValueError((keys,indices,self.p,self.e,self.s))

    def form(self):
        s=self.s;t=self.t;F=self.F
        if s%3==0:
            self.select(['lambda'],[0,1],lambda:F.power(self.values['lambda'],self.q**6)!=self.values['lambda'])
            for j in range(1,t):self.select([('U',j)],[3*j,3*j+1])
            for j in range(t):self.select([('V',j)],[3*j+2])
        elif s%3==1:
            self.select(['A'],[0])
            for j in range(t):self.select([('D',j)],[3*j+1])
            for j in range(t):self.select([('V',j)],[3*j+2])
            for j in range(t):self.select([('U',j)],[3*j+3])
        else:
            self.select(['A','B'],[0,1],lambda:t==0 or F.rank_p(F.mul(a,r) for a in self.independence for r in self.L)==18*self.e)
            for j in range(t):self.select([('D',j)],[3*j+2,3*j+3,3*j+4])
        assert sorted(self.coords)==list(range(s+1))
        d=self.data()
        images=self.evals(d,self.coords)
        assert F.rank_p(images)==len(images)==F.N
        ranks=[]
        for h in [0,1]:
            ranklist=[]
            for y in self.roots[h]:
                M=[[0]*3 for _ in range(3)]
                for i,coeffs in enumerate(d[h]):
                    for row,a in enumerate(coeffs):
                        exponent,col=divmod(i+row,3)
                        M[row][col]=F.add(M[row][col],F.mul(a,F.power(y,exponent)))
                ranklist.append(F.rank(M))
            ranks.append(ranklist)
        tot=sum(map(sum,ranks))
        assert tot==8*t+[1,4,6][s%3]
        print(f"q={self.q} s={s} tau=q^{self.step} modulus={F.mod} trials={self.trials} prime_rank={F.N} split={ranks} total={tot}")

if __name__=='__main__':
    for p,e,s in ((2,1,2),(2,1,3),(2,1,4),(2,1,5),(2,1,6),(2,1,7),(2,1,8),
                  (3,1,2),(3,1,3),(3,1,4),(3,1,5),
                  (2,2,2),(2,2,3),(2,2,4),(2,2,5)):
        first=Certificate(p,e,s,2)
        Certificate(p,e,s,4,first.F.mod-first.F.size)
    print("All split contractions and basis checks passed.")
