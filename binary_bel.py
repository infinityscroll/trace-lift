#!/usr/bin/env python3
"""Order-4096 witnesses for rank six on the parameter axis.

Uses the two numerical examples in trace-lift.tex. For each contraction,
check the split formula, the field-basis condition, and the rank of a
12x12 matrix formed directly from the binary tensor in the polynomial basis.
"""
from example4096 import exp,multiply,power,rank,K,L,y,z,spaces

def prod(*args):
    a=1
    for b in args:a=multiply(a,b)
    return a

def inv(a):
    assert a
    return power(a,-1)

def total(terms):
    u=0
    for v in terms:u^=v
    return u

def trace(a,m):return total(power(a,2**i) for i in range(m))

def rref(rows):
    rows=[list(r) for r in rows]
    n=len(rows)
    h=0
    for j in range(n):
        i=next((i for i in range(h,n) if rows[i][j]),None)
        if i is None:continue
        rows[h],rows[i]=rows[i],rows[h]
        rows[h]=[prod(v,inv(rows[h][j])) for v in rows[h]]
        for i,row in enumerate(rows):
            if i!=h:rows[i]=[x^prod(row[j],a) for x,a in zip(row,rows[h])]
        h+=1
    return h,rows

def image(coeffs,x):
    return total(prod(a,power(x,q)) for a,q in zip(coeffs,(1,4,16,8,32,128)))

def witness(index,A,B):
    w=exp[65] if index==1 else 1
    r=power(y,index)
    t=power(r,8)
    z2=power(z,2)
    # Top supports {1,2} and {0,2} arise from (z,z^2,0).
    c=prod(power(w,4),z^z2)
    d=prod(power(w,16),z)
    e=prod(power(w,8),z^z2)
    f=prod(power(w,128),z2)
    b1=prod(A,B,inv(prod(d,r)))
    b2=prod(c,d,r,inv(A))
    p0=prod(e,f,t,inv(B))
    p1=prod(A,B,inv(prod(f,t)))
    coeffs=((0,A,B),(0,b1,b2,p0,p1,0),(z,z2,0))
    vals=[image(C,x) for basis,C in zip((K,L,K),coeffs) for x in basis]
    if rank(vals)!=12:return None
    plus=[[0,0,0],[prod(c,r),A,b1],[prod(b2,r),prod(d,r),B]]
    minus=[[0,p0,e],[0,A,p1],[0,prod(f,t),B]]
    assert rref(plus)[0]==rref(minus)[0]==1
    # Convert evaluation of trace functionals to coefficients in primal bases.
    coeff=[]
    for basis,C in zip((K,L,K),coeffs):
        n=len(basis)
        M=[[trace(prod(u,v),n) for v in basis]+[image(C,u)] for u in basis]
        assert all(a in (0,1) for row in M for a in row[:-1])
        rnk,S=rref(M)
        assert rnk==n
        coeff.extend(row[-1] for row in S)
    assert rank(coeff)==12
    return coeff

def check_tensor(index,coeff):
    # Columns are evaluations for x=1,T,...,T^11, output in binary basis.
    matrices=[[prod(a,power(1<<i,256**j)) for i in range(12)]
              for j,row in enumerate(spaces(index)) for a in row]
    C=[[total(b for b,M in zip(coeff,matrices) if M[i]>>k&1)
        for k in range(12)] for i in range(12)]
    assert rref(C)[0]==6 and rank(coeff)==12
    assert rref(matrices)[0]==3
    adj=[[power(prod(v,1<<i),256**((3-j)%3)) for i in range(12)]
         for j,row in enumerate(spaces(index)) for v in row]
    assert rref(adj)[0]==3

def main():
    for j in (1,2):
        for i in range(1,4095):
            A,B=1,exp[i]
            coeffs=witness(j,A,B)
            if coeffs is None:continue
            check_tensor(j,coeffs)
            print(f"example {j}, A=1, B=gamma^{i}, basis={coeffs}")
            print("  direct tensor ranks 3, 3, 6")
            break
        else:raise AssertionError("witness missing")
if __name__=='__main__':main()
