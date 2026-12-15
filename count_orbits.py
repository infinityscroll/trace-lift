#!/usr/bin/env python3
"""Exact parameter count by Burnside's lemma and integer arithmetic."""
from math import gcd, isqrt
from argparse import ArgumentParser

def mu(n):
    out=1
    d=2
    while d*d<=n:
        if n%d==0:
            n//=d
            if n%d==0:return 0
            out=-out
        d+=1
    return -out if n>1 else out

def count(p,e,s):
    if p<2 or e<1 or s<2 or any(p%d==0 for d in range(2,isqrt(p)+1)):
        raise ValueError('p must be prime, e>=1 and s>=2')
    q=p**e; Q=q*q; D=q+1
    A=(Q**s-1)//(Q-1)
    eps=q%2
    g=Q-q+1
    order=6*e if s%3==0 else 2*e
    total=0
    for i in range(order):
        x=p**i-1; V=gcd(D,x); J=gcd(x,g)
        for h in range(s):
            a=p**i*Q**h-1
            for d in range(1,s+1):
                if s%d:continue
                R=gcd(a,(Q**d-1)//(Q-1))
                if s%3:
                    val=R*(V-1-eps)
                else:
                    C=g*(s//3)
                    beta,rem=divmod(C*a-A*x,R*D)
                    assert rem==0
                    val=R*(V*gcd(beta,J,x//V)-(1+eps)*gcd(beta,J))
                assert val>=0
                total+=mu(s//d)*val
    n,rem=divmod(total,order*s)
    assert rem==0 and n>0
    return n

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('parameters',nargs='*',type=int,metavar='integer',help='Three integers p e s, or omit all to run checks and print a table.')
    a=ap.parse_args().parameters
    if a:
        if len(a)!=3:ap.error('Specify p e s.')
        print(count(*a))
    else:
        checks={(2,1,2):2,(2,1,3):12,(2,1,6):374,(3,1,2):5,(3,1,3):90,(2,2,3):460}
        for case,expected in checks.items():
            assert count(*case)==expected, (case,count(*case),expected)
        print(' q | Knuth orbits in increasing order s=2,...,10')
        for p,e in [(2,1),(3,1),(2,2),(5,1),(7,1),(2,3),(3,2),(11,1)]:
            print(f'{p**e:2}', '|',*(count(p,e,s) for s in range(2,11)))
