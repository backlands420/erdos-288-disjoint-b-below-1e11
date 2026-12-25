"""Exact checks for Erdos #288 (disjoint intervals [x+1,b], [c,d], c>b, sum integral).
Part 1: b < 30, ALL d: every right-interval element divides M_b = lcm(1..b) (Lemma 1 of the
        README, valid for every b), and h < b.  Enumerate runs of consecutive divisors of
        lcm(1..29) and check every pair exactly.
Part 2: 30 <= b <= BMAX: exact list of (b,x,m) with 0 < m-(H_b-H_x) <= Hb/Cb, compared with
        the CAND lines of a program-A or program-B output file."""
import sys, math
from fractions import Fraction as F
from sympy import primepi, divisors
def part1():
    M=math.lcm(*range(1,30)); D=divisors(M); Ds=set(D)
    runs=[]; i=0
    while i<len(D):
        j=i
        while j+1<len(D) and D[j+1]==D[j]+1: j+=1
        runs.append((D[i],D[j])); i=j+1
    H=[F(0)]
    for n in range(1,30): H.append(H[-1]+1/F(n))
    sols=[]; checked=0
    for b in range(1,30):
        Mb=math.lcm(*range(1,b+1))
        for (r0,r1) in runs:
            for c in range(max(r0,b+1),r1+1):
                if Mb%c: continue
                s=F(0)
                for d in range(c,min(r1,c+b-2)+1):   # h=d-c+1 <= b-1
                    if Mb%d: break
                    s+=F(1,d)
                    for x in range(b):
                        t=H[b]-H[x]+s; checked+=1
                        if t.denominator==1: sols.append((x,b,c,d,int(t)))
    print("part1 (b<30): runs of consecutive divisors of lcm(1..29):",len(runs),"pairs checked:",checked)
    print("part1 solutions (x,b,c,d,m):",sols)
    return sols
def part2(BMAX,fn):
    H=[F(0)]
    for n in range(1,BMAX+1): H.append(H[-1]+1/F(n))
    exact=set()
    for b in range(30,BMAX+1):
        Nb=int(primepi(b)-primepi(b//2)); Hb=(b-1)//2
        Cb=max(b+1,Nb*(b//2+1)**2-b-Hb+1); thr=F(Hb,Cb); hb=float(H[b])
        for x in range(b):
            s=hb-float(H[x]); m=math.ceil(s)
            if m-s>float(thr)*1.01+1e-12: continue
            S=H[b]-H[x]
            for mm in (m-1,m,m+1):
                dl=mm-S
                if 0<dl<=thr: exact.add((b,x,mm))
    got=set()
    for line in open(fn):
        if line.startswith("CAND"):
            kv=dict(t.split("=") for t in line.split()[1:4]); b=int(kv["b"])
            if b<=BMAX: got.add((b,int(kv["x"]),int(kv["m"])))
    print(f"part2 (30<=b<={BMAX}): exact candidates {len(exact)}, file {fn}: {len(got)}, identical: {exact==got}")
    if exact!=got: print("only exact:",sorted(exact-got)[:20]," only file:",sorted(got-exact)[:20])
if __name__=="__main__":
    part1()
    part2(int(sys.argv[1]),sys.argv[2])
    if len(sys.argv)>3: part2(int(sys.argv[1]),sys.argv[3])
