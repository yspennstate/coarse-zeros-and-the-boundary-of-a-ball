"""Supporting calculations only. Python 3 with mpmath."""
from fractions import Fraction as F
from math import prod,comb,factorial
from random import Random
from pathlib import Path
import csv
import mpmath as mp

def A(N):
    a=[1]
    for i in range(1,N+1):
        a=[(k+1)*(a[k] if k<len(a) else 0)+(i-k)*(a[k-1] if k>0 else 0)
           for k in range(i)]
    assert sum(a)==factorial(N)
    return a
rows=[]
for n in range(2,51):
    gamma,p=max([(F(p*(n-2*p),n-p),p) for p in range(1,n//3+1)] or [(F(0),0)])
    s=n-2*p
    assert (2*p+s)*s+2*p*(p+s)==(n+gamma)*(p+s)
    N=2*n-1
    K=F(comb(2*n,n),4)*(1+F(A(N)[n-1],factorial(N)))
    avg=F(n)
    ell=F(0)
    if n>=4:
        q=n-2
        alpha=2+F(2*q,q+1)
        beta=F(q*q,q+1)
        tau=2+F(2*(q+1),q*q)
        ell=F(4*q+2,q*q)
        avg=2*n-tau
        assert beta>1 and 2*q<avg and 2*q>=n
        assert avg==alpha+tau*(beta-1) and ell==alpha-ell*(beta-1)
        for logh in (F(2),tau,F(5)):
            power_s2=F(2+q*logh,q+1)
            assert power_s2<=logh
            assert alpha+logh*beta==2+q*power_s2==4+q*logh-power_s2
        assert alpha==2*(q+1)-F(2*q*q,q+1)==2+F(2*q,q+1)
    rows.append([n,p,str(gamma),str(n+gamma),N,str(K),str(avg),str(ell)])
assert rows[0][5]=='5/2' and rows[1][5]=='31/4'
with open(Path(__file__).with_name('Exponents.csv'),'w',newline='') as out:
    w=csv.writer(out)
    w.writerow(['dimension','maximizing p','gain','fixed lower power','fixed upper power',
    'fixed leading upper coefficient on (L/log a)^(2n-1)','average upper power','power of log(2+L) in average'])
    w.writerows(rows)
print('49 dimensions: exponents, Eulerian coefficients and balances OK.')
rng=Random(53)
primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89]
count=0
for p in range(1,6):
  for k in range(5):
    for t in (2,7,19,32,50):
        m=t**(p+k)
        def prime_power(a):
            u=a
            while u<t: u*=a
            return u
        a=[[prime_power(primes[k*i+l]) for l in range(k)] for i in range(p)]
        ai=list(map(prod,a))
        bl=[prod(a[i][l] for i in range(p)) for l in range(k)]
        assert prod(ai)==prod(bl)
        for _ in range(100):
            rem=2*m
            L=[]
            for i in range(p):
                L.append(rng.randint(0,rem))
                rem-=L[-1]
            ds=[]
            for l in range(k):
                d=sum(L[i]*pow((ai[i]//a[i][l])*(bl[l]//a[i][l]),-1,a[i][l])*(bl[l]//a[i][l])
                      for i in range(p))%bl[l]
                ds.append(d)
            for i in range(p):
                v=sum(ds[l]*(ai[i]//a[i][l]) for l in range(k))
                h,res=divmod(L[i]-v,ai[i])
                assert not res
                assert h>=-sum(bl[l]//a[i][l] for l in range(k))
                assert ai[i]*h+v==L[i]
            count+=1
print(count,'CRT monomials reconstructed exactly.')
assert F(51,100)**3<F(35*49,10000)<F(35*51,10000)<F(49,100)**2
print('Exact sign margin inequalities OK.')
# Test the n=3 polynomial with m divisible by 3, using log1p and expm1 to retain tiny norm differences.
m=600
D=m*m
mp.mp.dps=600
sig=mp.mpf('.1715')**m
def normtest(a,b):
    alpha=mp.pi/3+a*mp.pi/(2*m)
    beta=2*mp.pi/3+b*mp.pi/m
    u=mp.exp(1j*alpha)*mp.sin(beta)/(2*mp.sin(beta-alpha))
    assert all(mp.mpf('.49')<=v<=mp.mpf('.51') for v in (abs(u),abs(u-mp.mpf('.5'))))
    v=u**m
    B=(v*v+mp.mpf('.35')**m*(u-mp.mpf('.5'))**m)/4
    delta=mp.expm1(2*mp.re(mp.log1p(mp.exp(-10*m)*u))/m)
    for w in (v/mp.sqrt(2),-v/mp.sqrt(2)):
        Aminus1=D*(w-B)+D*(D-1)//2*w*w
        delta+=mp.expm1(2*mp.re(mp.log1p(Aminus1))/D)
    main=2*mp.im(v)**2-mp.mpf('.35')**m*mp.re((u-mp.mpf('.5'))**m)
    return delta/sig,abs(delta-main)/sig
center=normtest(0,0)
walls=[normtest(*(reversed((s,mp.mpf(i)/8)) if z else (s,mp.mpf(i)/8)))
       for s in (-1,1) for i in range(-8,9) for z in [False,True]]
assert center[0]<-1 and min(x[0] for x in walls)>1
assert max(x[1] for x in walls+[center])<mp.mpf('.001')
print('n=3, m=600, D=360000, 600 decimal digits. Squared norm minus 3 divided by sigma:')
print('center',mp.nstr(center[0],10),'minimum over',len(walls),'edge samples',mp.nstr(min(x[0] for x in walls),10))
print('maximum absolute normalized expansion error',mp.nstr(max(x[1] for x in walls+[center]),10))

# Section 2. Compare the angular grid with the particular drawing in Figure 1.
# These checks use the unrounded angular intersections, before typesetting.
# A finite precision residual in sin(m alpha) is squared but amplified relative to (0.35 |u - 0.5|)^m.
mp.mp.dps=500
def grid(i,j):
    a = mp.pi/3 + i*mp.pi/1800
    b = 2*mp.pi/3 + 2*j*mp.pi/1800
    return mp.exp(1j*a)*mp.sin(b)/(2*mp.sin(b-a))
def polarity(u):
    return 2*mp.im(u**1800)**2-mp.mpf('0.35')**1800*mp.re((u-mp.mpf('0.5'))**1800)
def inside(u):
    return all(mp.mpf('.49')<=z<=mp.mpf('.51') for z in [abs(u),abs(u-.5)])
for i in range(-3,4):
    for j in range(-1,2):
        assert inside(grid(i,j)) and polarity(grid(i,j)) < 0
        for a in [-.5,.5]:
            for b in [-.5,-.25,0,.25,.5]:
                for x,y in [(i+a,j+b),(i+b,j+a)]:
                    assert inside(grid(x,y)) and polarity(grid(x,y)) > 0
assert mp.mpf('0.51')**2 < mp.exp(-1)
print("Figure 1: 21 centers and 420 edge samples (including repeats) have the claimed signs.")
# Degree D=m^2. The two y-coordinates give order D^2 root labels,
# the x-coordinate gives m, and the grid contributes order m^2 centers.
for m in [30,100,300,600,1800,3600]:
    d=m*m
    assert (m*d**2)**2==d**5
    assert (m**3*d**2)**2==d**7
    # Coefficient of v^2 in the truncated binomial expression
    assert -F(d,4)+F(comb(d,2),2)==F(d*(d-2),4)
print("Section 2: counts before and after joining and the quadratic coefficient OK.")
