// Erdos #288, program B (independent of A): 192-bit CEIL fixed point with scale 2^160,
// own segmented sieve, Step B anchored at the SMALLEST prime of (b/2,b].
// Abar_i = sum_{j<=i} ceil(2^160/j), so T*H_i <= Abar_i < T*H_i + i.
// For S = H_b - H_x, D = Abar_b - Abar_x:  D - b < T*S < D + x.
// delta = m - S, need 0 < delta <= Hb/Cb.  Keep (b,x,m) iff  mT-D+b > 0  and  mT-D-x < T*Hb/Cb.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef long double ld;
struct W{ u64 h; u128 l; };  // value = h*2^128 + l
static inline void addw(W&a,const W&b){ u128 s=a.l+b.l; a.h+=b.h+(s<a.l); a.l=s; }
static inline bool lt(const W&a,const W&b){ return a.h<b.h||(a.h==b.h&&a.l<b.l); }
static inline W subw(const W&a,const W&b){ W r; r.l=a.l-b.l; r.h=a.h-b.h-(a.l<b.l); return r; }
static inline ld told(const W&a){ return ldexpl((ld)a.h,128)+(ld)a.l; }
static inline u64 div128(u64 hi,u64 lo,u64 d,u64&rem){ u64 q; asm("divq %4":"=a"(q),"=d"(rem):"a"(lo),"d"(hi),"r"(d)); return q; }
// ceil(2^160/j): limbs of 2^160 = [2^32][0][0] (each 64 bits)
static inline W cdiv(u64 j){ u64 r; u64 q2=div128(0,1ull<<32,j,r); u64 q1=div128(r,0,j,r); u64 q0=div128(r,0,j,r);
  W w; w.h=0; w.l=((u128)q2<<64)|q1; w.l=(w.l<<64)>>64; // keep
  // assemble 192-bit: q2*2^128 + q1*2^64 + q0
  w.h=q2; w.l=((u128)q1<<64)|q0; if(r){ W one{0,1}; addw(w,one);} return w; }
static W mulT(int m){ W w; w.h=(u64)m<<32; w.l=0; return w; } // m*2^160
static const int CKS=20; vector<W> CK;
static W Abar(u64 n){ u64 i=n>>CKS; W a=CK[i]; for(u64 j=(i<<CKS)+1;j<=n;j++) addw(a,cdiv(j)); return a; }
// simple segmented sieve: primality flags for [lo,hi)
static vector<u64> small_primes;
static void sieve_seg(u64 lo,u64 hi,vector<uint8_t>&f){ f.assign(hi-lo,1);
  for(u64 p:small_primes){ if(p*p>=hi) break; u64 s=max(p*p,(lo+p-1)/p*p); for(u64 k=s;k<hi;k+=p) f[k-lo]=0; }
  for(u64 k=lo;k<min(hi,(u64)2);k++) f[k-lo]=0; }
static bool isprime_td(u64 n){ if(n<2) return false; for(u64 p:small_primes){ if(p*p>n) return true; if(n%p==0) return n==p; } return true; }
static u64 count_primes_range(u64 lo,u64 hi){ // primes in [lo,hi]
  u64 c=0; const u64 S=1ull<<24; vector<uint8_t> f; for(u64 a=lo;a<=hi;a+=S){ u64 e=min(hi+1,a+S); sieve_seg(a,e,f); for(auto v:f) c+=v; } return c; }
struct Cand{ u64 b,x; int m; ld dlo,dhi; };
static const u64 G=1ull<<22; static vector<u64> PC; // PC[i] = #primes < i*G
static u64 pi_upto(u64 n){ u64 i=n/G; u64 c=PC[i]; vector<uint8_t> f; if(n+1>i*G){ sieve_seg(i*G,n+1,f); for(auto v:f) c+=v; } return c; }
static string s128(u128 v){ if(!v) return "0"; string s; while(v){ s+=char('0'+int(v%10)); v/=10;} reverse(s.begin(),s.end()); return s; }
int main(int argc,char**argv){
  u64 B=strtoull(argv[1],0,10); const char* out=argv[2]; u64 CH=argc>3?strtoull(argv[3],0,10):(1ull<<24);
  { u64 L=(u64)sqrtl((ld)B)+10; vector<uint8_t> f(L+1,1); for(u64 i=2;i<=L;i++) if(f[i]){ small_primes.push_back(i); for(u64 j=i*i;j<=L;j+=i) f[j]=0; } }
  u64 nck=(B>>CKS)+2; CK.assign(nck,W{0,0}); vector<W> part(nck,W{0,0});
  #pragma omp parallel for schedule(dynamic,16)
  for(u64 i=1;i<nck;i++){ W s{0,0}; for(u64 j=((i-1)<<CKS)+1;j<=(i<<CKS);j++) addw(s,cdiv(j)); part[i]=s; }
  for(u64 i=1;i<nck;i++){ CK[i]=CK[i-1]; addw(CK[i],part[i]); }
  { u64 nb=B/G+2; vector<u64> bc(nb,0);
    #pragma omp parallel for schedule(dynamic,4)
    for(u64 i=0;i<nb-1;i++){ vector<uint8_t> f; sieve_seg(i*G,(i+1)*G,f); u64 c=0; for(auto v:f) c+=v; bc[i]=c; }
    PC.assign(nb,0); for(u64 i=1;i<nb;i++) PC[i]=PC[i-1]+bc[i-1]; }
  W AB=Abar(B); int mmax=(int)(AB.h>>32)+1;
  fprintf(stderr,"B: checkpoints ready, mmax=%d\n",mmax);
  vector<Cand> cands; u64 amb=0; u64 nchunks=(B-30+CH-1)/CH;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:amb)
  for(u64 c=0;c<nchunks;c++){
    u64 b0=30+c*CH, b1=min(B,b0+CH);
    // flags for b in [b0,b1) and for floor(b/2) in [b0/2, b1/2+1)
    vector<uint8_t> fb,fh; sieve_seg(b0,b1,fb); u64 h0=b0/2, h1=(b1-1)/2+1; sieve_seg(h0,h1,fh);
    u64 Nb=pi_upto(b0)-pi_upto(b0/2); // primes in (floor(b0/2), b0] -> N_{b0}; we will set before loop for b0
    W Ab=Abar(b0);
    vector<u64> x(mmax+2,0); vector<W> Ax(mmax+2,W{0,0});
    for(int m=1;m<=mmax;m++){ // x pointer = smallest x with Abar_x > Abar_b - m*T - b  (i.e. mT - D + b > 0)
      W mt=mulT(m); W tgt; // tgt = Ab - mt - b0 (may be negative)
      if(lt(Ab,mt)){ x[m]=0; Ax[m]=W{0,0}; continue; }
      tgt=subw(Ab,mt); W bb{0,b0}; if(lt(tgt,bb)){ x[m]=0; Ax[m]=W{0,0}; continue; } tgt=subw(tgt,bb);
      u64 lo=0,hi=(b0>>CKS); while(lo<hi){ u64 md=(lo+hi+1)/2; if(!lt(tgt,CK[md])) lo=md; else hi=md-1; }
      u64 xx=lo<<CKS; W a=CK[lo]; while(!lt(tgt,a)){ xx++; addw(a,cdiv(xx)); } x[m]=xx; Ax[m]=a; }
    vector<Cand> loc;
    for(u64 b=b0;b<b1;b++){
      if(b>b0){ addw(Ab,cdiv(b)); if(fb[b-b0]) Nb++; if(b%2==0 && fh[b/2-h0]) Nb--; }
      u64 Hb=(b-1)/2; u128 half=b/2+1; u128 Cb=(u128)Nb*half*half; u128 sub=(u128)(b+Hb-1);
      Cb=Cb>sub?Cb-sub:0; if(Cb<(u128)(b+1)) Cb=b+1;
      ld Tthr=ldexpl((ld)Hb/(ld)Cb,160)*(1+1e-15L);   // >= T*Hb/Cb
      // integer copy of the threshold, rounded up: thrW >= Tthr
      W thrW; { ld hpart=floorl(ldexpl(Tthr,-128)); thrW.h=(u64)hpart; ld rest=Tthr-ldexpl(hpart,128); if(rest<0) rest=0; thrW.l=(u128)rest+2; }
      for(int m=1;m<=mmax;m++){
        W mt=mulT(m); W bb{0,b};
        // smallest x with Abar_x > Abar_b - mT - b
        W t; bool neg;
        { if(lt(Ab,mt)) neg=true; else { t=subw(Ab,mt); if(lt(t,bb)) neg=true; else { t=subw(t,bb); neg=false; } } }
        if(!neg){ while(x[m]<b && !lt(t,Ax[m])){ x[m]++; addw(Ax[m],cdiv(x[m])); } }
        // examine xx from pointer: lower bound of T*delta is mT - D - x = mT - Ab + Abar_x - x
        u64 xx=x[m]; W a=Ax[m]; bool any=false;
        // if even x=pointer gives mT - D - x >= Tthr, stop (larger x increases mT-D-x)
        while(xx<b){
          W sum=mt; addw(sum,a); // mT + Abar_x
          W ab_x=Ab; addw(ab_x,W{0,xx}); // Ab + xx
          if(!lt(sum,ab_x)){ W dd=subw(sum,ab_x); if(!lt(dd,thrW)) break; }   // integer test: vlo >= thrW >= Tthr
          ld vlo, vhi; // T*delta in (vlo, vhi)
          if(lt(sum,ab_x)) vlo=-told(subw(ab_x,sum)); else vlo=told(subw(sum,ab_x));
          W s2=sum; addw(s2,bb); if(lt(s2,Ab)) vhi=-told(subw(Ab,s2)); else vhi=told(subw(s2,Ab));
          if(vlo>=Tthr) break;
          if(vhi>0){ any=true; if(vlo<=0){ amb++; } else loc.push_back({b,xx,m,ldexpl(vlo,-160),ldexpl(vhi,-160)}); }
          xx++; addw(a,cdiv(xx));
        }
        // stop m loop when H_b < m - 1 (no x can work for larger m)
        if(Ab.h < ((u64)m<<32) && ((u64)m<<32)-Ab.h > (1ull<<32)) break;
      }
    }
    #pragma omp critical
    cands.insert(cands.end(),loc.begin(),loc.end());
  }
  sort(cands.begin(),cands.end(),[](const Cand&p,const Cand&q){ return p.b<q.b||(p.b==q.b&&(p.x<q.x||(p.x==q.x&&p.m<q.m))); });
  if(getenv("E288_FAKE")){ // self-test only: "b x m delta"
    unsigned long long fb,fx; int fm; long double d; sscanf(getenv("E288_FAKE"),"%llu %llu %d %Lf",&fb,&fx,&fm,&d); cands.push_back({fb,fx,fm,d*(1-1e-15L),d}); }
  FILE* fo=fopen(out,"w"); u64 lemma=0,surv=0; u128 totK=0;
  for(auto&C:cands){
    u64 b=C.b; u64 Hb=(b-1)/2;
    fprintf(fo,"CAND b=%llu x=%llu m=%d delta_lo=%.6Le\n",b,C.x,C.m,C.dlo);
    if(2*C.x>=b){ lemma++; continue; }
    u64 q=b/2+1; while(!isprime_td(q)) q++;            // smallest prime in (b/2,b]
    vector<u64> Q; for(u64 p=b;2*p>b && Q.size()<64;p--) if(isprime_td(p)) Q.push_back(p);  // largest primes, descending
    u128 qs=(u128)q*q; u64 Nb=pi_upto(b)-pi_upto(b/2); u128 half=b/2+1; u128 Cb=(u128)Nb*half*half; u128 sub=(u128)(b+Hb-1);
    Cb=Cb>sub?Cb-sub:0; if(Cb<(u128)(b+1)) Cb=b+1;
    // y_q in [c,d]: c >= Cb ; d <= c + Hb - 1 and c <= Hb/delta  =>  y_q <= Hb/dlo + Hb
    ld ymax=(ld)Hb/C.dlo+(ld)Hb; u128 kmin=(Cb+q)/qs; if(kmin<1) kmin=1; u128 kmax=(u128)((ymax+q)/(ld)qs)+2;
    totK+=kmax-kmin+1;
    u64 pL=Q[0]; u128 pLs=(u128)pL*pL;
    u64 s=0;
    #pragma omp parallel for reduction(+:s) schedule(static)
    for(long long kk=0;kk<(long long)(kmax-kmin+1);kk++){
      u128 k=kmin+(u128)kk; u128 y=k*qs-q;
      // largest prime pL: j*pL^2 - pL within Hb-1 of y
      u128 j=(y+pL)/pLs; bool ok=false;
      for(int dj=0;dj<=1;dj++){ u128 jj=j+dj; if(jj<1) continue; u128 z=jj*pLs-pL; u128 df=z>y?z-y:y-z; if(df<=(u128)(Hb-1)) ok=true; }
      if(!ok) continue;
      u128 lo=y,hi=y; bool all=true;
      for(u64 p:Q){ u128 ps=(u128)p*p; u128 wl=hi>(u128)(Hb-1)?hi-(Hb-1):0, wr=lo+(Hb-1);
        u128 jj=(wl+p+ps-1)/ps; if(!jj) jj=1; u128 z=jj*ps-p; if(z<wl){ jj++; z=jj*ps-p; }
        if(z>wr){ all=false; break; } lo=min(lo,z); hi=max(hi,z); }
      if(all){ s++;
        #pragma omp critical
        fprintf(fo,"SURV b=%llu x=%llu m=%d k_q=%s\n",b,C.x,C.m,s128(k).c_str()); }
    }
    surv+=s;
  }
  fprintf(fo,"SUMMARY B=%llu candidates=%zu ambiguous=%llu rejected_by_x_lemma=%llu survivors=%llu total_k=%s\n",B,cands.size(),amb,lemma,surv,s128(totK).c_str());
  fclose(fo); printf("B=%llu candidates=%zu ambiguous=%llu lemma=%llu survivors=%llu total_k=%s\n",B,cands.size(),amb,lemma,surv,s128(totK).c_str());
}
