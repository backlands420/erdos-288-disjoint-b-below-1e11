// Erdos #288, program A (streaming version, no big table). Same mathematics as e288a.cpp:
//   A_i = sum_{j<=i} floor(T/j), T=2^120, so T*(H_b-H_x) lies in [A_b-A_x, A_b-A_x+(b-x)).
//   Candidate (b,x,m): T*delta = mT - T(H_b-H_x) in (num-b, num], num = mT-(A_b-A_x),
//   kept when num-b < T*Hb/Cb (conservative long double threshold).
//   Step B: k-iteration on the largest prime p0 of (b/2,b]; all y_p = p(k_p p-1),
//   p in (b/2,b], must fit in a window of length Hb (interval length h <= Hb).
#include <bits/stdc++.h>
#include <primesieve.hpp>
using namespace std;
typedef unsigned __int128 u128; typedef __int128 i128; typedef long double ld; typedef unsigned long long u64;
static const int SH=120; static const u128 T=((u128)1)<<SH;
static inline u128 Tdiv(u64 j){ u64 hi=(1ull<<56)/j, r=(1ull<<56)%j, lo, rem;
  asm("divq %4":"=a"(lo),"=d"(rem):"a"(0ull),"d"(r),"r"(j)); return ((u128)hi<<64)|lo; }
static string s128(u128 v){ if(!v) return "0"; string s; while(v){ s+=char('0'+int(v%10)); v/=10;} reverse(s.begin(),s.end()); return s; }
static const int CKS=20; vector<u128> CK;  // CK[i] = A_{i<<CKS}
static u128 Aat(u64 n){ u64 i=n>>CKS; u128 a=CK[i]; for(u64 j=(i<<CKS)+1;j<=n;j++) a+=Tdiv(j); return a; }
struct Cand{ u64 b,x; int m; u128 num; };
// prime counting via a block table (v2: replaces one count_primes over (b0/2,b0] per chunk,
// which made the 10^11 run ~40 CPU-hours): PCt[i] = #primes <= i*GB
static const u64 GB=1ull<<24; static vector<u64> PCt;
static u64 pi_le(u64 n){ u64 i=n/GB; u64 c=PCt[i]; if(n>i*GB) c+=primesieve::count_primes(i*GB+1,n); return c; }
int main(int argc,char**argv){
  u64 B=strtoull(argv[1],0,10); const char* out=argc>2?argv[2]:"candS.txt"; u64 CH=argc>3?strtoull(argv[3],0,10):(1ull<<24);
  u64 nck=(B>>CKS)+2; CK.assign(nck,0);
  vector<u128> part(nck,0);
  #pragma omp parallel for schedule(dynamic,16)
  for(u64 i=1;i<nck;i++){ u128 s=0; for(u64 j=((i-1)<<CKS)+1;j<=(i<<CKS);j++) s+=Tdiv(j); part[i]=s; }
  for(u64 i=1;i<nck;i++) CK[i]=CK[i-1]+part[i];
  { u64 nb=B/GB+2; vector<u64> bc(nb,0);
    #pragma omp parallel for schedule(dynamic,8)
    for(u64 i=1;i<nb;i++) bc[i]=primesieve::count_primes((i-1)*GB+1,i*GB);
    PCt.assign(nb,0); for(u64 i=1;i<nb;i++) PCt[i]=PCt[i-1]+bc[i]; }
  primesieve::set_num_threads(1);
  u128 AB=Aat(B); int mmax=(int)(AB>>SH)+1;
  fprintf(stderr,"checkpoints ready, mmax=%d\n",mmax);
  vector<Cand> cands; u64 nchunks=(B-30+CH-1)/CH;
  #pragma omp parallel for schedule(dynamic,1)
  for(u64 c=0;c<nchunks;c++){
    u64 b0=30+c*CH, b1=min(B,b0+CH);
    u128 Ab=Aat(b0-1);
    u64 Nb=pi_le(b0-1)-pi_le((b0-1)/2);   // primes in (floor((b0-1)/2), b0-1]
    vector<u64> x(mmax+2,0); vector<u128> Ax(mmax+2,0);
    for(int m=1;m<=mmax;m++){ i128 L=(i128)Ab-(i128)((u128)m*T);
      // smallest x with A_x > L
      if(L<0){ x[m]=0; Ax[m]=0; continue; }
      u64 lo=0,hi=(b0-1)>>CKS; while(lo<hi){ u64 md=(lo+hi+1)/2; if((i128)CK[md]<=L) lo=md; else hi=md-1; }
      u64 xx=lo<<CKS; u128 a=CK[lo]; while((i128)a<=L){ xx++; a+=Tdiv(xx);} x[m]=xx; Ax[m]=a; }
    primesieve::iterator itb(b0), ith((b0-1)/2+1);
    /* iterators are inclusive: first prime >= start */ u64 nb=itb.next_prime(), nh=ith.next_prime();
    vector<Cand> loc;
    for(u64 b=b0;b<b1;b++){
      Ab+=Tdiv(b);
      if(b==nb){ Nb++; nb=itb.next_prime(); }
      if(b/2==nh){ Nb--; nh=ith.next_prime(); }   // floor(b/2) grew onto a prime
      u64 Hb=(b-1)/2; u128 half=b/2+1; u128 Cb=(u128)Nb*half*half;
      Cb = Cb>(u128)(b+Hb-1)? Cb-(u128)(b+Hb-1):0; if(Cb<(u128)(b+1)) Cb=b+1;
      ld thr=(ld)T*(ld)Hb/(ld)Cb*(1+1e-12L)+(ld)Hb+(ld)b+4;
      for(int m=1;m<=mmax;m++){
        i128 L=(i128)Ab-(i128)((u128)m*T);
        if((ld)(-L) > thr) break;            // even x=0 leaves T*delta > thr; larger m worse
        while(x[m]<b && (i128)Ax[m]<=L){ x[m]++; Ax[m]+=Tdiv(x[m]); }
        u64 xx=x[m]; u128 a=Ax[m];
        while(xx<b && (ld)((i128)a-L) < thr){
          u128 num=(u128)m*T-(Ab-a); loc.push_back({b,xx,m,num});
          xx++; a+=Tdiv(xx);
        }
      }
    }
    #pragma omp critical
    { cands.insert(cands.end(),loc.begin(),loc.end()); }
  }
  sort(cands.begin(),cands.end(),[](const Cand&p,const Cand&q){ return p.b<q.b||(p.b==q.b&&(p.x<q.x||(p.x==q.x&&p.m<q.m))); });
  if(getenv("E288_FAKE")){ // self-test only: inject a fake candidate "b x m num_decimal"
    unsigned long long fb,fx; int fm; char buf[100]; sscanf(getenv("E288_FAKE"),"%llu %llu %d %99s",&fb,&fx,&fm,buf);
    u128 v=0; for(char*p=buf;*p;p++) v=v*10+(*p-'0'); cands.push_back({fb,fx,fm,v}); }
  fprintf(stderr,"step A done: %zu raw candidates\n",cands.size());
  FILE* fo=fopen(out,"w");
  u64 strict=0,lemma=0,amb=0,surv=0,heavy=0; ld maxK=0; u128 totK=0;
  struct Job{ size_t ci; u128 k0,k1; };
  vector<Job> jobs; struct Info{ vector<u64> P; u64 Hb; };
  vector<Info> info(cands.size());
  for(size_t ci=0;ci<cands.size();ci++){
    auto&C=cands[ci]; u64 b=C.b,xx=C.x; int m=C.m; u128 num=C.num; u64 Hb=(b-1)/2;
    u64 Nb=pi_le(b)-pi_le(b/2); u128 half=b/2+1; u128 Cb=(u128)Nb*half*half;
    Cb = Cb>(u128)(b+Hb-1)? Cb-(u128)(b+Hb-1):0; if(Cb<(u128)(b+1)) Cb=b+1;
    if(num<=(u128)b){ amb++; fprintf(fo,"AMBIG b=%llu x=%llu m=%d\n",b,xx,m); continue; }
    u128 q=(num-(u128)b)/Hb; if(q >= T/Cb + 1) continue;   // not kept: (num-b)/Hb >= T/Cb
    strict++;
    if(2*xx>=b){ lemma++; continue; }
    ld dlo=(ld)(num-(u128)b)/(ld)T;
    vector<u64> P; { primesieve::iterator jt(b); /* inclusive: largest prime <= b first */ u64 p; while((p=jt.prev_prime())*2>b){ P.push_back(p); if(P.size()>=64) break; } }
    u64 p0=P[0]; u128 p0s=(u128)p0*p0;
    ld kmaxl=((ld)Hb/dlo+(ld)Hb+(ld)p0)/(ld)p0s+2; if(kmaxl>maxK) maxK=kmaxl;
    if(kmaxl>1e14L){ heavy++; fprintf(fo,"HEAVY b=%llu x=%llu m=%d kmax=%Lg\n",b,xx,m,kmaxl); continue; }
    u128 kmax=(u128)kmaxl, kmin=(Cb+(u128)p0)/p0s; if(kmin<1) kmin=1; totK+=kmax-kmin+1;
    info[ci]={P,Hb};
    fprintf(fo,"CAND b=%llu x=%llu m=%d Tdelta_hi=%s kmin=%s kmax=%s\n",b,xx,m,s128(num).c_str(),s128(kmin).c_str(),s128(kmax).c_str());
    for(u128 k=kmin;k<=kmax;k+=(u128)50000000){ u128 e=k+(u128)50000000-1; if(e>kmax) e=kmax; jobs.push_back({ci,k,e}); }
  }
  fflush(fo);
  #pragma omp parallel for schedule(dynamic,1) reduction(+:surv)
  for(size_t ji=0;ji<jobs.size();ji++){
    auto&J=jobs[ji]; auto&I=info[J.ci]; const vector<u64>&P=I.P; u64 Hb=I.Hb; u128 p0=P[0], p0s=p0*p0;
    u128 p1=P.size()>1?P[1]:0, p1s=p1*p1; ld ip1s=p1? 1.0L/(ld)p1s : 0;
    for(u128 k=J.k0;k<=J.k1;k++){
      u128 y0=k*p0s-p0;
      if(p1){ // fast test with the second prime: nearest j*p1^2-p1 to y0
        u128 j=(u128)(((ld)y0+(ld)p1)*ip1s+0.5L); bool hit=false;
        for(int dj=-1;dj<=1&&!hit;dj++){ u128 jj=j+(i128)dj; if(jj<1) continue; u128 y=jj*p1s-p1;
          u128 dif= y>y0? y-y0 : y0-y; if(dif<=(u128)(Hb-1)) hit=true; }
        if(!hit) continue;
      }
      u128 lo=y0, hi=y0; bool ok=true; size_t used=1;
      for(size_t i=1;i<P.size();i++,used++){
        u128 p=P[i], ps=p*p; u128 wl=hi>(u128)(Hb-1)?hi-(u128)(Hb-1):0, wr=lo+(u128)(Hb-1);
        u128 j=(wl+p+ps-1)/ps; if(j==0) j=1; u128 y=j*ps-p; if(y<wl){ j++; y=j*ps-p; }
        if(y>wr){ ok=false; break; } if(y<lo) lo=y; if(y>hi) hi=y;
      }
      if(ok){ surv++; auto&C=cands[J.ci];
        #pragma omp critical
        fprintf(fo,"SURV b=%llu x=%llu m=%d aligned_primes=%zu lo=%s hi=%s\n",C.b,C.x,C.m,used,s128(lo).c_str(),s128(hi).c_str()); }
    }
  }
  fprintf(fo,"SUMMARY B=%llu raw=%zu strict=%llu rejected_by_x_lemma=%llu ambiguous=%llu heavy=%llu survivors=%llu max_kmax=%Lg total_k=%s\n",B,cands.size(),strict,lemma,amb,heavy,surv,maxK,s128(totK).c_str());
  fclose(fo);
  printf("B=%llu raw=%zu strict=%llu lemma=%llu ambiguous=%llu heavy=%llu survivors=%llu max_kmax=%Lg total_k=%s\n",B,cands.size(),strict,lemma,amb,heavy,surv,maxK,s128(totK).c_str());
}
