// Erdos #288, program A. For 30 <= b < B: every integral pair of disjoint intervals
// [x+1,b], [c,d] (c > b, d unbounded) must satisfy, by the lemmas in README:
//   delta := m - (H_b - H_x) in (0, Hb/Cb],  Hb = floor((b-1)/2),
//   Cb = max(b+1, N_b*(floor(b/2)+1)^2 - b - Hb + 1), N_b = #primes in (b/2,b],
//   x < b/2, and for every prime p in (b/2,b] the right interval contains y_p = p(k_p p - 1),
//   and its length h <= Hb.
// Step A: fixed point A_i = sum_{j<=i} floor(T/j), T = 2^120, two-pointer per m.
// Step B: for each candidate, iterate k for the largest prime p0 and demand alignment of
//   the y_p of all primes of (b/2,b] inside a window of length Hb.
#include <bits/stdc++.h>
using namespace std;
typedef unsigned __int128 u128; typedef __int128 i128; typedef long double ld;
static const int SH=120;
static string s128(u128 v){ if(!v) return "0"; string s; while(v){ s+=char('0'+int(v%10)); v/=10;} reverse(s.begin(),s.end()); return s; }
int main(int argc,char**argv){
  long long B=atoll(argv[1]); const char* out=argc>2?argv[2]:"candA.txt";
  const u128 T=((u128)1)<<SH;
  vector<uint8_t> isp(B+1,1); isp[0]=isp[1]=0;
  for(long long i=2;i*i<=B;i++) if(isp[i]) for(long long j=i*i;j<=B;j+=i) isp[j]=0;
  vector<u128> A(B+1); A[0]=0;
  for(long long j=1;j<=B;j++) A[j]=A[j-1]+T/(u128)j;
  int mmax=(int)(A[B]>>SH)+1;
  fprintf(stderr,"tables ready, mmax=%d\n",mmax);
  FILE* fo=fopen(out,"w");
  long long totCand=0,totLemma=0,totSurv=0; ld maxK=0; long long ambiguous=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:totCand,totLemma,totSurv,ambiguous)
  for(int m=1;m<=mmax;m++){
    u128 mT=(u128)m*T; long long x=0; long long Nb=0; ld myMaxK=0;
    // N_b incremental: primes in (floor(b/2), b]
    for(long long b=1;b<B;b++){
      if(isp[b]) Nb++;
      if(b%2==0 && isp[b/2]) Nb--;
      if(b<30) continue;
      // need A_x > A_b - mT, i.e. D = A_b - A_x < mT
      i128 L=(i128)A[b]-(i128)mT;
      while(x<b && (i128)A[x]<=L) x++;
      long long Hb=(b-1)/2;
      u128 half=b/2+1; u128 Cb=(u128)Nb*half*half; Cb = Cb>(u128)(b+Hb-1)? Cb-(u128)(b+Hb-1) : 0; if(Cb<(u128)(b+1)) Cb=b+1;
      u128 thr=(T/Cb)*(u128)Hb+(u128)Hb;   // >= T*Hb/Cb
      for(long long xx=x; xx<b; xx++){
        if((i128)A[xx] >= L+(i128)thr+(i128)b) break;
        u128 D=A[b]-A[xx]; u128 num=mT-D;  // T*delta in (num-b, num]
        totCand++;
        bool amb = num <= (u128)b;
        if(amb){ ambiguous++; 
          #pragma omp critical
          fprintf(fo,"AMBIG b=%lld x=%lld m=%d\n",b,xx,m); continue; }
        if(2*xx>=b){ totLemma++; continue; }
        ld dlo=(ld)(num-(u128)b)/(ld)T;
        // primes of (b/2,b] descending
        vector<long long> P; for(long long p=b;2*p>b;p--) if(isp[p]) P.push_back(p);
        long long p0=P[0]; u128 p0s=(u128)p0*p0;
        ld ymax=(ld)Hb/dlo+(ld)Hb; ld kmaxl=(ymax+p0)/(ld)p0s+2;
        if(kmaxl>myMaxK) myMaxK=kmaxl;
        if(kmaxl>4e12L){ 
          #pragma omp critical
          fprintf(fo,"HEAVY b=%lld x=%lld m=%d kmax=%Lg\n",b,xx,m,kmaxl); continue; }
        u128 kmax=(u128)kmaxl; u128 kmin=(Cb+(u128)p0)/p0s; if(kmin<1) kmin=1;
        for(u128 k=kmin;k<=kmax;k++){
          u128 y0=k*p0s-(u128)p0; u128 lo=y0,hi=y0; bool ok=true;
          for(size_t i=1;i<P.size()&&ok;i++){
            u128 p=P[i], ps=p*p; // find y=j*ps-p in [hi-(Hb-1), lo+(Hb-1)]
            u128 wl = hi>(u128)(Hb-1)? hi-(u128)(Hb-1):0, wr=lo+(u128)(Hb-1);
            u128 j=(wl+p+ps-1)/ps; if(j==0) j=1; u128 y=j*ps-p;
            if(y<wl) { j++; y=j*ps-p; }
            if(y>wr){ ok=false; break; }
            if(y<lo) lo=y; if(y>hi) hi=y;
          }
          if(ok){ totSurv++;
            #pragma omp critical
            fprintf(fo,"SURV b=%lld x=%lld m=%d lo=%s hi=%s\n",b,xx,m,s128(lo).c_str(),s128(hi).c_str()); }
        }
      }
    }
    #pragma omp critical
    { if(myMaxK>maxK) maxK=myMaxK; fprintf(stderr,"m=%d done\n",m); }
  }
  fprintf(fo,"SUMMARY B=%lld candidates=%lld rejected_by_x_lemma=%lld survivors=%lld ambiguous=%lld max_kmax=%Lg\n",B,totCand,totLemma,totSurv,ambiguous,maxK);
  fclose(fo); printf("B=%lld candidates=%lld lemma=%lld survivors=%lld ambiguous=%lld max_kmax=%Lg\n",B,totCand,totLemma,totSurv,ambiguous,maxK);
}
