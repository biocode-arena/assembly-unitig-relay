// Development-only, original exact-seed recovery diagnostic.
// This is not called by build.sh or run.sh and is not a benchmark scorer.
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using U=uint64_t;
static U hash64(U x){
  x^=x>>30;
  x*=0xbf58476d1ce4e5b9ULL;
  x^=x>>27;
  x*=0x94d049bb133111ebULL;
  return x^(x>>31);
}
static int base(char c){
  if(c=='A'||c=='a')return 0;
  if(c=='C'||c=='c')return 1;
  if(c=='G'||c=='g')return 2;
  if(c=='T'||c=='t')return 3;
  return -1;
}
static string rc(string s){
  reverse(s.begin(),s.end());
  for(char&c:s)c="TGCA"[max(0,base(c))];
  return s;
}
static vector<pair<string,string>> fasta(string path){
  ifstream f(path);
  if(!f)throw runtime_error("Missing "+path);
  vector<pair<string,string>> out;
  string s;
  while(getline(f,s)){
    if(s.empty())continue;
    if(s[0]=='>')out.push_back({
      s.substr(1),""
    });
    else if(!out.empty()){
      for(char c:s)if(base(c)>=0)out.back().second+=toupper(c);
      else if(c!='\r'&&c!=' '&&c!='\t')out.back().second+='N';
    }
  }
  return out;
}
struct Seed{
  U key;
  uint32_t pos;
  uint16_t ref;
  uint8_t rev;
  bool operator<(const Seed&o)const{
    return key<o.key;
  }
};
template<class F>static void seeds(const string&s,F f){
  U a=0,b=0,mask=(1ULL<<42)-1;
  int n=0;
  for(int i=0;i<(int)s.size();i++){
    int x=base(s[i]);
    if(x<0){
      a=b=0;
      n=0;
      continue;
    }
    a=((a<<2)|x)&mask;
    b=(b>>2)|(U(3-x)<<40);
    if(++n>=21){
      U c=min(a,b);
      if((hash64(c)&15)==0)f(c,i-20,a>b);
    }
  }
}
struct Hit{
  int q,r;
  bool operator<(const Hit&o)const{
    return q<o.q;
  }
};
struct Chain{
  int ref,rev;
  vector<Hit> h;
};
int main(int argc,char**argv){
  if(argc!=3){
    cerr<<"devcheck contigs.fa dev-reference-dir\n";
    return 2;
  }
  vector<pair<string,string>> refs;
  for(auto&e:filesystem::directory_iterator(argv[2]))if(e.path().extension()==".fna"){
    auto f=fasta(e.path());
    for(auto&x:f)refs.push_back({
      e.path().stem().string()+":"+x.first,x.second
    });
  }
  sort(refs.begin(),refs.end());
  vector<Seed> idx;
  for(int r=0;r<(int)refs.size();r++)seeds(refs[r].second,[&](U k,int p,bool rev){
    idx.push_back({
      k,uint32_t(p),uint16_t(r),uint8_t(rev)
    });
  });
  sort(idx.begin(),idx.end());
  cerr<<"Indexed "<<idx.size()<<" sampled exact 21-base seeds\n";
  vector<vector<uint16_t>> cov;
  vector<U> aligned(refs.size()),errors(refs.size());
  for(auto&r:refs)cov.emplace_back(r.second.size(),0);
  auto contigs=fasta(argv[1]);
  U all=0,aln=0,err=0,coveredq=0,unmapped=0,splitcount=0,majorbreaks=0;
  vector<int> lens,alens;
  for(auto&c:contigs){
    string&s=c.second;
    int L=s.size();
    if(L<500)continue;
    all+=L;
    lens.push_back(L);
    map<pair<int,int>,vector<Hit>> hits;
    seeds(s,[&](U k,int p,bool rev){
      auto a=lower_bound(idx.begin(),idx.end(),Seed{
        k,0,0,0
      });auto b=upper_bound(idx.begin(),idx.end(),Seed{
        k,0,0,0
      });if(b-a!=1)return;bool flip=rev!=a->rev;hits[{
        a->ref,flip
      }].push_back({
        flip?L-p-21:p,int(a->pos)
      });
    });
    vector<Chain> chains;
    for(auto&[which,h]:hits){
      sort(h.begin(),h.end());
      vector<Hit> chain;
      for(auto x:h){
        if(!chain.empty()){
          auto prev=chain.back();
          int dq=x.q-prev.q,dr=x.r-prev.r;
          if(dq<=0)continue;
          if(dr<=0||abs(dr-dq)>40||dq>1500){
            if(chain.size()>=5)chains.push_back({
              which.first,which.second,move(chain)
            });
            chain.clear();
          }
        }
        chain.push_back(x);
      }
      if(chain.size()>=5)chains.push_back({
        which.first,which.second,move(chain)
      });
    }
    sort(chains.begin(),chains.end(),[](auto&a,auto&b){
      return a.h.back().q-a.h.front().q>b.h.back().q-b.h.front().q;
    });
    vector<uint8_t> done(L);
    string revs=rc(s);
    int accepted=0;
    struct Segment{
      int q0,q1,r0,r1,ref,rev;
      U n;
    };
    vector<Segment> segments;
    for(auto&ch:chains){
      auto&h=ch.h;
      if(h.back().q-h.front().q<150)continue;
      const string&q=ch.rev?revs:s;
      const string&r=refs[ch.ref].second;
      int q0=h.front().q,r0=h.front().r;
      int left=min({
        q0,r0,150
      });
      q0-=left;
      r0-=left;
      int q1=h.back().q+21,r1=h.back().r+21;
      int right=min({
        L-q1,int(r.size())-r1,150
      });
      q1+=right;
      r1+=right;
      U n=0,bad=0;
      int aq0=L,aq1=0,ar0=r.size(),ar1=0;
      size_t anchor=0;
      for(int j=q0;j<q1;j++){
        while(anchor+1<h.size()&&h[anchor+1].q<=j)anchor++;
        int rp=j+h[anchor].r-h[anchor].q;
        if(rp<r0||rp>=r1||rp<0||rp>=(int)r.size())continue;
        int qp=ch.rev?L-j-1:j;
        if(done[qp])continue;
        bool mismatch=q[j]!=r[rp];
        if(mismatch){
          int m=0,valid=0;
          for(int t=max(q0,j-12);t<min(q1,j+13);t++){
            int x=t+h[anchor].r-h[anchor].q;
            if(x>=0&&x<(int)r.size()){
              valid++;
              m+=q[t]!=r[x];
            }
          }
          if(m>max(3,valid/5))continue;
        }
        done[qp]=1;
        cov[ch.ref][rp]++;
        n++;
        bad+=mismatch;
        aq0=min(aq0,qp);
        aq1=max(aq1,qp+1);
        ar0=min(ar0,rp);
        ar1=max(ar1,rp+1);
      }
      if(n>=200){
        accepted++;
        alens.push_back(n);
      }
      if(n>=400)segments.push_back({
        aq0,aq1,ar0,ar1,ch.ref,ch.rev,n
      });
      aln+=n;
      err+=bad;
      aligned[ch.ref]+=n;
      errors[ch.ref]+=bad;
    }
    int nq=accumulate(done.begin(),done.end(),0);
    coveredq+=nq;
    if(nq<L/2)unmapped++;
    if(accepted>1)splitcount++;
    sort(segments.begin(),segments.end(),[](auto&a,auto&b){
      return a.q0<b.q0;
    });
    for(size_t j=1;j<segments.size();j++){
      auto&a=segments[j-1];
      auto&b=segments[j];
      if(a.q1>b.q0+100)continue;
      bool major=a.ref!=b.ref||a.rev!=b.rev;
      if(!major){
        int qgap=b.q0-a.q1;
        int rgap=a.rev?a.r0-b.r1:b.r0-a.r1;
        int delta=abs(rgap-qgap);
        int circular=abs(delta-int(refs[a.ref].second.size()));
        major=min(delta,circular)>1000;
      }
      if(major){
        majorbreaks++;
        cerr<<"MAJOR "<<c.first<<" q="<<a.q0<<":"<<a.q1<<","<<b.q0<<":"<<b.q1<<" r="<<a.ref<<":"<<a.r0<<":"<<a.r1<<":"<<a.rev<<","<<b.ref<<":"<<b.r0<<":"<<b.r1<<":"<<b.rev<<"\n";
      }
    }
  }
  U genome=0,recovered=0;
  cout<<"reference\tlength\tcovered\tfraction\tduplication\tmismatches_per_100k\n";
  for(size_t i=0;i<refs.size();i++){
    U rec=0;
    for(auto c:cov[i])rec+=c>0;
    genome+=cov[i].size();
    recovered+=rec;
    cout<<refs[i].first.substr(0,refs[i].first.find(':'))<<'\t'<<cov[i].size()<<'\t'<<rec<<'\t'<<double(rec)/cov[i].size()<<'\t'<<double(aligned[i])/max<U>(1,rec)<<'\t'<<1e5*errors[i]/max<U>(1,aligned[i])<<'\n';
  }
  sort(lens.rbegin(),lens.rend());
  U sum=0;
  int n50=0;
  for(auto l:lens){
    sum+=l;
    if(sum>=all/2){
      n50=l;
      break;
    }
  }
  cout<<"total_contigs="<<lens.size()<<" total_bases="<<all<<" n50="<<n50<<" largest="<<(lens.empty()?0:lens[0])<<" reference_bases="<<genome<<" covered="<<recovered<<" genome_fraction="<<double(recovered)/max<U>(1,genome)<<" duplication="<<double(aln)/max<U>(1,recovered)<<" mismatches_per_100k="<<1e5*err/max<U>(1,aln)<<" unmapped_contigs="<<unmapped<<" contigs_with_multiple_chains="<<splitcount<<" major_break_proxy="<<majorbreaks<<" aligned_query_fraction="<<double(coveredq)/max<U>(1,all)<<'\n';
}
