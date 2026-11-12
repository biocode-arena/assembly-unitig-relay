#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>
// The small public zlib streaming ABI, without a dependency on its headers.
extern "C" {
  void* gzopen(const char*,const char*);
  int gzread(void*,void*,unsigned);
  int gzclose(void*);
  const char* gzerror(void*,int*);
}
using namespace std;
using U64=uint64_t;
using Key=__uint128_t;
// A fixed 256-bit DNA word for k up to 127; short graphs retain 128-bit words.
struct WideKey {
  __uint128_t lo=0,hi=0;
  WideKey(__uint128_t value=0):lo(value),hi(0){
  }
  WideKey(__uint128_t a,__uint128_t b):lo(a),hi(b){
  }
  explicit operator uint64_t()const{
    return uint64_t(lo);
  }
  explicit operator int()const{
    return int(lo);
  }
  explicit operator bool()const{
    return lo||hi;
  }
  friend bool operator==(WideKey a,WideKey b){
    return a.lo==b.lo&&a.hi==b.hi;
  }
  friend bool operator!=(WideKey a,WideKey b){
    return !(a==b);
  }
  friend bool operator<(WideKey a,WideKey b){
    return a.hi<b.hi||(a.hi==b.hi&&a.lo<b.lo);
  }
  friend bool operator>(WideKey a,WideKey b){
    return b<a;
  }
  friend WideKey operator~(WideKey a){
    return {
      ~a.lo,~a.hi
    };
  }
  friend WideKey operator&(WideKey a,WideKey b){
    return {
      a.lo&b.lo,a.hi&b.hi
    };
  }
  friend WideKey operator|(WideKey a,WideKey b){
    return {
      a.lo|b.lo,a.hi|b.hi
    };
  }
  friend WideKey operator+(WideKey a,WideKey b){
    __uint128_t lo=a.lo+b.lo;
    return {
      lo,a.hi+b.hi+(lo<a.lo)
    };
  }
  friend WideKey operator-(WideKey a,WideKey b){
    return {
      a.lo-b.lo,a.hi-b.hi-(a.lo<b.lo)
    };
  }
  friend WideKey operator<<(WideKey a,unsigned n){
    if(!n)return a;
    if(n>=256)return {
    };
    if(n>=128)return {
      0,a.lo<<(n-128)
    };
    return {
      a.lo<<n,(a.hi<<n)|(a.lo>>(128-n))
    };
  }
  friend WideKey operator>>(WideKey a,unsigned n){
    if(!n)return a;
    if(n>=256)return {
    };
    if(n>=128)return {
      a.hi>>(n-128),0
    };
    return {
      (a.lo>>n)|(a.hi<<(128-n)),a.hi>>n
    };
  }
  WideKey& operator>>=(unsigned n){
    *this=*this>>n;
    return *this;
  }
};
static auto started=chrono::steady_clock::now();
static void logmsg(const string& s) {
  cerr<<"["<<int(chrono::duration<double>(chrono::steady_clock::now()-started).count())<<"s] "<<s<<'\n';
}
static U64 mix(U64 x) {
  x^=x>>30;
  x*=0xbf58476d1ce4e5b9ULL;
  x^=x>>27;
  x*=0x94d049bb133111ebULL;
  return x^(x>>31);
}
static U64 keyhash(Key x){
  return mix(U64(x) ^ (U64(x>>64)*0x9e3779b97f4a7c15ULL));
}
static U64 keyhash(WideKey x){
  return mix(U64(x.lo) ^ (U64(x.lo>>64)*0x9e3779b97f4a7c15ULL) ^ (U64(x.hi)*0xd6e8feb86659fd93ULL) ^ (U64(x.hi>>64)*0xa5a3564e27f8862bULL));
}
static size_t pow2(size_t x) {
  size_t n=1;
  while(n<x)n<<=1;
  return n;
}
static int base(char c) {
  switch(c){
    case 'A':case 'a':return 0;
    case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;
    case 'T':case 't':return 3;
    default:return -1;
  }
}
static char dna(int b) {
  return "ACGT"[b&3];
}

static void defaults(){
  const pair<const char*,const char*> settings[]={
    {
      "SPRIG_PAIR","correct"
    },{
      "SPRIG_SUPER","1"
    },{
      "SPRIG_WEAK","1"
    },{
      "SPRIG_STRONG_TIPS","1"
    },{
      "SPRIG_RESCUE","all"
    },{
      "SPRIG_BRIDGE_ONLY","1"
    },{
      "SPRIG_SAFE_CARRY","1"
    }
  };
  for(auto[name,value]:settings){
    const char* old=getenv(name);
    if(!old)setenv(name,value,0);
    else if(string(old)=="0")unsetenv(name);
  }
    for(const char* name:{
    "SPRIG_SAFE_CARRY","SPRIG_PAIR_BRIDGES","SPRIG_CORRECT","SPRIG_SKIP_CARRY","SPRIG_LAST_RESCUE"
  }){
    const char* old=getenv(name);
    if(old&&string(old)=="0")unsetenv(name);
  }
}
struct Input {
  void* f;
  vector<char> buf;
  size_t pos=0,end=0;
  explicit Input(const string& p):buf(1<<20) {
    f=gzopen(p.c_str(),"rb");
    if(!f)throw runtime_error("Cannot open "+p);
  }
  ~Input(){
    if(f)gzclose(f);
  }
  bool line(string& s) {
    s.clear();
    for(;;){
      if(pos==end){
        int n=gzread(f,buf.data(),buf.size());
        if(n<0)throw runtime_error("FASTQ decompression failed");
        pos=0;
        end=n;
        if(!n)return !s.empty();
      }
      size_t i=pos;
      while(i<end&&buf[i]!='\n')++i;
      s.append(buf.data()+pos,i-pos);
      pos=i;
      if(i<end){
        ++pos;
        if(!s.empty()&&s.back()=='\r')s.pop_back();
        return true;
      }
    }
  }
  bool read(string& s,string& q){
    string h,p;
    if(!line(h))return false;
    if(h.empty()||h[0]!='@'||!line(s)||!line(p)||!line(q)||p.empty()||p[0]!='+'||s.size()!=q.size())throw runtime_error("Invalid four-line FASTQ record");
    return true;
  }
};
struct Reads {
  vector<uint8_t> seq,paired;
  vector<U64> off{
    0
  };
  vector<pair<size_t,size_t>> mates;
  void add(const string& s,const string& q) {
    if(s.size()<31)return;
    for(size_t j=0;j<s.size();j++){
      int b=base(s[j]);
      int qual=b<0?0:max(0,min(60,int(q[j])-33));
      seq.push_back((qual<<2)|(b<0?0:b));
    }
    off.push_back(seq.size());
    paired.push_back(0);
  }
  size_t size() const{
    return off.size()-1;
  }
};
static vector<string> split(const string&s,char sep){
  vector<string> r;
  size_t a=0;
  for(size_t b=0;b<=s.size();b++)if(b==s.size()||s[b]==sep){
    r.push_back(s.substr(a,b-a));
    a=b+1;
  }
  return r;
}
static void trimadapter(string&s,string&q){
  size_t p=s.find("AGATCGGAAGAG");
  if(p!=string::npos&&p>=25){
    s.resize(p);
    q.resize(p);
  }
}
static bool paircorrect(string&a,string&qa,string&b,string&qb,bool merge){
  trimadapter(a,qa);
  trimadapter(b,qb);
  if(a.size()<35||b.size()<35)return false;
  string br=b,qr=qb;
  reverse(br.begin(),br.end());
  reverse(qr.begin(),qr.end());
  for(char&c:br){
    int d=base(c);
    c=d<0?'N':dna(3-d);
  }
  int A=a.size(),B=br.size();
  vector<int> votes(A+B+1,0),candidates;
  for(int j=0;j+15<=B;j+=max(5,B/16)){
    string seed=br.substr(j,15);
    size_t p=a.find(seed);
    while(p!=string::npos){
      int offset=int(p)-j;
      int overlap=min(A,offset+B)-max(0,offset);
      if(overlap>=35){
        int id=offset+B;
        if(!votes[id]++)candidates.push_back(offset);
      }
      p=a.find(seed,p+1);
    }
  }
  sort(candidates.begin(),candidates.end(),[&](int x,int y){
    return votes[x+B]>votes[y+B];
  });
  int best=numeric_limits<int>::min();
  double bestscore=-1;
  for(size_t t=0;t<min<size_t>(5,candidates.size());t++){
    int d=candidates[t],lo=max(0,d),hi=min(A,d+B),overlap=hi-lo,mismatches=0;
    double penalty=0;
    for(int j=lo;j<hi;j++)if(a[j]!=br[j-d]){
      mismatches++;
      penalty+=min(int(qa[j])-33,int(qr[j-d])-33)/30.0;
    }
    if(mismatches>max(2,int(overlap*0.06))||penalty>overlap*0.055)continue;
    double score=overlap-10*penalty;
    if(score>bestscore){
      bestscore=score;
      best=d;
    }
  }
  if(best==numeric_limits<int>::min())return false;
  // Sequence outside the inferred short insert is adapter read-through.
  if(best+B<A){
    a.resize(best+B);
    qa.resize(best+B);
  }
  if(best<0){
    br.erase(0,-best);
    qr.erase(0,-best);
    best=0;
  }
  A=a.size();
  B=br.size();
  int overlap=min(A-best,B);
  for(int j=0;j<overlap;j++){
    int q1=int(qa[best+j])-33,q2=int(qr[j])-33;
    if(a[best+j]==br[j])qa[best+j]=qr[j]=char(33+min(60,q1+q2));
    else{
      char c=q1>=q2?a[best+j]:br[j];
      a[best+j]=br[j]=c;
      qa[best+j]=qr[j]=char(33+min(60,abs(q1-q2)));
    }
  }
  if(merge){
    if(best+B>A){
      a+=br.substr(A-best);
      qa+=qr.substr(A-best);
    }
    b.clear();
    qb.clear();
  }
  else{
    b=br;
    qb=qr;
    reverse(b.begin(),b.end());
    reverse(qb.begin(),qb.end());
    for(char&c:b){
      int d=base(c);
      c=d<0?'N':dna(3-d);
    }
  }
  return true;
}
static Reads loadreads(const string& manifest,int threads) {
  ifstream in(manifest);
  if(!in)throw runtime_error("Cannot open manifest");
  string line;
  getline(in,line);
  if(!line.empty()&&line.back()=='\r')line.pop_back();
  if(line!="sample\ttech\tfiles")throw runtime_error("Expected manifest header sample, tech, files");
  Reads r;
  filesystem::path parent=filesystem::absolute(manifest).parent_path();
  while(getline(in,line)){
    if(!line.empty()&&line.back()=='\r')line.pop_back();
    if(line.empty())continue;
    auto fields=split(line,'\t');
    if(fields.size()!=3)throw runtime_error("Invalid manifest row");
    if(fields[1]!="illumina")throw runtime_error("Only the short/illumina track is supported");
    auto paths=split(fields[2],',');
    if(paths.size()!=2)throw runtime_error("Illumina input requires R1,R2");
    if(getenv("SPRIG_PAIR")){
      logmsg("Reading and checking paired overlaps");
      Input f((parent/paths[0]).string()),g((parent/paths[1]).string());
      bool merge=string(getenv("SPRIG_PAIR"))=="merge";
      U64 pairs=0,overlaps=0;
      struct Pair{
        string a,qa,b,qb;
        bool overlap=false;
      };
      for(;;){
        vector<Pair> batch;
        batch.reserve(10000);
        for(int i=0;i<10000;i++){
          Pair p;
          bool x=f.read(p.a,p.qa),y=g.read(p.b,p.qb);
          if(x!=y)throw runtime_error("Paired FASTQ files have different record counts");
          if(!x)break;
          batch.push_back(move(p));
        }
        if(batch.empty())break;
        #pragma omp parallel for schedule(dynamic,64) num_threads(threads) reduction(+:overlaps)
        for(size_t i=0;i<batch.size();i++){
          auto&p=batch[i];
          p.overlap=paircorrect(p.a,p.qa,p.b,p.qb,merge);
          overlaps+=p.overlap;
        }
        for(auto&p:batch){
          size_t first=r.size();
          r.add(p.a,p.qa);
          size_t second=r.size();
          r.add(p.b,p.qb);
          if(p.overlap&&p.a.size()>=31&&p.b.size()>=31){
            r.mates.push_back({
              first,second
            });
            r.paired[first]=r.paired[second]=1;
          }
        }
        pairs+=batch.size();
      }
      logmsg("Overlapping pairs "+to_string(overlaps)+" / "+to_string(pairs));
    }
    else for(auto& name:paths){
      logmsg("Reading "+name);
      Input f((parent/name).string());
      string s,q;
      while(f.read(s,q))r.add(s,q);
    }
  }
  if(r.size()==0)throw runtime_error("No reads in manifest");
  logmsg("Loaded "+to_string(r.size())+" reads, "+to_string(r.seq.size())+" bases");
  return r;
}
struct Bloom {
  vector<U64> words;
  U64 bitmask;
  explicit Bloom(size_t bits):words(pow2((bits+63)/64)),bitmask(words.size()*64-1){
  }
  // Returns the number of newly set bits, atomically.
  int set(U64 h){
    size_t p=h&(words.size()-1);
    U64 bits=(1ULL<<((h>>32)&63))|(1ULL<<((h>>40)&63))|(1ULL<<((h>>48)&63));
    U64 old=__atomic_load_n(&words[p],__ATOMIC_RELAXED);
    if((old&bits)==bits)return 0;
    old=__atomic_fetch_or(&words[p],bits,__ATOMIC_RELAXED);
    U64 novel=bits&~old;
    int n=0;
    while(novel){
      novel&=novel-1;
      n++;
    }
    return n;
  }
  bool has(U64 h)const{
    size_t p=h&(words.size()-1);
    U64 bits=(1ULL<<((h>>32)&63))|(1ULL<<((h>>40)&63))|(1ULL<<((h>>48)&63));
    return (words[p]&bits)==bits;
  }
};
struct Contig {
  string seq;
  double depth;
  string qual;
};
template<class Key=__uint128_t> struct Graph {
  int k=31,mincount=2;
  double low_fraction=0;
  Key mask=(Key(1)<<62)-1;
  size_t cap=0,hm=0;
  vector<Key> keys;
  vector<uint32_t> count;
  vector<uint8_t> adj,used,risk;
  static U64 rcpairs(U64 x){
    x=~x;
    x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
    x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    x=((x&0x00ff00ff00ff00ffULL)<<8)|((x>>8)&0x00ff00ff00ff00ffULL);
    x=((x&0x0000ffff0000ffffULL)<<16)|((x>>16)&0x0000ffff0000ffffULL);
    return (x<<32)|(x>>32);
  }
  Key rc(Key x)const{
    if(k<=32)return Key(rcpairs(U64(x))>>(64-2*k));
    if constexpr(sizeof(Key)==16){
      return ((Key(rcpairs(U64(x)))<<64)|rcpairs(U64(x>>64)))>>(128-2*k);
    }
    else {
      if(k<=64)return Key(((__uint128_t(rcpairs(U64(x)))<<64)|rcpairs(U64(x>>64)))>>(128-2*k));
      Key r;
      r.lo=(__uint128_t(rcpairs(U64(x>>128)))<<64)|rcpairs(U64(x>>192));
      r.hi=(__uint128_t(rcpairs(U64(x)))<<64)|rcpairs(U64(x>>64));
      return r>>(256-2*k);
    }
  }
  void setk(int n){
    int limit=sizeof(Key)*4-1;
    if(n<15||n>limit||n%2==0)throw runtime_error("Unsupported k-mer size");
    k=n;
    mask=(Key(1)<<(2*k))-1;
  }
  Key canon(Key x)const{
    return min(x,rc(x));
  }
  template<class F> void kmers(const Reads&r,size_t i,F f)const{
    Key x=0,y=0;
    int n=0;
    for(U64 p=r.off[i];p<r.off[i+1];p++){
      int b=r.seq[p]&3;
      if((r.seq[p]>>2)<10){
        x=y=0;
        n=0;
        continue;
      }
      x=((x<<2)|b)&mask;
      y=(y>>2)|(Key(3-b)<<(2*(k-1)));
      if(++n>=k)f(min(x,y));
    }
  }
  void make(const Reads&r,int threads) {
    size_t bits=pow2(max<size_t>(1<<24,min<size_t>(1ULL<<31,r.seq.size()*3)));
    Bloom seen(bits),solid(bits);
    U64 newly=0,seennew=0;
    logmsg("Finding repeated k-mers with "+to_string(bits/4/1024/1024)+" MiB of Bloom filters");
    #pragma omp parallel for schedule(dynamic,128) reduction(+:newly,seennew) num_threads(threads)
    for(size_t i=0;i<r.size();i++){
      thread_local vector<U64> hashes;
      hashes.clear();
      kmers(r,i,[&](Key x){
        hashes.push_back(keyhash(x));
      });
      for(size_t j=0;j<hashes.size();j++){
        if(j+12<hashes.size()){
          size_t p=hashes[j+12]&(seen.words.size()-1);
          __builtin_prefetch(&seen.words[p],0,1);
          __builtin_prefetch(&solid.words[p],0,1);
        }
        U64 h=hashes[j];
        int n=seen.set(h);
        seennew+=n;
        if(n==0)newly+=solid.set(h);
      }
    }
    if(mincount==1){
      solid.words.swap(seen.words);
      newly=seennew;
    }
    vector<U64>().swap(seen.words);
    double estimate=-double(bits)/2.95336914*log1p(-min(0.999,double(newly)/bits));
    cap=pow2(max<size_t>(1024,size_t(estimate/0.65)+1024));
    hm=cap-1;
    if(cap>(1ULL<<28))throw runtime_error("Graph exceeds the memory budget");
    keys.resize(cap);
    count.resize(cap);
    vector<U64> tags(cap);
    logmsg("Counting candidates; hash capacity "+to_string(cap)+", estimate "+to_string(size_t(estimate)));
    #pragma omp parallel for schedule(dynamic,128) num_threads(threads)
    for(size_t i=0;i<r.size();i++){
      struct Item{
        Key key;
        U64 hash;
      };
      thread_local vector<Item> items;
      items.clear();
      kmers(r,i,[&](Key x){
        items.push_back({
          x,keyhash(x)
        });
      });
      for(size_t j=0;j<items.size();j++){
        if(j+12<items.size()){
          U64 h=items[j+12].hash;
          size_t p=h&hm;
          __builtin_prefetch(&solid.words[h&(solid.words.size()-1)],0,1);
          __builtin_prefetch(&tags[p],0,1);
          __builtin_prefetch(&keys[p],0,1);
          __builtin_prefetch(&count[p],1,1);
        }
        Key x=items[j].key;
        U64 h=items[j].hash;
        if(!solid.has(h))continue;
        size_t p=h&hm;
        Key key=x+1;
        U64 tag=h|1;
        for(;;){
          U64 got=__atomic_load_n(&tags[p],__ATOMIC_RELAXED);
          if(!got){
            U64 zero=0;
            if(__atomic_compare_exchange_n(&tags[p],&zero,tag,false,__ATOMIC_RELAXED,__ATOMIC_RELAXED)){
              keys[p]=key;
              __atomic_store_n(&count[p],1,__ATOMIC_RELEASE);
              break;
            }
            got=zero;
          }
          if(got==tag){
            while(!__atomic_load_n(&count[p],__ATOMIC_ACQUIRE)){
            }
            if(keys[p]==key){
              __atomic_fetch_add(&count[p],1,__ATOMIC_RELAXED);
              break;
            }
          }
          p=(p+1)&hm;
        }
      }
    }
    vector<U64>().swap(tags);
    vector<U64>().swap(solid.words);
    size_t kept=0;
    array<U64,16> hist{
    };
    for(size_t p=0;p<cap;p++){
      if(count[p]<unsigned(mincount))count[p]=0;
      else{
        kept++;
        hist[min(15u,count[p])]++;
      }
    }
    low_fraction=double(hist[2]+hist[3]+hist[4])/max<size_t>(1,kept);
    logmsg("Solid vertices "+to_string(kept));
    string msg="Depth histogram:";
    for(int i=1;i<16;i++)msg+=" "+to_string(i)+":"+to_string(hist[i]);
    logmsg(msg);
  }
  size_t lookup_h(Key x,U64 hash)const{
    size_t p=hash&hm;
    Key key=x+1;
    while(keys[p]&&keys[p]!=key)p=(p+1)&hm;
    return keys[p]==key&&count[p]?p:cap;
  }
  size_t lookup(Key x)const{
    return lookup_h(x,keyhash(x));
  }
  unsigned support(Key x)const{
    size_t p=lookup(canon(x));
    return p==cap?0:count[p];
  }
  void correct(Reads&r,int threads){
    U64 changed=0,anchored=0;
    #pragma omp parallel for schedule(dynamic,128) num_threads(threads) reduction(+:changed,anchored)
    for(size_t ri=0;ri<r.size();ri++){
      U64 begin=r.off[ri];
      int L=r.off[ri+1]-begin;
      if(L<k)continue;
      struct Word{
        Key key;
        U64 hash;
        bool valid,reverse;
      };
      thread_local vector<Word> words;
      words.clear();
      Key x=0,y=0;
      int valid=0,run=0,best=0,anchor=-1;
      Key anchorseq=0;
      for(int j=0;j<L;j++){
        uint8_t c=r.seq[begin+j];
        int b=c&3;
        x=((x<<2)|b)&mask;
        y=(y>>2)|(Key(3-b)<<(2*(k-1)));
        valid=(c>>2)>=10?valid+1:0;
        if(j>=k-1){
          Key key=min(x,y);
          words.push_back({
            key,keyhash(key),valid>=k,x>y
          });
        }
      }
      for(size_t j=0;j<words.size();j++){
        if(j+12<words.size()&&words[j+12].valid){
          size_t p=words[j+12].hash&hm;
          __builtin_prefetch(&keys[p],0,1);
          __builtin_prefetch(&count[p],0,1);
        }
        auto&w=words[j];
        size_t p=w.valid?lookup_h(w.key,w.hash):cap;
        if(p!=cap&&count[p]>=2){
          run++;
          if(run>best){
            best=run;
            anchor=j;
            anchorseq=w.reverse?rc(w.key):w.key;
          }
        }
        else run=0;
      }
      if(anchor<0)continue;
      anchored++;
      auto extend=[&](int start,int step,Key state){
        for(int j=start;j>=0&&j<L;j+=step){
          uint8_t old=r.seq[begin+j];
          int orig=(old&3)^(step<0?3:0);
          Key shifted=(state<<2)&mask;
          Key candidate=shifted|orig;
          unsigned present=support(candidate);
          if(present>=2&&(old>>2)<10){
            r.seq[begin+j]=(25<<2)|(old&3);
            changed++;
          }
          if(present<2){
            int winner=-1,bestscore=-1,second=-1;
            unsigned bestcov=0;
            int ahead=min(4,step>0?L-j-1:j);
            for(int b=0;b<4;b++)if(b!=orig){
              Key z=shifted|b;
              unsigned dep=support(z);
              if(dep<2)continue;
              int score=0;
              for(int t=1;t<=ahead;t++){
                int c=(r.seq[begin+j+t*step]&3)^(step<0?3:0);
                z=((z<<2)|c)&mask;
                if(support(z)>=2)score++;
              }
              if(score>bestscore||(score==bestscore&&dep>bestcov)){
                second=bestscore;
                bestscore=score;
                bestcov=dep;
                winner=b;
              }
              else second=max(second,score);
            }
            if(winner>=0&&bestscore>=min(3,ahead)&&bestscore>second&&(ahead>=2||((old>>2)<20&&bestcov>=3))){
              r.seq[begin+j]=(30<<2)|(winner^(step<0?3:0));
              candidate=shifted|winner;
              changed++;
            }
          }
          state=candidate;
        }
      };
      extend(anchor+k,1,anchorseq);
      extend(anchor-1,-1,rc(anchorseq));
    }
    logmsg("Spectrum correction: "+to_string(changed)+" bases in "+to_string(anchored)+" anchored reads");
  }
  bool reachable(U64 start,U64 target,int distance)const{
    vector<pair<U64,int>> queue{
      {
        start,0
      }
    };
    unordered_map<U64,uint8_t> seen;
    seen.reserve(256);
    seen[start]=1;
    for(size_t i=0;i<queue.size()&&queue.size()<1000;i++){
      auto[o,d]=queue[i];
      if(o==target)return true;
      if(d>=distance)continue;
      unsigned outs=out(o);
      for(int b=0;b<4;b++)if(outs>>b&1){
        U64 n=next(o,b);
        if(n!=U64(-1)&&!seen.count(n)){
          seen[n]=1;
          queue.push_back({
            n,d+1
          });
        }
      }
    }
    return false;
  }
  void rescue(const Reads&r,int threads){
    if(getenv("SPRIG_BRIDGE_ONLY")){
      adj.resize(cap);
      edges(threads);
    }
    vector<vector<Key>> additions(threads);
    U64 spans=0;
    bool pairs=getenv("SPRIG_PAIR_BRIDGES");
    size_t work=r.size()+(pairs?r.mates.size():0);
    #pragma omp parallel for schedule(dynamic,128) num_threads(threads) reduction(+:spans)
    for(size_t ri=0;ri<work;ri++){
      const uint8_t* data=nullptr;
      int L=0;
      vector<uint8_t> merged;
      if(ri<r.size()){
        if(pairs&&r.paired[ri])continue;
        data=r.seq.data()+r.off[ri];
        L=r.off[ri+1]-r.off[ri];
      }
      else{
        auto[a,b]=r.mates[ri-r.size()];
        string sa,sb,qa,qb;
        for(U64 j=r.off[a];j<r.off[a+1];j++){
          sa+=dna(r.seq[j]&3);
          qa+=char(33+(r.seq[j]>>2));
        }
        for(U64 j=r.off[b];j<r.off[b+1];j++){
          sb+=dna(r.seq[j]&3);
          qb+=char(33+(r.seq[j]>>2));
        }
        if(!paircorrect(sa,qa,sb,qb,true))continue;
        for(size_t j=0;j<sa.size();j++)merged.push_back((max(0,min(60,int(qa[j])-33))<<2)|max(0,base(sa[j])));
        data=merged.data();
        L=merged.size();
      }
      if(L<k+2)continue;
      int n=L-k+1;
      thread_local vector<Key> km;
      thread_local vector<U64> hashes;
      thread_local vector<unsigned> depth;
      thread_local vector<uint8_t> orientation;
      thread_local vector<int> bad,qs;
      km.resize(n);
      hashes.resize(n);
      depth.resize(n);
      orientation.resize(n);
      bad.resize(L+1);
      qs.resize(L+1);
      bad[0]=qs[0]=0;
      Key x=0,y=0;
      for(int j=0;j<L;j++){
        uint8_t c=data[j];
        int b=c&3;
        bad[j+1]=bad[j]+((c>>2)<15);
        qs[j+1]=qs[j]+(c>>2);
        x=((x<<2)|b)&mask;
        y=(y>>2)|(Key(3-b)<<(2*(k-1)));
        if(j>=k-1){
          int t=j-k+1;
          km[t]=min(x,y);
          hashes[t]=keyhash(km[t]);
          orientation[t]=x>y;
        }
      }
      for(int t=0;t<n;t++){
        if(t+12<n){
          size_t p=hashes[t+12]&hm;
          __builtin_prefetch(&keys[p],0,1);
          __builtin_prefetch(&count[p],0,1);
        }
        size_t p=lookup_h(km[t],hashes[t]);
        depth[t]=p==cap?0:count[p];
      }
      auto&v=additions[omp_get_thread_num()];
      for(int a=0;a<n;){
        if(depth[a]>=2){
          a++;
          continue;
        }
        int b=a;
        while(b<n&&depth[b]<2)b++;
        if(a>0&&b<n&&min(depth[a-1],depth[b])<=8&&bad[b+k-1]==bad[a]&&qs[b+k-1]-qs[a]>=27*(b+k-1-a)){
          bool skip=false;
          if(getenv("SPRIG_BRIDGE_ONLY")){
            U64 start=2*lookup(km[a-1])+orientation[a-1],end=2*lookup(km[b])+orientation[b];
            skip=reachable(start,end,b-a+2*k+10);
          }
          if(!skip){
            for(int j=a;j<b;j++)v.push_back(km[j]);
            spans++;
          }
        }
        a=b;
      }
    }
    size_t total=0;
    for(auto&v:additions)total+=v.size();
    vector<Key> add;
    add.reserve(total);
    for(auto&v:additions){
      add.insert(add.end(),v.begin(),v.end());
      vector<Key>().swap(v);
    }
    sort(add.begin(),add.end());
    size_t occupied=0;
    for(auto x:keys)occupied+=x!=0;
    size_t distinct=0;
    for(size_t i=0;i<add.size();i++)if(!i||add[i]!=add[i-1])distinct++;
    if(occupied+distinct>cap*0.8){
      size_t newcap=pow2(size_t((occupied+distinct)/0.65)+1);
      vector<Key> nk(newcap);
      vector<uint32_t> nc(newcap);
      for(size_t p=0;p<cap;p++)if(count[p]){
        size_t j=keyhash(keys[p]-1)&(newcap-1);
        while(nk[j])j=(j+1)&(newcap-1);
        nk[j]=keys[p];
        nc[j]=count[p];
      }
      keys.swap(nk);
      count.swap(nc);
      cap=newcap;
      hm=cap-1;
    }
    size_t added=0;
    for(size_t i=0;i<add.size();){
      size_t j=i+1;
      while(j<add.size()&&add[j]==add[i])j++;
      Key key=add[i]+1;
      size_t p=keyhash(add[i])&hm;
      while(keys[p]&&keys[p]!=key)p=(p+1)&hm;
      if(!count[p]){
        keys[p]=key;
        count[p]=min<size_t>(j-i,1000000);
        added++;
      }
      i=j;
    }
    logmsg("Rescued "+to_string(added)+" vertices from "+to_string(spans)+" read bridges");
  }
  void edges(int threads){
    #pragma omp parallel for schedule(static) num_threads(threads)
    for(size_t p=0;p<cap;p++){
      if(!count[p]){
        adj[p]=0;
        continue;
      }
      Key x=keys[p]-1,y=rc(x),neighbors[8];
      U64 hashes[8];
      for(int b=0;b<4;b++){
        neighbors[b]=min(((x<<2)|b)&mask,(y>>2)|(Key(3-b)<<(2*(k-1))));
        neighbors[b+4]=min((x>>2)|(Key(b)<<(2*(k-1))),((y<<2)|(3-b))&mask);
      }
      for(int b=0;b<8;b++){
        hashes[b]=keyhash(neighbors[b]);
        __builtin_prefetch(&keys[hashes[b]&hm],0,1);
        __builtin_prefetch(&count[hashes[b]&hm],0,1);
      }
      uint8_t a=0;
      for(int b=0;b<8;b++){
        size_t q=hashes[b]&hm;
        Key key=neighbors[b]+1;
        while(keys[q]&&keys[q]!=key)q=(q+1)&hm;
        if(keys[q]==key&&count[q])a|=1<<b;
      }
      adj[p]=a;
    }
  }
  static unsigned revbits(unsigned x){
    return ((x&1)<<3)|((x&2)<<1)|((x&4)>>1)|((x&8)>>3);
  }
  unsigned out(U64 o)const{
    return (o&1)?revbits(adj[o>>1]>>4):(adj[o>>1]&15);
  }
  unsigned in(U64 o)const{
    return out(o^1);
  }
  static int degree(unsigned x){
    static constexpr uint8_t n[16]={
      0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4
    };
    return n[x&15];
  }
  static int one(unsigned x){
    return __builtin_ctz(x);
  }
  Key seq(U64 o)const{
    Key x=keys[o>>1]-1;
    return (o&1)?rc(x):x;
  }
  U64 next(U64 o,int b)const{
    Key x=keys[o>>1]-1,y=rc(x);
    if(o&1)swap(x,y);
    x=((x<<2)|b)&mask;
    y=(y>>2)|(Key(3-b)<<(2*(k-1)));
    size_t p=lookup(min(x,y));
    return p==cap?U64(-1):U64(p)*2+(x>y);
  }
  bool edgeused(U64 o,int b)const{
    return used[o>>1]&((o&1)?(16<<(3-b)):(1<<b));
  }
  void useedge(U64 o,int b,U64 n){
    used[o>>1]|=(o&1)?(16<<(3-b)):(1<<b);
    Key x=keys[o>>1]-1;
    int c=(o&1)?(3-int(x&3)):int(x>>(2*(k-1)));
    used[n>>1]|=(n&1)?(1<<(3-c)):(16<<c);
  }
  string spell(U64 o)const{
    Key x=seq(o);
    string s(k,'A');
    for(int i=k-1;i>=0;i--){
      s[i]=dna(int(x&3));
      x>>=2;
    }
    return s;
  }
  struct Path{
    vector<U64> nodes;
    U64 end;
    double cov;
    string s;
  };
  Path path(U64 start,int b,int limit)const{
    Path p;
    p.end=next(start,b);
    p.cov=0;
    p.s+=dna(b);
    while(p.end!=U64(-1)&&degree(in(p.end))==1&&degree(out(p.end))==1&&int(p.nodes.size())<limit){
      p.nodes.push_back(p.end);
      p.cov+=count[p.end>>1];
      int c=one(out(p.end));
      p.end=next(p.end,c);
      p.s+=dna(c);
      if(p.end==start)break;
    }
    p.cov/=max<size_t>(1,p.nodes.size());
    return p;
  }
  size_t tips(int maxlen){
    vector<size_t> remove;
    for(size_t p=0;p<cap;p++)if(count[p])for(int rev=0;rev<2;rev++){
      U64 o=p*2+rev;
      if(in(o)||degree(out(o))!=1)continue;
      vector<size_t> nodes{
        p
      };
      double cov=count[p];
      U64 n=next(o,one(out(o)));
      while(n!=U64(-1)&&degree(in(n))==1&&degree(out(n))==1&&int(nodes.size())<=maxlen){
        nodes.push_back(n>>1);
        cov+=count[n>>1];
        n=next(n,one(out(n)));
      }
      if(n==U64(-1)||nodes.size()>size_t(maxlen)||degree(in(n))<2)continue;
      cov/=nodes.size();
      double other=count[n>>1];
      bool extra=getenv("SPRIG_STRONG_TIPS")&&((cov<=1.1&&other>=1.9)||(cov<=2.1&&other>=2*cov));
      if((nodes.size()<=size_t(k+8)&&cov<=max(2.1,other*0.35))||(cov<other*0.15)||extra)remove.insert(remove.end(),nodes.begin(),nodes.end());
    }
    size_t n=0;
    for(size_t p:remove)if(count[p]){
      count[p]=0;
      n++;
    }
    return n;
  }
  size_t bubbles(){
    vector<size_t> remove;
    for(size_t p=0;p<cap;p++)if(count[p])for(int rev=0;rev<2;rev++){
      U64 o=p*2+rev;
      unsigned outs=out(o);
      if(degree(outs)<2)continue;
      vector<Path> paths;
      for(int b=0;b<4;b++)if(outs>>b&1)paths.push_back(path(o,b,2*k+30));
      for(size_t i=0;i<paths.size();i++)for(size_t j=i+1;j<paths.size();j++){
        auto&a=paths[i];
        auto&b=paths[j];
        if(a.end!=b.end||a.end==o||a.nodes.empty()||b.nodes.empty()||a.nodes.size()!=b.nodes.size()||a.nodes.size()>size_t(2*k+20))continue;
        int diff=0;
        for(size_t z=0;z<a.s.size();z++)diff+=a.s[z]!=b.s[z];
        if(diff>3)continue;
        Key amin=~Key(0),bmin=~Key(0);
        for(auto n:a.nodes)amin=min(amin,keys[n>>1]);
        for(auto n:b.nodes)bmin=min(bmin,keys[n>>1]);
        bool awins=a.cov>b.cov||(a.cov==b.cov&&amin<bmin);
        auto&loser=awins?b:a;
        for(auto n:loser.nodes)remove.push_back(n>>1);
      }
    }
    size_t n=0;
    for(size_t p:remove)if(count[p]){
      count[p]=0;
      n++;
    }
    return n;
  }
  size_t superbubbles(int threads){
    vector<vector<size_t>> removals(threads);
    U64 found=0;
    #pragma omp parallel for schedule(dynamic,2048) num_threads(threads) reduction(+:found)
    for(size_t p=0;p<cap;p++)if(count[p])for(int rev=0;rev<2;rev++){
      U64 start=p*2+rev;
      if(degree(out(start))<2)continue;
      struct V{
        U64 o;
        int received=0,prev=-1,shortest=100000,longest=0;
        double cost=1e100;
        bool processed=false;
      };
      vector<V> v;
      v.reserve(256);
      unordered_map<U64,int> index;
      index.reserve(512);
      vector<int> ready;
      v.push_back({
        start,0,-1,0,0,0,false
      });
      index[start]=0;
      ready.push_back(0);
      int active=1,sink=-1;
      bool failed=false;
      while(!ready.empty()&&!failed){
        int a=ready.back();
        ready.pop_back();
        U64 o=v[a].o;
        if(!out(o)){
          failed=true;
          break;
        }
        v[a].processed=true;
        active--;
        unsigned outs=out(o);
        for(int b=0;b<4;b++)if(outs>>b&1){
          U64 n=next(o,b);
          if(n==start||n==U64(-1)){
            failed=true;
            break;
          }
          auto it=index.find(n);
          int j;
          if(it==index.end()){
            j=v.size();
            index[n]=j;
            v.push_back({
              n
            });
            active++;
          }
          else j=it->second;
          if(v[j].processed){
            failed=true;
            break;
          }
          v[j].received++;
          v[j].shortest=min(v[j].shortest,v[a].shortest+1);
          v[j].longest=max(v[j].longest,v[a].longest+1);
          double weight=log1p(1.0/(count[n>>1]+0.5))+1e-7*(keyhash(keys[n>>1])/18446744073709551616.0);
          double cost=v[a].cost+weight;
          if(cost<v[j].cost){
            v[j].cost=cost;
            v[j].prev=a;
          }
          if(v[j].received==degree(in(n)))ready.push_back(j);
          if(v.size()>size_t(6*k+150)||v[j].longest>4*k+100){
            failed=true;
            break;
          }
        }
        if(!failed&&active==1&&ready.size()==1){
          sink=ready.back();
          break;
        }
      }
      if(sink<0||failed||v[sink].longest-v[sink].shortest>12||v[sink].shortest<2)continue;
      vector<uint8_t> keep(v.size());
      int j=sink;
      while(j>=0){
        keep[j]=1;
        j=v[j].prev;
      }
      size_t nremove=0;
      for(size_t i=1;i<v.size();i++)if(!keep[i])nremove++;
      if(!nremove||nremove>size_t(3*k+80))continue;
      auto&remove=removals[omp_get_thread_num()];
      for(size_t i=1;i<v.size();i++)if(!keep[i])remove.push_back(v[i].o>>1);
      found++;
    }
    size_t n=0;
    for(auto&remove:removals)for(size_t p:remove)if(count[p]){
      count[p]=0;
      n++;
    }
    logmsg("Superbubbles resolved "+to_string(found));
    return n;
  }
  size_t weak(int threads){
    vector<vector<size_t>> removals(threads);
    #pragma omp parallel for schedule(dynamic,2048) num_threads(threads)
    for(size_t p=0;p<cap;p++)if(count[p])for(int rev=0;rev<2;rev++){
      U64 o=p*2+rev;
      unsigned outs=out(o);
      if(degree(outs)<2)continue;
      vector<Path> paths;
      double best=0;
      for(int b=0;b<4;b++)if(outs>>b&1){
        paths.push_back(path(o,b,3*k+50));
        auto&x=paths.back();
        double cov=x.nodes.empty()?count[x.end>>1]:x.cov;
        best=max(best,cov);
      }
      for(auto&x:paths)if(!x.nodes.empty()&&x.nodes.size()<size_t(3*k+50)&&x.cov<=2.1&&x.cov<best*0.4){
        auto&v=removals[omp_get_thread_num()];
        for(auto n:x.nodes)v.push_back(n>>1);
      }
    }
    size_t n=0;
    for(auto&v:removals)for(auto p:v)if(count[p]){
      count[p]=0;
      n++;
    }
    return n;
  }
  void clean(int threads){
    adj.resize(cap);
    edges(threads);
    if(getenv("SPRIG_SAFE_CARRY")){
      unsigned depth=getenv("SPRIG_SAFE_DEPTH")?stoul(getenv("SPRIG_SAFE_DEPTH")):10;
      risk.resize(cap);
      for(size_t p=0;p<cap;p++)if(count[p]>=depth)risk[p]=(degree(adj[p]&15)>1?1:0)|(degree(adj[p]>>4)>1?2:0);
    }
    for(int iter=0;iter<4;iter++){
      size_t t=tips(getenv("SPRIG_STRONG_TIPS")?max(180,2*k+30):2*k+30);
      if(t)edges(threads);
      size_t w=getenv("SPRIG_WEAK")?weak(threads):0;
      if(w)edges(threads);
      size_t b=getenv("SPRIG_SUPER")?superbubbles(threads):bubbles();
      if(b)edges(threads);
      logmsg("Clean "+to_string(iter)+": tip vertices "+to_string(t)+", weak vertices "+to_string(w)+", bubble vertices "+to_string(b));
      if(!t&&!w&&!b)break;
    }
  }
  vector<Contig> contigs(int minimum=500,bool carry=false){
    used.assign(cap,0);
    vector<Contig> contigs;
    auto walk=[&](U64 start,int b){
      string s=spell(start);
      vector<size_t> uncertain;
      U64 o=start;
      double cov=count[o>>1];
      size_t nodes=1;
      while(!edgeused(o,b)){
        U64 n=next(o,b);
        if(n==U64(-1))break;
        if(carry&&!risk.empty()){
          unsigned r=risk[o>>1];
          bool bad=(o&1)?(r&2):(r&1);
          if(bad)uncertain.push_back(s.size());
          r=risk[n>>1];
          bad=(n&1)?(r&1):(r&2);
          if(bad)uncertain.push_back(s.size()-k+1);
        }
        useedge(o,b,n);
        s+=dna(b);
        o=n;
        cov+=count[o>>1];
        nodes++;
        if(o==start||degree(in(o))!=1||degree(out(o))!=1)break;
        b=one(out(o));
      }
      if(!carry&&o==start&&degree(in(start))==1&&degree(out(start))==1&&s.size()>size_t(k))s.resize(s.size()-k);
      if(s.size()>=size_t(minimum)){
        string q;
        if(carry&&!uncertain.empty()){
          q.assign(s.size(),char(33+40));
          for(auto p:uncertain)if(p<q.size())q[p]='!';
        }
        contigs.push_back({
          move(s),cov/nodes,move(q)
        });
      }
    };
    for(int phase=0;phase<2;phase++)for(size_t p=0;p<cap;p++)if(count[p])for(int rev=0;rev<2;rev++){
      U64 o=p*2+rev;
      if(!phase&&degree(in(o))==1&&degree(out(o))==1)continue;
      unsigned outs=out(o);
      for(int b=0;b<4;b++)if((outs>>b&1)&&!edgeused(o,b))walk(o,b);
    }
    sort(contigs.begin(),contigs.end(),[](auto&a,auto&b){
      return a.seq.size()>b.seq.size();
    });
    return contigs;
  }

};
int main(int argc,char**argv){
  try{
    if(argc!=4)throw runtime_error("Usage: assembler manifest.tsv out.fa threads");
    int threads=stoi(argv[3]);
    if(threads<1||threads>1024)throw runtime_error("Invalid thread budget");
    omp_set_num_threads(threads);
    omp_set_dynamic(0);
    defaults();
    Reads reads=loadreads(argv[1],threads);
    bool automatic=!getenv("SPRIG_K")&&!getenv("SPRIG_MULTI")&&!getenv("SPRIG_KS");
    vector<int> ks{
      getenv("SPRIG_K")?stoi(getenv("SPRIG_K")):(automatic?21:31)
    };
    if(automatic){
      ks.push_back(61);
      if(double(reads.seq.size())/reads.size()>=220)ks.push_back(127);
    }
    if(getenv("SPRIG_MULTI"))ks.push_back(stoi(getenv("SPRIG_MULTI")));
    if(getenv("SPRIG_KS")){
      ks.clear();
      for(auto&s:split(getenv("SPRIG_KS"),','))ks.push_back(stoi(s));
    }
    for(int k:ks)if(k<15||k>127||k%2==0)throw runtime_error("k values must be odd and between 15 and 127");
    size_t original_reads=reads.size(),original_bases=reads.seq.size();
    vector<Contig> contigs;
    for(size_t pass=0;pass<ks.size();pass++){
      auto stage=[&](auto word){
        using Word=decltype(word);
        Graph<Word> graph;
        graph.setk(ks[pass]);
        bool last=pass+1==ks.size();
        if(getenv("SPRIG_MIN_COUNT"))graph.mincount=stoi(getenv("SPRIG_MIN_COUNT"));
        if(last&&getenv("SPRIG_LAST_MIN"))graph.mincount=stoi(getenv("SPRIG_LAST_MIN"));
        if(graph.mincount<1)throw runtime_error("Minimum k-mer count must be positive");
        logmsg("Building graph k="+to_string(graph.k));
        graph.make(reads,threads);
        if(automatic&&pass==0&&graph.low_fraction>0.30){
          ks.insert(ks.begin()+1,41);
          logmsg("Low-depth vertices exceed 30%; adding the intermediate k=41 graph");
        }
        if(getenv("SPRIG_RESCUE")||getenv("SPRIG_CORRECT")||!last)graph.correct(reads,threads);
        if((getenv("SPRIG_RESCUE")&&(pass==0||string(getenv("SPRIG_RESCUE"))=="all"))||(last&&getenv("SPRIG_LAST_RESCUE")))graph.rescue(reads,threads);
        if(last||!getenv("SPRIG_SKIP_CARRY")){
          graph.clean(threads);
          contigs=graph.contigs(last?500:ks[pass+1]+10,!last);
        }
        if(!last){
          reads.seq.resize(original_bases);
          reads.off.resize(original_reads+1);
          reads.paired.resize(original_reads);
          U64 carried=0;
          if(!getenv("SPRIG_SKIP_CARRY"))for(auto&c:contigs){
            string q=c.qual.empty()?string(c.seq.size(),char(33+40)):c.qual;
            size_t overlap=ks[pass+1]-1;
            for(size_t p=0;p<c.seq.size();){
              size_t n=min<size_t>(32768,c.seq.size()-p);
              string piece=c.seq.substr(p,n),quality=q.substr(p,n);
              reads.add(piece,quality);
              reads.add(piece,quality);
              if(p+n==c.seq.size())break;
              p+=n-overlap;
            }
            carried+=c.seq.size();
          }
          logmsg("Carrying "+to_string(contigs.size())+" unitigs, "+to_string(carried)+" bases into k="+to_string(ks[pass+1]));
          vector<Contig>().swap(contigs);
        }
      };
      if(ks[pass]<=63)stage(__uint128_t(0));
      else stage(WideKey());
    }
    vector<uint8_t>().swap(reads.seq);
    vector<U64>().swap(reads.off);
    if(contigs.empty())throw runtime_error("No contigs >=500 bases could be assembled");
    ofstream out(argv[2]);
    if(!out)throw runtime_error("Cannot write output FASTA");
    U64 total=0;
    for(size_t i=0;i<contigs.size();i++){
      const string& s=contigs[i].seq;
      double c=contigs[i].depth;
      total+=s.size();
      out<<">sprig_"<<i+1<<" length="<<s.size()<<" support="<<c<<'\n';
      for(size_t j=0;j<s.size();j+=80)out<<s.substr(j,80)<<'\n';
    }
    out.close();
    if(!out)throw runtime_error("Output write failed");
    logmsg("Wrote "+to_string(contigs.size())+" contigs, "+to_string(total)+" bases");
    return 0;
  }
  catch(const exception&e){
    cerr<<"sprig: "<<e.what()<<'\n';
    return 1;
  }
}
