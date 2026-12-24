// Look for unmodified observed marine fragments. Index exact 11-mers
// each wholly outside a putative ten-base loop. No loop or site sequence
// enters the acceptance rule. Mates are never joined for this test.
#include <cstdint>
#include <map>
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <unordered_map>
#include <string>
namespace {
using std::string;
constexpr unsigned k=11;
constexpr unsigned mask=(1u<<(2*k))-1;
std::array<unsigned,256> encode;
std::array<char,256> complement;
struct Probe{string name,body;bool minus;};
struct Seed{int index,pos;};
struct Call{int mate,probe,offset,good,total;};
std::vector<uint64_t> present(1u<<(2*k-6),0);
std::vector<Probe> probes;
std::unordered_map<unsigned,std::vector<Seed>> seeds;
string rc(string s) {
    std::reverse(s.begin(),s.end());
    for(char &x:s)x=complement[(unsigned char)x];
    return s;
}
void add(const Probe&p){
    if(p.body.size()!=77 || p.body.find_first_not_of("ACGT")!=string::npos)throw std::runtime_error("invalid input");
    int lb=p.minus?36:31;
    for(int i=0;i+int(k)<=77;i++){
        if(i<lb+10 && i+int(k)>lb)continue;
        int key=0;
        for(int j=0;j<int(k);j++)key=(key<<2)+encode[(unsigned char)p.body[i+j]];
        present[key>>6]|=1ull<<(key&63);
        seeds[key].push_back({int(probes.size()),i});
    }
    probes.push_back(p);
}
void scan(const char *s,int n,int mate,std::vector<Call>& hits){
    unsigned key=0;
    for(int j=0;j<n;j++){
        key=((key<<2)|encode[(unsigned char)s[j]])&mask;
        if(!(present[key>>6]&(1ull<<(key&63)))||j+1<int(k))continue;
        for(auto t:seeds.at(key)){
            const Probe &p=probes[t.index];
            int i=j+1-int(k)-t.pos;
            int a=p.minus?36:31;
            // Span the entire central five bases. Require >=25 observed
            // outside the loop, >=76% identity there and an exact seed.
            int central=i+a+(p.minus?2:3);
            if(central<0 || central+5>n)continue;
            int lo=std::max(0,-i),hi=std::min(n-i,77);
            int total=std::max(0,a-lo)+std::max(0,hi-a-10);
            if(total<25)continue;
            if(!std::equal(s+j+1-k,s+j+1,p.body.begin()+t.pos))continue;
            int good=0;
            for(int q=lo;q<hi;q++)if((q<a || q>=a+10) && s[q+i]==p.body[q])++good;
            if(good*100<total*76)continue;
            int off=p.minus?n-i-77:i;
            Call x{mate,t.index,off,good,total};
            bool same=false;
            for(auto &y:hits)if(y.mate==mate && probes[y.probe].minus==p.minus && off==y.offset){
                if(good>y.good || (good==y.good&&t.index<y.probe))y=x;
                same=true;break;
            }
            if(!same)hits.push_back(x);
        }
    }
}
}
int main(int argc,char **argv){
    if(argc!=2)throw std::runtime_error("provide two-column TSV with ID and body");
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    complement.fill('N');
    for(int i=0;i<4;i++){encode[int("ACGT"[i])]=i;complement[int("ACGT"[i])]="TGCA"[i];}
    std::ifstream in(argv[1]);
    string name,b;
    while(in>>name>>b){add({name,b,false});add({name,rc(b),true});}
    if(!in.eof() || probes.empty())throw std::runtime_error("no probes");
    std::vector<Call> hits;
    long long n=0,bp=0;
    string s;
    std::cout<<"spot\tmate\tstrand\tstart0\tprobe\tmatched\ttotal\tm1\tm2\n";
    while(getline(std::cin,s)){
        auto tab=s.find('\t'),comma=s.find(',',tab);
        if(tab==string::npos||comma==string::npos)throw std::runtime_error("not paired");
        int a=std::stoi(s.substr(tab+1,comma-tab-1)),c=std::stoi(s.substr(comma+1));
        if(a+c!=int(tab))throw std::runtime_error("read length error");
        hits.clear();++n;bp+=tab;
        scan(s.data(),a,1,hits);scan(s.data()+a,c,2,hits);
        for(auto x:hits){
            const auto &p=probes[x.probe];
            std::cout<<n<<'\t'<<x.mate<<'\t'<<(p.minus?'-':'+')<<'\t'<<x.offset<<'\t'<<p.name<<'\t'
                     <<x.good<<'\t'<<x.total<<'\t'<<s.substr(0,a)<<'\t'<<s.substr(a,c)<<'\n';
        }
    }
    if(!std::cin.eof() || !n)throw std::runtime_error("input error");
    std::cerr<<"spots\tbases\n"<<n<<'\t'<<bp<<'\n';
}
