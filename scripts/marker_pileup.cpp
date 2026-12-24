// Short, local observational pileups around soil tRNA markers.
// Only the two immediately adjacent capsid-sized intervals are examined.
// Inputs: 1) marker label and observed natural footprint per line, 2) number
// of paired spots, 3) output prefix. On stdin, vdb-dump READ,READ_LEN.
// Stops at ambiguous or thin coverage. This is not a phasing method.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using std::string;
namespace {
constexpr int span=1400, stride=32, tag_size=13, maxlen=180;
constexpr int ntags=(maxlen-tag_size)/stride+1;
constexpr int levels[]={101,81,61,51};
std::array<uint8_t,256> encode;
std::array<char,256> complement;
struct Read {
    char bases[maxlen];
    uint8_t len;
    uint32_t next[ntags];
};
std::unique_ptr<Read[]> reads;
std::vector<uint32_t> head(1u<<(2*tag_size),0);
uint32_t count=0;

string rc(string s) {
    std::reverse(s.begin(),s.end());
    for (char &c:s) c=complement[static_cast<unsigned char>(c)];
    return s;
}
unsigned key(const char *p) {
    uint32_t t=0;
    for (int j=0;j<tag_size;j++) t=(t<<2)|(encode[static_cast<unsigned char>(p[j])]&3);
    return t;
}
void insert(const char *s, int n) {
    if (n>maxlen || n<0) throw std::runtime_error("read length outside scope");
    Read &r=reads[count++];
    std::memcpy(r.bases,s,n); r.len=n;
    for (int i=0;i*stride+tag_size<=n;i++) {
        unsigned t=key(s+i*stride);
        r.next[i]=head[t];
        head[t]=count*ntags+i;
    }
}
// The first stride boundary in each full 51-base window is exactly
// one of the 32 offsets tested. Verify all 51 bases, then measure how
// far upstream exact agreement continues. Require a next observed base.
using Match=std::tuple<uint32_t,int,char,int>;
void query(const string &q,bool reverse,std::vector<Match> &hits) {
    const int n=q.size(), w=51;
    const char *part=q.data()+(reverse?0:n-w);
    for (int shift=0;shift<stride;shift++) {
        uint32_t node=head[key(part+shift)];
        while (node) {
            uint32_t id=node/ntags-1, col=node%ntags;
            const Read &r=reads[id]; node=r.next[col];
            int a=int(col)*stride-shift, b=a+w;
            if (a<int(reverse) || b+int(!reverse)>r.len ||
                std::memcmp(r.bases+a,part,w)!=0) continue;
            int k=w;
            if (reverse) {
                while (k<n && a+k<r.len && r.bases[a+k]==q[k]) k++;
            } else {
                while (k<n && b-k>0 && r.bases[b-k-1]==q[n-k-1]) k++;
            }
            char base=reverse?complement[static_cast<unsigned char>(r.bases[a-1])]:r.bases[b];
            if (encode[static_cast<unsigned char>(base)]>3) continue;
            hits.emplace_back(id/2+1,k,base,reverse?r.len-a:b);
        }
    }
}
std::ofstream trace,seq;
#ifdef PILEUP_BRANCHES
void tracks(const string &,const string &,char);
#else
string side(string label,string marker,char dir) {
    string s=marker;
    std::vector<Match> hits;
    for (int x=1;x<=span;x++) {
        auto q=s.substr(s.size()-std::min<size_t>(s.size(),levels[0]));
        hits.clear();
        query(q,false,hits); query(rc(q),true,hits);
        int n=0,mode=0,depth=0,conflict=0;
        std::array<int,4> freqs{};
        for (int k:levels) {
            if (k>int(q.size())) continue;
            std::map<unsigned,char> votes;
            for (auto [spot,m,c,off]:hits) if (m>=k) {
                auto p=votes.emplace(spot,c);
                if (!p.second && p.first->second!=c) p.first->second='N';
            }
            freqs.fill(0); depth=k; n=0; conflict=0;
            for (auto [id,c]:votes) {
                if (c=='N') { conflict++; continue; }
                ++freqs[encode[static_cast<unsigned char>(c)]]; ++n;
            }
            mode=std::max_element(freqs.begin(),freqs.end())-freqs.begin();
            if (n>=3) break;
        }
        const bool ok=n>=3 && 5*freqs[mode]>=4*(n+conflict);
        trace << label << '\t' << dir << '\t' << x << '\t' << depth;
        for (int c:freqs) trace << '\t' << c;
        trace << '\t' << conflict << '\t' << (ok?"ACGT"[mode]:'.') << '\n';
        if (!ok) break;
        s+="ACGT"[mode];
    }
    return s.substr(marker.size());
}
#endif
}
int main(int argc,char **argv) {
    if (argc!=4) throw std::runtime_error("markers.tsv expected_spots output_prefix");
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    encode.fill(9);complement.fill('N');
    // Ambiguous tags can share a bucket but cannot pass exact comparison.
    for (int i=0;i<4;i++) {
        encode[int("ACGT"[i])]=i;
        complement[int("ACGT"[i])]="TGCA"[i];
    }
    auto expected=std::stoull(argv[2]);
    if (expected==0 || expected>300000000) throw std::runtime_error("unexpected spot count");
    reads.reset(new Read[2*expected]);
    std::ifstream in(argv[1]);
    if (!in) throw std::runtime_error("missing markers");
    string line;
    while (std::getline(std::cin,line)) {
        auto t=line.find('\t'),c=line.find(',',t);
        if (t==string::npos || c==string::npos || count>=expected*2)
            throw std::runtime_error("expected tab-separated READ,READ_LEN");
        auto a=std::stoul(line.substr(t+1,c-t-1)), b=std::stoul(line.substr(c+1));
        if (a+b!=t) throw std::runtime_error("mate length mismatch");
        insert(line.data(),a);insert(line.data()+a,b);
    }
    if (count!=expected*2 || !std::cin.eof()) throw std::runtime_error("incomplete input");
    trace.exceptions(std::ios::failbit|std::ios::badbit);
    seq.exceptions(std::ios::failbit|std::ios::badbit);
#ifdef PILEUP_BRANCHES
    trace.open(string(argv[3])+".branches.tsv");seq.open(string(argv[3])+".paths.fa");
    trace << "marker\tdirection\tstep\ttrack\toverlap\tspots\tA\tC\tG\tT\tways\tbranches...\n";
#else
    trace.open(string(argv[3])+".pileup.tsv");seq.open(string(argv[3])+".fa");
    trace << "marker\tdirection\tstep\toverlap\tA\tC\tG\tT\tconflict\tcall\n";
#endif
    string label,marker;
    while (in>>label>>marker) {
        if (marker.size()<68 || marker.size()>75 ||
            marker.find_first_not_of("ACGT")!=string::npos)
            throw std::runtime_error("expected observed soil tRNA footprint");
#ifdef PILEUP_BRANCHES
        tracks(marker,label,'+'); tracks(rc(marker),label,'-');
#else
        string left=rc(side(label,rc(marker),'-')),right=side(label,marker,'+');
        seq << '>' << label << " left=" << left.size() << " right=" << right.size()
            << '\n' << left << marker << right << '\n';
        std::cerr << label << '\t' << left.size() << '\t' << right.size() << '\n';
#endif
    }
    trace.close();seq.close();
}
