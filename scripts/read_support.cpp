// Count observed DNA between fixed anchors in unassembled public reads.
// Input: vdb-dump -f tab -C READ,READ_LEN. Read mates are always separate.
// Manifest columns: ID, left flank, site, right flank (oriented DNA).
// With inset=0, allow 0..10 internal bases for a pentamer and 5..15 for a ten-base loop.
// A positive inset shifts each anchor outward and includes both intervening
// segments with the observed span. Output all anchor matches so ambiguous spans and two-mate support can be
// identified and collapsed per spot. No reference base is required inside.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using std::string;
constexpr int k = 12;
constexpr uint32_t mask = (1u << (2*k)) - 1;
std::array<uint8_t,256> encode;
std::array<char,256> complement;
struct Target {
    string label, left, right;
    int width;
    bool reverse;
};
int inset=0;
std::unordered_map<unsigned,std::vector<Target>> targets;
std::vector<uint64_t> present(1u << (2*k-6),0);

string rc(string s) {
    std::reverse(s.begin(),s.end());
    for (char &c:s) c = complement[static_cast<unsigned char>(c)];
    return s;
}

void add(const Target &r) {
    if (r.left.size()<k || r.right.size()<k || (r.width!=5 && r.width!=10))
        throw std::runtime_error("invalid target width or anchor");
    if ((r.left+r.right).find_first_not_of("ACGT")!=string::npos)
        throw std::runtime_error("ambiguous anchor");
    unsigned tag = 0;
    for (unsigned char c:r.left.substr(r.left.size()-k)) tag = (tag<<2) | encode[c];
    present[tag>>6] |= 1ull << (tag&63);
    targets[tag].push_back(r);
}

void scan(const char *s, int n, long long spot, int mate) {
    unsigned tag = 0;
    for (int i=0; i+k<n; ++i) {
        tag = ((tag << 2) | encode[static_cast<unsigned char>(s[i])]) & mask;
        if (!(present[tag>>6] & (1ull << (tag&63))) || i+1<k) continue;
        for (const Target &r:targets.at(tag)) {
            const int a = i+1;
            if (!std::equal(s+a-k,s+a,r.left.end()-k)) continue;
            int l = k;
            while (l < int(r.left.size()) && a>l && s[a-1-l]==r.left[r.left.size()-1-l]) ++l;
            for (int len = 2*inset+r.width-5; len<=2*inset+r.width+5; ++len) {
                int b = a+len;
                if (b+k>n) break;
                if (!std::equal(s+b,s+b+k,r.right.begin())) continue;
                int h = k;
                while (h<int(r.right.size()) && b+h<n && s[b+h]==r.right[h]) ++h;
                string observed(s+a,len);
                std::cout << r.label << '\t' << spot << '\t' << mate << '\t'
                          << (r.reverse ? '-' : '+') << '\t' << n << '\t'
                          << (r.reverse ? n-b : a) << '\t'
                          << (r.reverse ? h : l) << '\t' << (r.reverse ? l : h) << '\t'
                          << (r.reverse ? rc(observed) : observed) << '\n';
            }
        }
    }
}
}

int main(int argc, char **argv) {
    if (argc!=2 && argc!=3) throw std::runtime_error("usage: read_support targets.tsv [inset] < reads.tab");
    if (argc==3) inset=std::stoi(argv[2]);
    if (inset<0 || inset>20) throw std::runtime_error("out of range");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    complement.fill('N');
    for (int i=0;i<4;i++) {
        encode[int("ACGT"[i])] = i;
        complement[int("ACGT"[i])] = "TGCA"[i];
    }
    std::ifstream manifest(argv[1]);
    string label, left, ref, right;
    while (manifest>>label>>left>>ref>>right) {
        if (label=="id") continue;
        if (inset) {
            if (int(left.size())<inset+k || int(right.size())<inset+k)
                throw std::runtime_error("target too short for inset anchors");
            left.resize(left.size()-inset);
            right=right.substr(inset);
        }
        add({label,left,right,int(ref.size()),false});
        add({label,rc(right),rc(left),int(ref.size()),true});
    }
    if (!manifest.eof() || targets.empty()) throw std::runtime_error("missing target input");
    long long spot = 0, bp = 0;
    std::cout << "id\tspot\tmate\tstrand\tread_length\toffset\tleft_match\tright_match\tobserved\n";
    string line;
    while (std::getline(std::cin,line)) {
        auto tab = line.find('\t'), comma = line.find(',',tab);
        if (tab==string::npos || comma==string::npos) throw std::runtime_error("expected READ,READ_LEN");
        auto a=std::stoul(line.substr(tab+1,comma-tab-1)), b=std::stoul(line.substr(comma+1));
        if (a+b!=tab) throw std::runtime_error("mate length mismatch");
        ++spot; bp += tab;
        scan(line.c_str(),a,spot,1);
        scan(line.c_str()+a,b,spot,2);
    }
    if (!spot || !std::cin.eof()) throw std::runtime_error("no data or incomplete input");
    std::cerr << "spots\tbases\n" << spot << '\t' << bp << '\n';
}
