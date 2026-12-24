// Family-specific, anticodon-blind cloverleaf geometry screen.
// No condition uses a base INSIDE the tested anticodon loop.
// Reads FASTA or the two columns READ,READ_LEN from vdb-dump -f tab.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using std::string;
std::array<char, 256> complement;
bool paired[256][256];
long long nseq = 0, nbp = 0, spots = 0;

void initialize() {
    complement.fill('N');
    complement['G']='C'; complement['C']='G';
    complement['A']='T'; complement['T']='A';
    for (string p: {"GC", "CG", "AT", "TA", "GT", "TG"})
        paired[int(p[0])][int(p[1])] = true;
}

int pairs(const string &s, int a, int b, int len) {
    int total = 0;
    for (int j = 0; j < len; ++j)
        total += paired[int(s[a+j])][int(s[b+len-1-j])];
    return total;
}

// T-loop anchor p is the first T in TTC. G and C immediately bordering
// that loop are stem positions. A single departure is a sensitivity row.
inline int landmark(const char *p) {
    int d = (p[0] != 'T') + (p[1] != 'T') + (p[2] != 'C');
    if (d > 1) return d;
    return d + (p[-1] != 'G') + (p[3] != 'G' && p[3] != 'A')
        + (p[4] != 'A') + (p[6] != 'C' && p[6] != 'T') + (p[7] != 'C');
}

void examine(const string &id, int mate, const string &s, char strand, bool core_only) {
    const int n = int(s.size()), allowed = core_only ? 0 : 1;
    auto coord = [&](int i) { return strand == '+' ? i+1 : n-i; };
    for (int t = 44; t+20 <= n; ++t) {
        int lm = landmark(s.c_str()+t);
        if (lm > allowed) continue;
        const int tp = pairs(s, t-5, t+7, 5);
        if (lm + (5-tp) > allowed) continue;
        for (int var = 4; var <= 6; ++var) {
            if (lm + (5-tp) + (var!=5) > allowed) continue;
            const int right = t - 5 - var - 5;
            for (int len = 7; len <= 12; ++len) {
                const int ac = right - len - 5;
                if (ac < 18) continue;
                const int ap = pairs(s, ac, right, 5);
                const int failures = lm + (5-tp) + (var!=5) + (5-ap) + (s[ac-1]!='G');
                if (failures > allowed) continue;
                for (int prefix = 18; prefix <= std::min(ac,27); ++prefix) {
                    const int start = ac-prefix;
                    const bool out = prefix < 20 || prefix > 23;
                    if (failures + out > allowed) continue;
                    const int acc = pairs(s, start, t+12, 7);
                    if (acc < 5 || failures+out+(acc<6) > allowed) continue;
                    bool gg = false;
                    for (int k = start+9; k+1 < ac-1; ++k)
                        if (s[k]=='G' && s[k+1]=='G') gg = true;
                    if (failures+out+(acc<6)+(!gg) > allowed) continue;
                    // Require an unambiguous footprint, including discriminator.
                    const string body = s.substr(start, t+20-start);
                    if (body.find('N') != string::npos) continue;
                    string fail = lm ? "landmark" : tp<5 ? "T_stem" : var!=5 ? "variable" :
                        ap<5 ? "AC_stem" : s[ac-1]!='G' ? "preceding_G" :
                        out ? "prefix" : acc<6 ? "acceptor" : !gg ? "D_GG" : "core";
                    std::cout << id << '\t' << mate << '\t' << n << '\t' << strand << '\t'
                              << coord(start) << '\t' << coord(t+19) << '\t'
                              << coord(ac) << '\t' << coord(t) << '\t' << prefix << '\t'
                              << var << '\t' << acc << '\t' << ap << '\t' << tp << '\t'
                              << fail << '\t' << s.substr(ac+5,len) << '\t' << body << '\n';
                }
            }
        }
    }
}

void record(const string &id, int mate, string &s, bool core_only) {
    if (s.empty()) return;
    if (id.empty()) throw std::runtime_error("missing record ID");
    ++nseq;
    nbp += s.size();
    if (s.size() < 64) return;
    examine(id,mate,s,'+',core_only);
    std::reverse(s.begin(),s.end());
    for (char &c:s) c = complement[int(c)];
    examine(id,mate,s,'-',core_only);
}
}

int main(int argc, char **argv) {
    bool reads = false, core_only = false;
    for (int i=1;i<argc;++i) {
        if (string(argv[i]) == "--reads") reads = true;
        else if (string(argv[i]) == "--core-only") core_only = true;
        else throw std::runtime_error("expected --reads or --core-only");
    }
    initialize();
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    string line, seq, name;
    std::cout << "id\tmate\tn\tstrand\tstart\tend\tac\ttloop\tprefix\tvariable\tacceptor_pairs\tac_pairs\tt_pairs\tcriterion\tloop\tsequence\n";
    while (std::getline(std::cin,line)) {
        if (line.empty()) continue;
        if (reads) {
            auto tab = line.find('\t');
            auto comma = line.find(',',tab);
            if (tab == string::npos || comma == string::npos)
                throw std::runtime_error("expected paired READ and READ_LEN");
            auto a = std::stoul(line.substr(tab+1,comma-tab-1));
            auto b = std::stoul(line.substr(comma+1));
            if (a+b!=tab) throw std::runtime_error("unexpected mate lengths");
            name = std::to_string(++spots);
            seq.assign(line,0,a);
            record(name,1,seq,core_only);
            seq.assign(line,a,b);
            record(name,2,seq,core_only);
        } else if (line[0] == '>') {
            record(name,0,seq,core_only);
            seq.clear();
            name = line.substr(1, line.find_first_of(" \t\r")-1);
        } else {
            for (unsigned char c: line) {
                if (std::isspace(c)) continue;
                char b = std::toupper(c);
                seq.push_back(b=='U' ? 'T' : (b=='A'||b=='C'||b=='G'||b=='T') ? b : 'N');
            }
        }
    }
    if (!reads) record(name,0,seq,core_only);
    if (!nseq || !std::cin.eof()) throw std::runtime_error("incomplete input");
    std::cerr << "records\tbases\tspots\n" << nseq << '\t' << nbp << '\t' << spots << '\n';
}
