// Sensitivity analysis only. Track frequent alleles next to a selected tRNA
// footprint. Limit the search to one capsid-sized interval per direction.
// The resulting local strings are alignment coordinates. Paths through an
// unresolved branch are not claims about intact haplotypes or complete genes.
#define PILEUP_BRANCHES
#include "marker_pileup.cpp"
#include <cmath>

namespace {
struct State { string seq; double logscore; string label; };
void tracks(const string &marker, const string &name, char dir) {
    std::vector<State> active{{marker,0,"0"}};
    std::vector<Match> hits;
    int serial=0;
    for (int step=1;step<=span;++step) {
        std::map<string,State> next;
        for (auto &st:active) {
            const string &s=st.seq;
            auto q=s.substr(s.size()-std::min<size_t>(s.size(),levels[0]));
            hits.clear();
            query(q,false,hits);query(rc(q),true,hits);
            int n=0,depth=0;
            std::array<int,4> count{};
            for (int k:levels) {
                if (k>int(q.size())) continue;
                std::map<uint32_t,char> votes;
                for (auto [spot,m,c,off]:hits) if (m>=k) {
                    auto p=votes.emplace(spot,c);
                    if (!p.second && p.first->second!=c) p.first->second='N';
                }
                depth=k; n=votes.size();
                count.fill(0);
                for (auto [id,c]:votes) if(c!='N') ++count[encode[int(c)]];
                if (n>=3) break;
            }
            int ways=0;
            for (int c:count) ways+=(c>=3 && c*5>=n);
            if (!ways || step==span) {
                string dna=dir=='+'?s:rc(s);
                seq << '>' << name << '.' << dir << st.label << " n=" << n
                    << " last=" << step-1 << " log=" << st.logscore << '\n' << dna << '\n';
            }
            trace << name << '\t' << dir << '\t' << step << '\t' << st.label << '\t' << depth << '\t' << n;
            for (int c:count) trace << '\t' << c;
            trace << '\t' << ways;
            for (int i=0;i<4;i++) {
                if (count[i]<3 || count[i]*5<n || step==span) continue;
                auto label=ways==1?st.label:std::to_string(++serial);
                State cand{s+"ACGT"[i],st.logscore+std::log(double(count[i])/n),label};
                auto tag=cand.seq.substr(cand.seq.size()-std::min<size_t>(cand.seq.size(),levels[0]));
                auto it=next.find(tag);
                trace << '\t' << "ACGT"[i] << '=' << label;
                if(it!=next.end()) trace << '~' << it->second.label;
                if (it==next.end() || cand.logscore>it->second.logscore) next[tag]=cand;
            }
            trace << '\n';
        }
        active.clear();
        for (auto &p:next) active.push_back(std::move(p.second));
        if (active.empty()) break;
        if (active.size()>64) throw std::runtime_error("unresolvable marker");
    }
}
}
