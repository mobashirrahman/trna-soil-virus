// Descriptive screen for successive occurrences of the same word in the
// register obtained by counting each occurrence as one residue. No peptide
// assignment, start requirement, capsid annotation or tRNA call is made.
// Input FASTA on stdin. Output a frequency table and selected coordinates.
#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
const int span = 2500;  // separation between first and last starts, exclusive
const std::string bases = "ACGT";
const int nwords = 18;
using Counts = std::array<std::map<int, long long>, nwords>;

std::string word(int k) {
    if (k == 16) return "TTACG";
    if (k == 17) return "TTAGC";
    return std::string(1, bases[k / 4]) + bases[k % 4] + "ACC";
}

int classify(const char *p) {
    if (p[2] != 'A') return -1;
    if (p[3] == 'C' && p[4] == 'C') {
        auto x = bases.find(p[0]), y = bases.find(p[1]);
        if (x != std::string::npos && y != std::string::npos)
            return 4 * x + y;
    } else if (p[0] == 'T' && p[1] == 'T') {
        if (p[3] == 'C' && p[4] == 'G') return 16;
        if (p[3] == 'G' && p[4] == 'C') return 17;
    }
    return -1;
}

char complement(char c) {
    switch(c) {
        case 'A': return 'T';
        case 'T': return 'A';
        case 'C': return 'G';
        case 'G': return 'C';
        default: return 'N';
    }
}

bool stop(const char *p) {
    return (p[0] == 'T' && ((p[1] == 'A' && (p[2] == 'G' || p[2] == 'A'))
                          || (p[1] == 'G' && p[2] == 'A')))
           || p[0] == 'N' || p[1] == 'N' || p[2] == 'N';
}

// For each possible initial site, walk by triplets until encountering
// the same word, a stop, ambiguity, or the end of the search interval.
// A matched word takes precedence over a stop in its first triplet for
// the control TAAxx. A chain with k sites also yields nested subchains.
void scan(const std::string &name, const std::string &s, char strand,
          Counts &counts, std::ostream &coordinates) {
    const int n = static_cast<int>(s.size());
    const char *seq = s.c_str();
    std::vector<int> positions;
    for (int i = 0; i + 5 <= n; ++i) {
        int k = classify(seq + i);
        if (k < 0) continue;
        positions.clear();
        positions.push_back(i);
        const int right = std::min(n - 4, i + span);
        for (int j = i + 5; j < right;) {
            if (seq[j+2] == 'A' && std::equal(seq+i, seq+i+5, seq+j)) {
                positions.push_back(j);
                j += 5;
            } else if (stop(seq+j)) {
                break;
            } else {
                j += 3;
            }
        }
        auto length = positions.size();
        counts[k][length]++;
        if (length >= 7 || (k >= 15 && length >= 4)) {
            coordinates << name << '\t' << n << '\t' << strand << '\t'
                        << word(k) << '\t' << length << '\t'
                        << positions.back() - i + 5 << '\t';
            for (std::size_t z = 0; z < length; ++z) {
                if (z) coordinates << ',';
                coordinates << (strand == '+' ? positions[z]+1 : n-positions[z]);
            }
            coordinates << '\n';
        }
    }
}
}

int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "usage: site_chains coordinates.tsv < input.fna > counts.tsv\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::ofstream coords(argv[1]);
    coords.exceptions(std::ios_base::badbit | std::ios_base::failbit);
    coords << "contig\tlength\tstrand\tword\tn_sites\tspan_bp\tstarts_1based\n";
    Counts counts;
    std::string line, s, name;
    long long n = 0, bp = 0;
    auto flush = [&]() {
        if (s.empty()) return;
        if (name.empty()) throw std::runtime_error("missing record ID");
        ++n;
        bp += s.size();
        scan(name, s, '+', counts, coords);
        std::reverse(s.begin(), s.end());
        std::transform(s.begin(), s.end(), s.begin(), complement);
        scan(name, s, '-', counts, coords);
        s.clear();
    };
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            flush();
            name = line.substr(1, line.find_first_of(" \t\r")-1);
        } else {
            for (unsigned char ch: line) {
                if (std::isspace(ch)) continue;
                char b = std::toupper(ch);
                s.push_back(b == 'U' ? 'T' : (bases.find(b) == std::string::npos ? 'N' : b));
            }
        }
    }
    flush();
    if (n == 0 || !std::cin.eof()) throw std::runtime_error("missing or incomplete input");
    std::cout << "contigs\tbp\tword\tn_sites\tstarts\n";
    for (int k = 0; k < nwords; ++k)
        for (auto item: counts[k])
            std::cout << n << '\t' << bp << '\t' << word(k) << '\t'
                      << item.first << '\t' << item.second << '\n';
}
