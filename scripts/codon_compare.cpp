// Local protein-to-DNA alignment for an observational model comparison.
// The scoring routine never tests for TTACC or another particular word.
// It consumes 3 DNA bases per matched residue; skipping one or two arbitrary
// bases immediately before a residue costs F. Affine gaps consume one amino
// acid or three DNA bases per step. No biological interpretation of a skip
// (ribosomal slippage, missing codon, etc.) is assumed.
//
// Input: matrix file, then tab/space-delimited rows
// label protein codons_at_each_nt F comma_separated_0_based_site_starts
// codons_at_each_nt[j] is the standard-code amino acid at j:j+3.
// A '?' is a masked triplet and receives zero information score.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <set>

namespace {
using std::string;
int matrix[128][128];
constexpr int forbidden=-1000000,open_gap=11,extend_gap=1;

struct DP {
    int m,n,width;
    std::vector<int> h;
    std::vector<uint8_t> back;
    int score=0, imax=0,jmax=0;
    int H(int i,int j) const {return h[i*width+j];}
    DP(const string &p,const string &dna,int f,bool traceback):
        m(p.size()),n(dna.size()+2),width(n+1),h((m+1)*width,0),
        back(traceback?h.size():0,0) {
        std::vector<int> down(width,forbidden);
        for(int i=1;i<=m;i++){
            int across[3]={forbidden,forbidden,forbidden};
            const int *s=matrix[int(p[i-1])];
            for(int j=3;j<=n;j++){
                const int ix=i*width+j;
                const int aa=s[int(dna[j-3])];
                int da=down[j]-extend_gap, db=h[ix-width]-open_gap;
                down[j]=std::max(da,db);
                int ea=across[j%3]-extend_gap, eb=h[ix-3]-open_gap;
                across[j%3]=std::max(ea,eb);
                int best=h[ix-width-3]+aa;
                int move=3;
                if(j>=4 && h[ix-width-4]+aa-f>best){best=h[ix-width-4]+aa-f;move=4;}
                if(j>=5 && h[ix-width-5]+aa-f>best){best=h[ix-width-5]+aa-f;move=5;}
                if(down[j]>best){best=down[j];move=1;}
                if(across[j%3]>best){best=across[j%3];move=2;}
                if(best<=0){best=0;move=0;}
                h[ix]=best;
                if(traceback) back[ix]=move+8*(da>db)+16*(ea>eb);
                if(best>score){score=best;imax=i;jmax=j;}
            }
        }
    }
    void report(const string &label,const string &p,const string &dna,int f) const {
        int i=imax,j=jmax,mode=0,matches=0,stops=0,identities=0,skips=0;
        std::vector<string> events;
        string cigar;
        while(i>0 && j>=3) {
            uint8_t c=back[i*width+j];
            int a=mode?mode:c&7;
            if(a==0)break;
            if(a==1) {mode=(c&8)?1:0; --i;cigar+='D';}
            else if(a==2) {mode=(c&16)?2:0;j-=3;cigar+='I';}
            else {
                if(a>3) {
                    ++skips;
                    events.push_back(std::to_string(j-a)+":"+std::to_string(a-3)+":"+
                                     std::to_string(i-1)+":"+p[i-1]);
                }
                ++matches;
                stops+=(dna[j-3]=='*');
                identities+=(dna[j-3]==p[i-1]);
                j-=a;--i;mode=0;
                cigar+=char('0'+a);
            }
        }
        std::reverse(cigar.begin(),cigar.end());
        std::cout<<"A\t"<<label<<'\t'<<f<<'\t'<<score<<'\t'<<i<<'\t'<<imax<<'\t'<<j<<'\t'<<jmax
                 <<'\t'<<matches<<'\t'<<identities<<'\t'<<stops<<'\t'<<skips<<'\t';
        for(auto it=events.rbegin();it!=events.rend();it++) {
            if(it!=events.rbegin())std::cout<<',';
            std::cout<<*it;
        }
        std::cout<<'\t'<<cigar<<'\n';
    }
};

// Only flanking sequence informs this comparison. For each boundary b,
// compare omission of w DNA bases opposite r unknown amino acids. Alignment
// of remaining flanks has identical costs across models, including any
// additional frame changes. No cost or reward for the omitted block.
void flanks(const string &label,const string &p,int f,int b,const DP &l,const DP &r) {
    std::cout<<"B\t"<<label<<'\t'<<f<<'\t'<<b;
    for (auto block:std::array<std::array<int,2>,5>{{{3,1},{4,1},{5,1},{6,2},{5,2}}}) {
        int w=block[0], k=block[1];
        int score=forbidden,nties=0,balance=0;
        string residues;
        if(b>=0 && b+w<=l.n) {
            for(int i=0;i+k<=l.m;++i){
                int left=l.H(i,b), right=r.H(l.m-i-k,l.n-b-w);
                int s=left+right;
                if(s>score){nties=0;score=s;residues.clear();balance=0;}
                if(s==score){
                    ++nties;
                    balance=std::max(balance,std::min(left,right));
                    if(residues.find(p[i])==string::npos)residues+=p[i];
                }
            }
        }
        std::sort(residues.begin(),residues.end());
        std::cout<<'\t'<<score<<'\t'<<balance<<'\t'<<nties<<'\t'<<residues;
    }
    std::cout<<'\n';
}
}
int main(int argc,char **argv){
    if(argc!=2)throw std::runtime_error("expected BLOSUM matrix");
    std::ifstream in(argv[1]);
    char a,b;
    int s;
    while(in>>a>>b>>s)matrix[int(a)][int(b)]=s;
    if(matrix['W']['W']!=11 || matrix['A']['A']!=4)throw std::runtime_error("missing BLOSUM62");
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    string label,protein,dna,sites;
    int penalty;
    while(std::cin>>label>>protein>>dna>>penalty>>sites){
        DP fwd(protein,dna,penalty,true);
        fwd.report(label,protein,dna,penalty);
        if(sites=="-")continue;
        DP rev(string(protein.rbegin(),protein.rend()),string(dna.rbegin(),dna.rend()),penalty,false);
        std::istringstream x(sites);string s;
        while(std::getline(x,s,','))flanks(label,protein,penalty,std::stoi(s),fwd,rev);
    }
    if(!std::cin.eof())throw std::runtime_error("invalid input");
}
