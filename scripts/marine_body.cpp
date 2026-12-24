// Exploratory comparison with a marine tRNA-like family. No test on the
// interior of the loop. 77-base footprint with three stem constraints.
// Input must be one unwrapped Logan sequence line per FASTA record.
#include <iostream>
#include <string>
#include <algorithm>
#include <array>
namespace {
using std::string;
bool pairable[256][256];
int score(const string &s,int l,int r,int n) {
    int a=0;
    for(int k=0;k<n;k++)a+=pairable[(int)s[l+k]][(int)s[r+n-1-k]];
    return a;
}
void scan(const string &s,const string &name,char strand){
    const int n=s.size();
    for(int i=0;i+77<=n;i++) {
        const int t=i+57;
        if(s[t-1]!='G' || s[t]!='T'||s[t+1]!='T'||s[t+2]!='C'||
           (s[t+3]!='G'&&s[t+3]!='A')||s[t+4]!='A'||(s[t+6]!='C'&&s[t+6]!='T')||s[t+7]!='C') continue;
        const int a=score(s,i,i+69,7),c=score(s,i+26,i+41,5),d=score(s,i+52,i+64,5);
        const int gu=(s[i+2]=='G'&&s[i+73]=='T');
        if(a+c+d+gu < 16 || a<5 || c<4 || d<4)continue;
        string body=s.substr(i,77);
        if(body.find_first_not_of("ACGT")!=string::npos)continue;
        int left=std::max(0,i-500),right=std::min(n,i+77+500);
        std::cout << name << '\t' << n << '\t'<<strand<<'\t'<<(strand=='+'?i+1:n-i)
          <<'\t'<<a<<'\t'<<c<<'\t'<<d<<'\t'<<gu<<'\t'<<body.substr(31,10)<<'\t'
          <<body.substr(34,5)<<'\t'<<body<<'\t'<<i-left<<'\t'<<s.substr(left,right-left)<<'\n';
    }
}
}
int main() {
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    for(string x:{"GC","CG","AT","TA","GT","TG"})pairable[(int)x[0]][(int)x[1]]=true;
    string s,name;
    std::cout<<"contig\tlength\tstrand\tstart\tacceptor\tac_stem\tt_stem\tg3t70\tloop\tcentral5\tbody\toffset\tcontext\n";
    long long n=0,bp=0;
    while(getline(std::cin,s)) {
        if(s.empty())continue;
        if(s[0]=='>'){name=s.substr(1,s.find_first_of(" \t")-1);continue;}
        if(name.empty())return 2;
        ++n;bp+=s.size();
        scan(s,name,'+');
        std::reverse(s.begin(),s.end());
        for(char &x:s)x=x=='A'?'T':x=='C'?'G':x=='G'?'C':x=='T'?'A':'N';
        scan(s,name,'-');name.clear();
    }
    std::cerr << "records\tbases\n"<<n<<'\t'<<bp<<'\n';
    return !(n&&std::cin.eof());
}
