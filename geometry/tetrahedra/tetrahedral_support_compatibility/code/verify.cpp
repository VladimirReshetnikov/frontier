// Fixed-parameter entry point for the theorem theta = 1621/1000.
// The included core has identical proof code to the recorded source; only its
// main function is renamed and an explicit return 0 is supplied.
// This wrapper permits only a case range, never unaudited mathematical parameters.
// Build without -DNDEBUG: g++ -O3 -std=c++17 code/verify.cpp -o verify
#include "primary_core.inc"

namespace {
constexpr W en=4455, ed=65536;
constexpr W gap_n=1650*ed*ed*ed*ed-4950*en*ed*ed*ed
                 +5391*en*en*ed*ed-3510*en*en*en*ed
                 +1100*en*en*en*en;
static_assert(1000*gap_n>1621*825*ed*ed*ed*ed,
              "The strengthened depth gap must authorize the target");
static_assert(100*en<=7*ed && 1621*2500<=4107*1000);
static_assert(1000*W(3525)*3525*3525>27*W(1621)*1000*1000*1000);
bool parse_case(char* text,int& value) {
    if(!text || !*text) return false;
    char* end=nullptr;
    long n=std::strtol(text,&end,10);
    if(end==text || *end!='\0' || n<0 || n>125) return false;
    value=static_cast<int>(n);return true;
}
}

int main(int argc,char** argv) {
    char zero[]="0", all[]="125";
    int first=0,last=125;
    if(argc>3 || (argc>1&&!parse_case(argv[1],first)) ||
       (argc>2&&!parse_case(argv[2],last)) || first>=last) {
        std::fputs("Expected optional case range: 0 <= first < end <= 125\n",stderr);
        return 2;
    }
    char tn[]="1621",td[]="1000",dn[]="135527",dd[]="65536";
    char* fixed[]={argv[0],argc>1?argv[1]:zero,argc>2?argv[2]:all,tn,td,dn,dd};
    return recorded_parameterized_main(7,fixed);
}
