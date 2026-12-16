#include <cassert>
#include <cstdint>
#include <iostream>
int main(){
 for (bool upper:{false,true}){
  int B=upper?128:160, cap=0;
  int64_t count=0, prefixes=0;
  for(int d=4;d<=B;++d)for(int c=3;c<d;++c)for(int b=2;b<c;++b)for(int a=1;a<b;++a){
   // The strict weighted inequality leaves e no larger than T.
   int T=upper?(-54409+279*a+2730*b+3624*c+11736*d)/1352:
                d+(-43131+58*(d-c)+2283*(d-b)+3624*(d-a)+10384*d)/3097;
   // With negative numerator, truncation toward zero may overstate T
   // by one, but only when T <= d <= 160, outside this finite scan.
   if(T>320){count+=T-320;++prefixes;if(T>cap)cap=T;}
  }
  assert(count==(upper?9091869276LL:10216042987LL));
  assert(prefixes==(upper?10637838LL:25810455LL));
  assert(cap==(upper?1691:988));
  std::cout<<(upper?"upper ":"lower ")<<count<<" "<<prefixes<<" "<<cap<<"\n";
 }
}
