#include <algorithm>
#include <cstdint>
#include <iostream>
int main() {
 std::int64_t n=0; int cap=0, B=80;
 for(int d=2;d<=B;d++)for(int c=1;c<d;c++)
  for(int b=2;b<=B;b++)for(int a=1;a<b;a++){
   int q=-30838+2253*a+7677*b+2001*c+7222*d;
   int g=q>=0?q/454:-((-q+453)/454), floor=std::max(b+1,321-d);
   if(g>=floor){n+=g-floor+1;cap=std::max(cap,g+d);}
  }
 std::cout<<n<<" "<<cap<<"\n";
}
