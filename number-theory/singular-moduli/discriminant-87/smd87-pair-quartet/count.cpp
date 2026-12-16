#include <algorithm>
#include <cstdint>
#include <iostream>
int main(){
 int cap=0;
 std::int64_t n=0;
 for(int d=3;d<=64;d++)for(int c=2;c<d;c++)
  for(int b=1;b<c;b++)for(int a=1;a<=64;a++){
   int q=-37682+5869*a+587*b+3163*c+9030*d;
   int end=q>=0?q/252:-((-q+251)/252), start=std::max(a+1,321-d);
   if(end>=start){cap=std::max(cap,end+d);n+=end-start+1;}
  }
 std::cout<<n<<" "<<cap<<"\n";
}
