"""Optional illustration of one centered box. Does not edit the verifier."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run

base = Path(__file__).resolve().parent
src = (base / "verify.cpp").read_text()
area = (base / "area.hpp").read_text()
location = "    if(greedy(finalsc,lim)>0)"
assert area.count(location) == 1
trace = r"""
    printf("%7d %7d %11.8f %11.8f %11.8f %11.8f %11.8f %11.8f %11.8f\n",
       part+1,it+1,b*1./Q,rho*1./Q,*max_element(sig,sig+6)*1./Q,
       *min_element(lift,lift+6)*1./Q,*min_element(fee,fee+6)*1./Q,
       *min_element(agg.lo,agg.lo+6)*1./Q,greedy(finalsc,lim)*1./Q);
"""
driver = r"""
int main(){
  init();
  R=Rtarget;
  R3=mul(mul(R,R)+1,R)+1;
  Z h=Q/512;
  Box box={{Q,0,0,0,0},{h,h,h,h,h}};
  puts("  Piece Attempt     upper t         rho     max cap    min lift     min fee    baseline     average");
  int result=test(box);
  printf("Test %d\n",result);
  assert(result==8);
}
"""
with TemporaryDirectory() as path:
    d = Path(path)
    (d / "area.hpp").write_text(area.replace(location, trace+location))
    (d / "example.cpp").write_text(src[:src.index("int main()")]+driver)
    run(["g++", "-std=c++17", "-O1", "-fsanitize=signed-integer-overflow,shift,float-cast-overflow",
         "-fno-sanitize-recover=all", "example.cpp", "-o", "example"], cwd=d, check=True)
    run([str(d/"example")], cwd=d, check=True)
