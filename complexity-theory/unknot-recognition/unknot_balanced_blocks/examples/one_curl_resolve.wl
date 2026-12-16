(* Exact optional CAS backend. This file does not establish the
   Renegar complexity guarantee for Wolfram Resolve. *)
ClearAll[x0,x1,x2,x3];
f = (1)+(-2*x3^2)+(1*x3^4)+(-2*x2^2)+(2*x2^2*x3^2)+(1*x2^4)+(-2*x1^2)+(2*x1^2*x3^2)+(2*x1^2*x2^2)+(1*x1^4)+(-2*x0^2)+(2*x0^2*x3^2)+(2*x0^2*x2^2)+(2*x0^2*x1^2)+(1*x0^4);
g = 0;
answer = Resolve[Exists[{x0,x1,x2,x3}, f == 0 && g > 0], Reals];
Which[TrueQ[answer], Print["KNOTTED"],
      TrueQ[Not[answer]], Print["UNKNOT"],
      True, Print["UNKNOWN: exact real feasibility did not finish"]];
