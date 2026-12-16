(* Exact optional CAS backend. This file does not establish the
   Renegar complexity guarantee for Wolfram Resolve. *)
f = 0;
g = 0;
answer = Resolve[f == 0 && g > 0, Reals];
Which[TrueQ[answer], Print["KNOTTED"],
      TrueQ[Not[answer]], Print["UNKNOT"],
      True, Print["UNKNOWN: exact real feasibility did not finish"]];
