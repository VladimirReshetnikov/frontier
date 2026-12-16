"""Command-line small-instance driver. See README.md for the JSON format."""
import argparse
import json
from model import solve, brute


def run(data, independent=False, check=False):
    n, k, X = data["n"], data["k"], set(data["X"])
    if not 0 <= k <= n or not X.issubset(range(n)):
        raise ValueError("invalid budget or X")
    W = {}
    for item in data["edges"]:
        a,b = item[:2]
        if not 0<=a<b<n or (a,b) in W or len(item) not in (2,6):
            raise ValueError("use distinct, ordered edges [u,v] or [u,v,w00,w01,w10,w11]")
        f = item[2:] if len(item)==6 else [1]*4
        W[a,b] = [[0 if independent else f[0],f[1]],[f[2],f[3]]]
    E = list(W)
    w = data.get("weights",[1]*n)
    if len(w)!=n or not all(type(x) is int or
                           (isinstance(x,list) and len(x)==2 and all(type(y) is int for y in x))
                           for x in w):
        raise ValueError("supply n integer deletion weights or n pairs of integers")
    if not all(type(x) is int for t in W.values() for row in t for x in row):
        raise ValueError("edge weights must be integers")
    d = data.get("d",2)
    if not isinstance(d,int) or d<2:
        raise ValueError("d must be an integer of at least two")
    a = solve(n,E,X,k,w,W,d)
    if check:
        direct = brute(n,E,k,w,W)
        if direct!=a:
            raise AssertionError((direct,a))
    return a


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input")
    ap.add_argument("--check",action="store_true",help="also enumerate all 2^n original assignments")
    ap.add_argument("--independent",action="store_true",help="set all 00 edge entries to zero")
    args = ap.parse_args()
    with open(args.input,encoding="utf-8") as f:
        data = json.load(f)
    print(json.dumps(run(data,args.independent,args.check)))

