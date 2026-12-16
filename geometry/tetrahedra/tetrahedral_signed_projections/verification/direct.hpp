// Copositivity by covering the simplex with two simplices through
// the midpoint of an edge. A failed proof causes subdivision in M.
struct Form { Z a[7][7]{}; };
bool positive(const Form &H,int d=0){
  Z bad=1; int i=-1,j=-1;
  for(int e=0;e<7;e++){
    if(H.a[e][e]<=0)return false;
    for(int f=0;f<e;f++) if(H.a[e][f]<bad)bad=H.a[e][f],i=e,j=f;
  }
  if(i<0)return true;
  if(d>=10)return false;
  Z mid=(H.a[i][i]+2*H.a[i][j]+H.a[j][j])>>2;
  if(mid<=0)return false;
  for(int k:{i,j}){
    Form U=H;
    for(int e=0;e<7;e++) U.a[k][e]=U.a[e][k]=(H.a[i][e]+H.a[j][e])>>1;
    U.a[k][k]=mid;
    if(!positive(U,d+1))return false;
  }
  return true;
}
// D is the budget at a=s. The first six indices are edges,
// and the last index records the unused part of the budget.
bool direct_test(const Matrix &p,const F &det){
  F s=cubef(det),D=F{R}*s*s-F{9*Q};
  F P[6],C[4][6]{},r[4],g[4],T[4],G{-Q};
  for(int e=0;e<6;e++){
    int i=ei[e],j=ej[e];
    P[e]=p[i][j]*p[j][i];
    if(P[e].lo()<Q/8)return false;
    D=D+P[e];
    for(int l=0;l<4;l++)if(l!=i && l!=j)
      if((p[l][i]*p[i][j]+p[l][j]*p[j][i]-P[e]).lo()<0)return false;
  }
  if(D.lo()<Q/16)return false;
  // B bounds r_m times the largest possible incident sum S_m.
  Z B[4]{};
  for(int m=0;m<4;m++){
    T[m]=F{-Q};
    for(int i:other[m]){
      if(p[i][m].lo()<Q/5)return false;
      T[m]=T[m]+ratio(p[m][i],p[i][m]);
      C[m][edge[m][i]]=ratio(F{Q},p[i][m]);
    }
    if(T[m].lo()<Q/3)return false;
    r[m]=ratio(F{Q},T[m]);if(r[m].lo()<Q/12)return false;
    F w=cubef(r[m]);g[m]=w*w;
    G=G+g[m];
    F b=D*r[m];
    for(int i:other[m])B[m]=max(B[m],(b*C[m][edge[m][i]]).hi());
  }
  // The bound on k makes every simultaneous tilt admissible.
  Z top=Q;
  for(int m=0;m<4;m++)for(int i:other[m]){
    F x=T[m]*p[i][m]*(F{Q}+F{B[i]}*C[i][edge[m][i]]);
    top=max(top,x.hi());
  }
  F k{divq(Q,top)};
  F o=times(s*G,3)-F{3*Q};
  if(o.lo()<=0)return false;
  F gain=ratio(F{R+R0}*s*o,D)-times(G,3);
  if(gain.lo()<0 || k.b<=0)return false;
  F u[4],v[4],w[4];
  for(int m=0;m<4;m++){
    u[m]=times(k*s*g[m],2)-r[m];
    v[m]=k*r[m]+s*k*k*g[m]*F{Q/3+1};
    w[m]=times(k*g[m],2);
  }
  // Form the symmetric matrix entry by entry. The 1/3 in v is
  // rounded upward because the entire term is subtracted.
  F diag[7],lin[7],constpart=o-D*k;
  F D2=D*D;
  Form H;
  for(int e=0;e<7;e++){
    F l{},q{},b{};
    if(e<6){
      q=ratio(k,P[e]);
      for(int i:{ei[e],ej[e]}){
        l=l+u[i]*C[i][e]; b=b+w[i]*C[i][e];
        q=q-v[i]*C[i][e]*C[i][e];
      }
    }
    Z over=up(2*R,up(s.hi(),max(Z(0),q.hi())));
    F residual=gain-D*(b+F{over});
    // If the scale correction may be negative, pay its full cost.
    Z penalty=mul(min(Z(0),residual.lo()),ceildiv(up(s.hi(),R-R0),R));
    lin[e]=(D*l+F{penalty})*F{Q/2};
    diag[e]=constpart+times(lin[e],2)+D2*q;
    H.a[e][e]=diag[e].lo(); if(H.a[e][e]<=0)return false;
    for(int f=0;f<e;f++){
      F cross=constpart+lin[e]+lin[f];
      // Indices of opposite edges add up to five.
      if(e<6 && e+f!=5){
        int m=(ei[e]==ei[f]||ei[e]==ej[f])?ei[e]:ej[e];
        assert(m==ei[f]||m==ej[f]);
        cross=cross-D2*v[m]*C[m][e]*C[m][f];
      }
      H.a[e][f]=H.a[f][e]=cross.lo();
    }
  }
  return positive(H);
}
