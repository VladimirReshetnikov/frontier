F shrink(F x,int d){
  assert(x.r==0);
  x.b=(x.b>>d)-5;
  for(auto &g:x.g)g>>=d;
  return x;
}
// Copositivity by covering the simplex with two simplices through
// the midpoint of an edge. A failed proof causes subdivision in M.
struct Form { F a[7][7]{}; };
bool positive(const Form &H,int d=0){
  Z bad=1; int i=-1,j=-1;
  for(int e=0;e<7;e++){
    if(H.a[e][e].lo()<=0)return false;
    for(int f=0;f<e;f++) if(H.a[e][f].lo()<bad)bad=H.a[e][f].lo(),i=e,j=f;
  }
  if(i<0)return true;
  if(d>=13)return false;
  F mid=shrink(H.a[i][i]+times(H.a[i][j],2)+H.a[j][j],2);
  if(mid.lo()<=0)return false;
  for(int k:{i,j}){
    Form U=H;
    for(int e=0;e<7;e++) U.a[k][e]=U.a[e][k]=shrink(H.a[i][e]+H.a[j][e],1);
    U.a[k][k]=mid;
    if(!positive(U,d+1))return false;
  }
  return true;
}
// D is the budget at a=s. The first six indices are edges,
// and the last index records the unused part of the budget.
bool direct_test(const Matrix &p,const F &det,Z beta=0){
  F s=cubef(det); if(beta)s=ratio(s,F{Q+beta}); F D=F{R}*s*s-F{9*Q};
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

  }
  F o=times(s*G,3)-F{3*Q};
  if(o.lo()<=0)return false;
  F gain=ratio(F{R+R0}*s*o,D)-times(G,3);
  if(gain.lo()<0)return false;
  Z invcap=max(5*Q/4,(ratio(D,o)).hi()+Q/50);
  // k[e] works up to mass 1/2. alt[e] also works at full mass.
  Z k[7]{}, alt[6]{},aa[6],bb[6],cc[6]{};
  for(int e=0;e<6;e++){
    int m=ei[e],i=ej[e];
    Z a=invcap,b=0;
    // Outer tetrahedron bound for zeta, in addition to zeta <= D.
    Z cap=D.hi();
    if(P[e].lo()<Q*8/10)for(int j:other[m])for(int l:other[i]){
      Z h=0;
      for(int x:{m,i})h=max(h,(times(s*(x==m?p[m][i]:p[i][m]),3)+P[e]-p[m][i]*p[j][m]-p[i][m]*p[l][i]).hi());
      cap=min(cap,h);
    }
    for(int t=0;t<2;t++){
      a=max(a,(T[m]*p[i][m]).hi());
      F weight=T[m]*C[i][e]-C[m][e];
      cc[e]=max(cc[e],up(min(cap,D.hi()),max(Z(0),weight.hi())));
      b=max(b,(D*weight).hi());
      swap(i,m);
    }
    k[e]=divq(Q,max(a,min(cc[e],(b+1)/2)));
    aa[e]=a;bb[e]=b;alt[e]=divq(Q,max(a,min(cc[e],b)));
    if(alt[e]<=0)return false;
    k[6]=max(k[6],k[e]);
  }
  Z limits[6][2], U[4][6]{};
  for(int e=0;e<6;e++){
    int m=ei[e],i=ej[e];
    for(int t=0;t<2;t++){
      limits[e][t]=(T[m]*p[i][m]).hi();
      U[m][e]=(C[m][e]*D).hi();swap(m,i);
    }
  }
  // Improve the admissible coefficients monotonically. For the row m
  // of edge e, try each of its two other edges f separately.
  auto fix=[&](){
    Z proposed[6];copy(k,k+6,proposed);
    Z low=*min_element(k,k+6);
    for(int e=0;e<6;e++)k[e]=low;
    for(int pass=0;pass<4;pass++)for(int e=0;e<6;e++){
      int m=ei[e],i=ej[e]; Z a=proposed[e];
      for(int t=0;t<2;t++){
        for(int v:other[m])if(v!=i){
          int f=edge[m][v]; Z u=U[m][f];
          a=min(a,divq(Q+mul(k[f],u),limits[e][t]+u));
        }
        swap(m,i);
      }
      k[e]=max(k[e],a);
    }
    for(int e=0;e<6;e++){
      int m=ei[e],i=ej[e];
      assert(k[e]>0 && k[e]<=proposed[e]);
      for(int t=0;t<2;t++){
        for(int v:other[m])if(v!=i){
          int f=edge[m][v];
          assert(W(k[e])*limits[e][t]+W(max(Z(0),k[e]-k[f]))*U[m][f]<=W(Q)*Q);
        }
        swap(m,i);
      }
    }
    k[6]=*max_element(k,k+6);
  };
  const F a{1752*Q/889}, b{24624*Q/112903+1};
  // a rounds the positive linear Hermite coefficient down.
  // b rounds the subtracted quadratic coefficient up.
  F D2=D*D;
  F lin[7],gradients[7],diag[7];
  Form H;
  auto row=[&](int e){
    F l{-k[e]},q{},grad{},ke{k[e]};
    if(e<6){
      q=ratio(ke,P[e]);
      for(int m:{ei[e],ej[e]}){
        F h=a*ke*g[m];
        l=l+(s*h-r[m])*C[m][e];grad=grad+h*C[m][e];
        q=q-(ke*r[m]+s*b*g[m]*ke*ke)*C[m][e]*C[m][e];
      }
    }
    gradients[e]=grad;
    Z over=max((F{2*R}*s*q).hi(),(F{R+R0}*s*q).hi());
    F residual=gain-D*(grad+F{over});
    Z penalty=mul(min(Z(0),residual.lo()),ceildiv(up(s.hi(),R-R0),R));
    lin[e]=(D*l)*F{Q/2};
    diag[e]=o+times(lin[e],2)+D2*q+F{penalty};
    H.a[e][e]=diag[e].low();
  };
  // Off-diagonal q is nonpositive. The lower endpoint R+R0
  // in the scale factor gives an upper bound on its product.
  auto cross=[&](int e,int f){
      F z=o+lin[e]+lin[f],q{};
      if(e<6 && f<6 && e+f!=5){
        int m=(ei[e]==ei[f]||ei[e]==ej[f])?ei[e]:ej[e];
        assert(m==ei[f]||m==ej[f]);
        F v=r[m]*F{k[e]+k[f]}*F{Q/2}+s*b*g[m]*F{k[e]}*F{k[f]};
        q=q-v*C[m][e]*C[m][f];
      }
      F residual=gain-D*((gradients[e]+gradients[f])*F{Q/2}+F{R+R0}*s*q);
      Z penalty=mul(min(Z(0),residual.lo()),ceildiv(up(s.hi(),R-R0),R));
      H.a[e][f]=H.a[f][e]=(z+D2*q).low()+F{penalty};
  };
  Z base[7];copy(k,k+7,base);fix();
  auto fill=[&](){
    for(int e=0;e<7;e++){
      row(e);for(int f=0;f<e;f++)cross(e,f);
    }
  };
  fill();if(!positive(H))return false;
  // Only one edge can exceed half the available mass.
  // Pull back to pi=(h/8)*unit_e+(1-h/8)*rho on each strip.
  for(int e=0;e<6;e++)if(alt[e]!=base[e]){
    for(int h=4;h<8;h++){
      copy(base,base+7,k);
      k[e]=divq(Q,max(aa[e],min(cc[e],(bb[e]*(h+1)+7)/8)));
      if(k[e]==base[e])continue;
      fix();fill();
      Form restrictH;
      for(int i=0;i<7;i++)for(int j=0;j<=i;j++)
        restrictH.a[i][j]=restrictH.a[j][i]=shrink(times(H.a[i][j],(8-h)*(8-h))+times(H.a[e][i]+H.a[e][j],h*(8-h))+times(H.a[e][e],h*h),6);
      if(!positive(restrictH))return false;
    }
  }
  return true;
}
