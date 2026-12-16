// Endpoint inequalities for enclosing tetrahedra. Adapted from area.hpp in
// Projected areas and the volume of enclosing tetrahedra. Read after the fixed-point
// arithmetic and the definitions of Mat3, Star and the tilt parameter.
// Flag stores the contribution to a single translated inequality.
// Total sums flags with equal row sums. Curve holds uniform lower scores.
// The valid array encloses both signs of the three gradient components.
struct Flag {
  F H, a[3], Y; Vec wc; Mat3 mm;
  Vec grad, da[3];
  Z k2, rel, yn;
};
struct Total {
  F H{}, a[6]{};
  Vec grad{}, da[6]{};
  Z k2=0, rel=0;
  void add(int m,const Flag &f, const F &w) {
    H=H+f.H*w;
    for(int k=0;k<3;++k) grad[k]=grad[k]+f.grad[k]*w;
    k2+=up(f.k2,w.hi());rel=max(rel,f.rel);
    for(int j=0;j<3;++j){
      int e=edge[m][m^(j+1)];
      a[e]=a[e]+f.a[j]*w;
      for(int k=0;k<3;++k) da[e][k]=da[e][k]+f.da[j][k]*w;
    }
  }
  void add(int m, const Flag &f,int w) {
    if(!w)return;
    H=H+times(f.H,w);
    for(int k=0;k<3;++k) grad[k]=grad[k]+times(f.grad[k],w);
    k2+=f.k2*w;rel=max(rel,f.rel);
    for(int j=0;j<3;++j){
      int e=edge[m][m^(j+1)];
      a[e]=a[e]+times(f.a[j],w);
      for(int k=0;k<3;++k) da[e][k]=da[e][k]+times(f.da[j][k],w);
    }
  }
};
struct Curve {
  Z valid[6][6],lo[6], D[6], grad[6], a0[6], k2, rel, loss;
  void setup(const Total &T,int w,const F &C,const F &J,Z neg) {
    F d=(T.H-times(J,w)).low();
    for(int e=0;e<6;e++){
      F score=d-(C*T.a[e]).high();
      lo[e]=score.lo();
      Vec v;
      for(int k=0;k<3;k++)v[k]=T.grad[k]-C*T.da[e][k];
      D[e]=norm(v); for(int k=0;k<3;k++){valid[2*k][e]=v[k].lo();valid[2*k+1][e]=-v[k].hi();}
      a0[e]=T.a[e].lo();
      grad[e]=norm(T.da[e]);
    }
    loss=w*neg;
    k2=T.k2;rel=T.rel;
  }
  Z curv(Z rho)const{
    Z theta=up(rel,rho);assert(theta<Q);
    return up(k2,Q+ceildiv(2*theta,3*(Q-theta)));
  }
};
// Minimize a linear form on the probability simplex with caps.
Z greedy(const Z *a,const Z *lim){
  int idx[6]={0,1,2,3,4,5};
  for(int j=1;j<6;j++){
    int k=j;
    while(k && a[idx[k]]<a[idx[k-1]]){swap(idx[k],idx[k-1]);k--;}
  }
  Z res=0,rest=Q;
  for(int i:idx){
    Z t=min(lim[i],rest);
    res+=mul(t,a[i]);
    rest-=t;
  }
  return rest?Q:res;
}
bool extra(const Mat3 &M, const Matrix &p, const F &det,Z width){
  if(det.lo()<Q*8/10)return false;
  const F E{eta};
  Z L=0;
  for(int i=0;i<3;i++)L=max(L,M[i][i].hi()+mag(M[i][(i+1)%3])+mag(M[i][(i+2)%3]));
  Z b=ceildiv(R-R0,R0);
  Z kap=ceildiv(up(L,3*Q+3*b+up(b,b)),det.lo());
  Z rho=sqrtup(up(kap,b));
  F s=cubef(det), lam=ratio(F{Q},s);
  F base{9*Q}, pp[6];
  for(int e=0;e<6;e++){
    int i=ei[e],j=ej[e];
    pp[e]=p[i][j]*p[j][i];
    if(pp[e].lo()<Q/2)return false;
    base=base-pp[e];
    for(int k=0;k<4;k++)if(k!=i && k!=j){
      if((p[k][i]*p[i][j]+p[k][j]*p[j][i]-pp[e]).lo()<=0)return false;
    }
  }
  F C=(F{R}*s-base*lam).high();
  if(C.lo()<=0 || base.lo()<=0)return false;
  Z q=mul(R0,s.lo())+(lam*base).lo();
  Mat3 inv;
  for(int i=0;i<3;i++)for(int j=i;j<3;j++){
    int k=(i+1)%3,l=(i+2)%3,u=(j+1)%3,v=(j+2)%3;
    inv[i][j]=inv[j][i]=ratio(M[k][u]*M[l][v]-M[k][v]*M[l][u],det);
  }
  F U[4];
  for(int m=0;m<4;m++)for(int h=0;h<3;h++)U[m]=U[m]+times(M[(h+1)%3][(h+2)%3],signv[m][h]);
  F Zc[4][3]; Vec Zd[4][3];
  Star st[4]; Flag flags[4][3]{};
  F al[4][3], J0{3*Q};
  Total big; Mat3 quad{}; Vec kw{};
  for(int m=0;m<4;m++){
    Star &o=st[m];
    o.T=F{-Q};
    for(int l=0;l<3;l++){
      int j=m^(l+1);
      o.l[l]=j;
      o.c[l]=p[j][m];
      if(o.c[l].lo()<=Q/3)return false;
      o.a[l]=ratio(p[m][j],o.c[l]); o.T=o.T+o.a[l];
    }
    if(o.T.lo()<=Q)return false;
    F it=ratio(F{Q},o.T);
    J0=J0+it*E;
    for(int h=0;h<4;h++){
      int i=m^((h+1)%4);
      F B[3],D{}; Vec dB[3],dD{};
      for(int l=0;l<3;l++){
        int j=o.l[l];
        for(int a=0;a<3;a++){
          int r=(a+1)%3,t=(a+2)%3;
          for(int k=0;k<3;k++) B[l]=B[l]+times(inv[a][k],(signv[j][a]-signv[m][a])*signv[i][k]/2);
          dB[l][a]=F{(signv[i][r]*(signv[j][t]-signv[m][t])-signv[i][t]*(signv[j][r]-signv[m][r]))*(Q/4)};
        }
        B[l]=B[l]*F{Q/2};
        D=D+o.a[l]*B[l];
        for(int a=0;a<3;a++)dD[a]=dD[a]+o.a[l]*dB[l][a];
      }
      D=ratio(D,o.T);
      for(int a=0;a<3;a++)dD[a]=ratio(dD[a],o.T);
      if(h==3){
        for(int l=0;l<3;l++){
          Zc[m][l]=B[l]-D;
          for(int a=0;a<3;a++)Zd[m][l][a]=dB[l][a]-dD[a];
        }
        continue;
      }
      Flag &f=flags[m][h];
      F Y[3]; Vec dy[3]; Z rel[3];
      for(int l=0;l<3;l++){
        Y[l]=F{Q}+E*(D-B[l]);
        for(int k=0;k<3;k++)dy[l][k]=E*(dD[k]-dB[l][k]);
        Z nd=norm(dy[l]);
        if(Y[l].lo()<=up(nd,rho)+Q/100)return false;
        rel[l]=ceildiv(nd,Y[l].lo());
        F den=o.c[l]*o.T;
        if(den.lo()<Q/4)return false;
        f.a[l]=ratio(Y[l],den);
        for(int k=0;k<3;k++)f.da[l][k]=ratio(dy[l][k],den);
        if(l==h){f.Y=Y[l]; f.yn=nd;}
      }
      int j=(h+1)%3,k=(h+2)%3;
      F prod=o.T*Y[j]*Y[k];
      if(prod.lo()<Q/10)return false;
      F G=cubef(prod);
      f.H=ratio(times(G,3),o.T);
      // dot(r cross n_i, M(n_i-n_m))
      for(int a=0;a<3;a++){
        int r=(a+1)%3,t=(a+2)%3;
        F omega{};
        for(int z=0;z<3;z++)omega=omega+times(times(M[t][z],signv[i][r])-times(M[r][z],signv[i][t]),(signv[i][z]-signv[m][z])/2);
        omega=omega*F{Q/2};
        f.wc[a]=it*omega;f.grad[a]=ratio(G*(ratio(dy[j][a],Y[j])+ratio(dy[k][a],Y[k]))-lam*E*omega,o.T);
      }
      f.rel=max(rel[j],rel[k]);
      if(up(f.rel,rho)>Q*3/4)return false;
      f.k2=ceildiv(up(G.hi(),up(rel[j],rel[j])+up(rel[k],rel[k])),2*o.T.lo());
      al[m][h]=F{Q}+F{Q/8}*(times(U[i],3)+U[m])+F{1360*Q/704}*(M[h][h]-F{Q});
      if(al[m][h].lo()<=0)return false;
      big.add(m,f,al[m][h]);
      for(int a=0;a<3;a++){
        int r=(a+1)%3,t=(a+2)%3;
        F omega{};
        for(int z=0;z<3;z++)omega=omega+times(times(M[t][z],signv[i][r])-times(M[r][z],signv[i][t]),(signv[i][z]-signv[m][z])/2);
        kw[a]=kw[a]+al[m][h]*it*omega*F{Q/2};
      }
      F wt=it*G*F{Q/2};
      for (int l:{j,k}){
        Vec r;
        for(int a=0;a<3;a++)r[a]=ratio(dy[l][a],Y[l]);
        for(int a=0;a<3;a++)for(int c=a;c<3;c++)f.mm[a][c]=f.mm[a][c]+wt*r[a]*r[c];
      }
    }
  }
  for(int m=0;m<4;m++)for(int h=0;h<3;h++)for(int a=0;a<3;a++)for(int c=a;c<3;c++)
    quad[a][c]=quad[a][c]+al[m][h]*flags[m][h].mm[a][c];
  // Scale losses. The omega term also changes with t.
  F J=F{3*Q}+lam*J0;
  Z neg=up(lam.hi(),J0.hi()+up(rho,up(J0.hi()-3*Q,up(7*Q/8,up(L,3*Q/2)))));
  Curve agg;
  agg.setup(big,3,C,J,neg);
  agg.k2=0;
  for(int a=0;a<3;a++){
    Z row=0;
    for(int j=0;j<3;j++)row+=mag(quad[min(a,j)][max(a,j)]);
    agg.k2=max(agg.k2,row);
  }
  // First bound t using the aggregate row without any area gain.
  for(int round=0;round<5;round++){
    agg.loss=up(lam.hi(),3*J0.hi()+up(rho,up(eta,norm(kw))));
    Z H=agg.curv(rho);
    Z need=0;
    for(int e=0;e<6;e++){
      Z gain=mul(q,max(Z(0),agg.a0[e]-up(rho,agg.grad[e])))-agg.loss-up(kap,H);
      Z d=agg.D[e],c=agg.lo[e];
      if(gain<=0){need=b;break;}
      // c + gain*t - d*sqrt(kap*t) <= 0
      Z disc=up(up(d,d),kap)-4*mul(c,gain);
      if(disc>=cap){need=b;break;} if(disc>=0){
        Z z=ceildiv(up(d,sqrtup(kap))+sqrtup(disc),2*gain);
        if(z>Q){need=b;break;} need=max(need,up(z,z));
      }
    }
    if(need==0){b=0;rho=0;break;}
    if(need>=b)break;
    b=need;rho=sqrtup(up(kap,b));
  }
  // Six focus arrays give upper bounds on the six probabilities.
  Z sig[6],H=agg.curv(rho),lim[6]={Q,Q,Q,Q,Q,Q}; Curve cs[6];
  for(int e=0;e<6;e++){
    Total t; Vec wa{};Mat3 qa{};
    for(int m=0;m<4;m++)for(int h=0;h<3;h++){
      int i=m^(h+1);
      bool a=m==ei[e]||m==ej[e],aa=i==ei[e]||i==ej[e];
      int ww=a?(aa?5:0):(aa?2:1);
      if(!ww)continue;
      const auto &ff=flags[m][h];
      t.add(m,ff,ww);
      for(int u=0;u<3;u++){
        wa[u]=wa[u]+times(ff.wc[u],ww);
        for(int v=u;v<3;v++)qa[u][v]=qa[u][v]+times(ff.mm[u][v],ww);
      }

    }
    cs[e].setup(t,5,C,J,neg);
    cs[e].loss=up(lam.hi(),5*J0.hi()+up(rho,up(eta,norm(wa))));
    cs[e].k2=0;
    for(int u=0;u<3;u++){
      Z row=0;
      for(int v=0;v<3;v++)row+=mag(qa[min(u,v)][max(u,v)]);
      cs[e].k2=max(cs[e].k2,row);
    }

  }

  // Cover the possible scale values by intervals [lower,upper].
  // The modulus of the skew uses the right endpoint, the volume gain the left.
  const Z bound=b;
  const int steps=width>=Q/256?3:(width>=Q/512?5:9);
  for (int part=0;part<steps;part++){
    Z lower=bound*part/steps;
    b=bound*(part+1)/steps;
    rho=sqrtup(up(kap,b));
    for(Z &u:lim)u=Q;
    bool done=false;
    Z focus[6]{},fee[6]{},lift[6]{},mu[4];
    for(int it=0;it<(width>=Q/256?1:3);it++){

    for(int deep=0;deep<(it?1:(width>=Q/256?2:3)) && !done;deep++){
      for(int e=0;e<6;e++){
        Curve &c=cs[e];
        Z h=c.curv(rho),own,vals[6];
        for(int l=0;l<6;l++){
          Z g=mul(q,max(Z(0),c.a0[l]-up(rho,c.grad[l])))-c.loss-up(kap,h);
          vals[l]=c.lo[l]+mul(g,g<0?b:lower)-up(c.D[l],rho);
        }
        if(deep||it){
          Z D2=0,gg[6],dd[6];
          for(int k=0;k<3;k++){
            Z r=-min(greedy(c.valid[2*k],lim),greedy(c.valid[2*k+1],lim));
            if(r<0){done=true;break;}
            D2+=up(r,r);
          }
          if(done)break;
          for(int l=0;l<6;l++){
            gg[l]=mul(q,max(Z(0),c.a0[l]-up(rho,c.grad[l])))-c.loss-up(kap,h);
            dd[l]=-c.D[l];
          }
          Z d=-greedy(dd,lim);if(d<0){done=true;break;}
          Z g=greedy(gg,lim);
          if(D2<cap)d=min(d,sqrtup(D2));
          Z pen=up(d,rho)-mul(g,g<0?b:lower);
          // Use all six upper bounds and distribute their excess over one.
          Z excess=-Q;for(Z u:lim)excess+=u;
          if(excess<0){done=true;break;}
          if(excess<Q/2){
            Z nd=0;
            for(int k=0;k<3;k++){
              Z a=0,v=0;
              for(int j=0;j<6;j++){a+=mul(c.valid[2*k][j],lim[j]);v+=mul(c.valid[2*k+1][j],lim[j]);}
              Z w=-min(a,v);
              nd+=up(w,w);
            }
            Z hi=0;
            for(int j=0;j<6;j++)hi=max(hi,c.D[j]);
            if(nd<cap)pen=min(pen,up(sqrtup(nd)+up(hi,excess),rho)-mul(g,g<0?b:lower));
          }
          for(int l=0;l<6;l++)vals[l]=c.lo[l]-pen;
        }
        if(it && focus[e]){
          Z amin=c.a0[e]-up(rho,c.grad[e]);
          for(int j=0;j<6;j++)amin=min(amin,c.a0[j]-up(rho,c.grad[j]));
          if(amin>=4*Q)vals[e]+=mul(focus[e],max(Z(0),C.lo()-up(q,b)));
        }
        own=vals[e];
        if(own<=0)continue;
        for(int j=0;j<6;j++)if(j!=e && vals[j]<own){
          Z num=-vals[j];
          for(int l=0;l<6;l++)if(vals[l]<vals[j]) num+=up(lim[l],vals[j]-vals[l]);
          if(num<0){done=true;break;}
          if(num<own-vals[j])lim[e]=min(lim[e],ceildiv(num,own-vals[j]));
        }
        if(done)break;
      }
    }
    if(done)break;
    Z tot=0;for(Z u:lim)tot+=u;
    if(tot<Q){done=true;break;}
    Z budget=C.hi()-mul(q,lower);
    if(budget<=0){done=true;break;}
    for(int e=0;e<6;e++){
      sig[e]=ceildiv(up(budget,lim[e]),mul(mul(lam.lo(),pp[e].lo()),Q+lower));
    }
    H=agg.curv(rho);
    // Zc and Zd give the coefficients of the contact plane in its own star.
    // Take the two possible extrema over the three coordinates.
    Z ep[4],em[4]; F val[4][3];Vec err[4][3];
    for(int m=0;m<4;m++){
      Z smax[3],mn=2*Q;
      for(int l=0;l<3;l++){
        int j=m^(l+1);
        smax[l]=up(p[m][j].hi(),sig[edge[m][j]]);
        Z r=up(rho,norm(Zd[m][l]));
        mn=min(mn,Zc[m][l].lo()-r);
      }
      if(mn<=0)return false;
      Z pos=0,negat=0;
      for(int j=0;j<3;j++){
        F u{}; Vec dv{};
        for(int l=0;l<3;l++)if(j!=l){
          u=u+(Zc[m][l]-Zc[m][j])*F{smax[l]};
          for(int k=0;k<3;k++)dv[k]=dv[k]+(Zd[m][l][k]-Zd[m][j][k])*F{smax[l]};
        }
        val[m][j]=u;err[m][j]=dv;
        Z risk=up(norm(dv),rho);
        pos=max(pos,u.hi()+risk);negat=max(negat,risk-u.lo());
      }
      mu[m]=mul(mn,st[m].T.lo());if(mu[m]<=Q/10)return false;
      ep[m]=ceildiv(pos,mu[m]);
      Z mz=0;
      for(int l=0;l<3;l++) mz=max(mz,Zc[m][l].lo()-up(rho,norm(Zd[m][l])));
      em[m]=ceildiv(negat,mul(mz,st[m].T.lo()));
    }
    // For each pair, use the same skew vector at both ends. Take a maximum
    // over nine choices of the two minimizing indices.
    
    for(int e=0;e<6;e++){
      int m=ei[e],i=ej[e],h=(m^i)-1;
      lift[e]=max(Z(0),Q-sig[e]-ceildiv(ep[i],p[m][i].lo())-ceildiv(ep[m],p[i][m].lo()));
      Z ai=mul(mu[i],p[m][i].lo()),am=mul(mu[m],p[i][m].lo());
      if(ai<=0||am<=0)return false;
      F fi{ceildiv(Q,ai)},fm{ceildiv(Q,am)};
      Z worst=0;
      for(int j=0;j<3;j++)for(int k=0;k<3;k++){
        Vec dv;
        for(int l=0;l<3;l++)dv[l]=fi*err[i][j][l]+fm*err[m][k][l];
        worst=max(worst,(fi*val[i][j]+fm*val[m][k]).hi()+up(rho,norm(dv)));
      }
      lift[e]=max(lift[e],Q-sig[e]-worst);
      if(lift[e]==0)continue;
      Z theta=Q,tf=2*Q;
      for(int k=0;k<2;k++){
        const Flag &f=flags[m][h];
        Z vy=f.Y.lo()-up(rho,f.yn); assert(vy>0);
        Z c=max(ceildiv(Q-sig[e]+ceildiv(em[m],p[i][m].lo()),vy),ceildiv(sig[e],mul(eta,mu[i])));
        Z price=up(up(st[m].T.hi(),p[i][m].hi()),c);
        theta=min(theta,divq(al[m][h].lo(),price));
        tf=min(tf,divq(5*Q,price));
        swap(m,i);
      }
      fee[e]=max(fee[e],mul(theta,lift[e]));
      focus[e]=max(focus[e],mul(tf,lift[e]));
    }


    Z finalsc[6];
    for(int e=0;e<6;e++){
      Z a=fee[e], amin=agg.a0[e]-up(rho,agg.grad[e]);
      if(amin<2*Q)return false;
      Z g=mul(q,amin-a)-agg.loss-up(kap,H);
      finalsc[e]=agg.lo[e]+mul(a,C.lo())+mul(g,g<0?b:lower)-up(agg.D[e],rho);
    }
    if(greedy(finalsc,lim)>0){done=true;break;}
    }
    if(!done)return false;
  }
  return true;
}
