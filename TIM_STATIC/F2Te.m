function F2=F2Te(u,m0,p0,rho01,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta)

F2 = delta*(1 - EpsilonS(Wnor*Xi(u,delta).*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)./c2T(u,m0,p0,rho01))) ...
    ./(Xi(u,delta).^3)     %--------> para onda SH


end