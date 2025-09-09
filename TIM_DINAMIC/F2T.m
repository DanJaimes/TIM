function F2=F2T(u,m0,p0,rho01,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)

F2 = delta*(1 - Epsilon(Wnor(it)*Xi(u,delta).*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)./c2T(u,m0,p0,rho01))) ...
    ./(Xi(u,delta).^3);     %--------> para onda SH


end