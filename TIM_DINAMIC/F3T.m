function F3=F3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)

F3 = delta*(1 - Epsilon(Wnor(it)*Xi(u,delta).*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)./c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03))) ...
    ./(Xi(u,delta).^3);   %--------> para onda SV


end