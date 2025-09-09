function nss=nssT(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)

nss= (1/rho03)* u.^2.* (H1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta).*(m3F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2 ...
    + H3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta).*(m1F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2);

end