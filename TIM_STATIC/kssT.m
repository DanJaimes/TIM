function kss=kssT(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta)

kss=(1/(2*rho01))*(1-u.^2).*(H1Te(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta).*(m1F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2 +...
     H3Te(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta).*(m3F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2);

end