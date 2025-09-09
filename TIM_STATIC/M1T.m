function M1ss=M1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta)

M1ss=(1/(2*rho01))*(F1Te(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta).*(m1F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2 +...
    F2Te(u,m0,p0,rho01,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta) +...
    F3Te(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta).*(m3F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2);


end