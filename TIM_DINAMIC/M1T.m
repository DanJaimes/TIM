function M1ss=M1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)

M1ss=(1/(2*rho01))*(F1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta).*(m1F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2 +...
    F2T(u,m0,p0,rho01,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta) +...
    F3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta).*(m3F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2);


end