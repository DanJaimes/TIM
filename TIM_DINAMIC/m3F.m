function m3f=m3F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)

m3f = -sqrt(rho03./DeT(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).*(q0+p0/2).*u.*sqrt(1-u.^2);


end