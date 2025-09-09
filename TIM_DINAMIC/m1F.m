function m1f=m1F(u,k0,l0,q0,n0,m0,p0,rho01,rho03)

m1f= sqrt(rho01./DeT(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).*...
    ((p0/2)*(1-u.^2) + n0*u.^2 - rho03*(c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2);


end