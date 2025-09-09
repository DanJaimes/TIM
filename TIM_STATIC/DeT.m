function D=DeT(u,k0,l0,q0,n0,m0,p0,rho01,rho03)

D = rho01*((p0/2) + (n0-p0/2)*u.^2 - rho03*(c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03)).^2).^2 +...
    rho03*(q0+p0/2)^2*(1-u.^2).*(u.^2);

end