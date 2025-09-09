function H1=H1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)

H1= (delta * Epsilon(Wnor(it)*Xi(u,delta).*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)./c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03)))...
   ./((c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03).^2).*(Xi(u,delta).^3));

end