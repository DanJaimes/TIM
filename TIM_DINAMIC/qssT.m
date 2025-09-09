function qss=qssT(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)

qss=(1/(2*sqrt(rho01*rho03)))* u.* sqrt(1-u.^2).*m1F(u,k0,l0,q0,n0,m0,p0,rho01,rho03).*m3F(u,k0,l0,q0,n0,m0,p0,rho01,rho03) ...
    .*(H1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta)-H3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta));


end
