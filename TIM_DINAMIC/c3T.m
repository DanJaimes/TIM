function cSV=c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03)

cSV = sqrt((1/2)*((k0+m0)/(2*rho01) + p0/(2*rho03) + u.^2*((p0-k0-m0)/(2*rho01)+...
(n0-p0/2)/(rho03)) - sqrt(4*u.^2.*(1-u.^2)*((l0+p0/2)*(q0+p0/2))/(rho01*rho03)+...
((k0+m0)/(2*rho01) - p0/(2*rho03) + u.^2*((p0-k0-m0)/(2*rho01)-(n0-p0/2)/rho03)).^2)));

end

 %en el cálculo de Cn debe tomarse en cuenta que k es 2k, m es 2m y p es 2p
 %por lo que es necesario dividir estos terminos entre 2
 