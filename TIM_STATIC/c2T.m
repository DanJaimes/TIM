function cSH=c2T(u,m0,p0,rho01)

cSH=sqrt((m0*(1-u.^2) + p0*(u.^2))/(2*rho01));

end
%en el cálculo de Cn debe tomarse en cuenta que k es 2k, m es 2m y p es 2p
%por lo que es necesario dividir estos terminos entre 2
 