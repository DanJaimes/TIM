function epsi=EpsilonS(z)
if z==0
%     x=z;
%     syms x
%     epsi=limit(3*(1-1i*x).*(sin(x)-(x).*cos(x)).*exp(1i*x)./(x).^3,x,0)

epsi=1;

else  
 
  epsi = 3*(1-1i*z).*(sin(z)-(z).*cos(z)).*exp(1i*z)./(z).^3;

end

end