function epsi=Epsilon(z)

epsi = 3*(1-1i*z).*(sin(z)-(z).*cos(z)).*exp(1i*z)./(z).^3;


end