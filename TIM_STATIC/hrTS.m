function hr=hrTS(z)
  if z==0
%       x=z;
% syms x
% hr=limit(3*(sin(x)-(x)*cos(x))/(x)^3,x,0)
hr=1;
  
  else 
    
    hr=3*(sin(z)-(z)*cos(z))/(z)^3;
  
  
  
  end
    
end

