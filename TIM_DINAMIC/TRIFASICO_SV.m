%TRIFÁSICO ONDA SV
%  JAIMES TEJEDA LUIS DANIEL
% METODO AUTOCONSISTENETE, SABINA 1993  caso DINÁMICO
% Se calculan los coeficientes efectivos dínamicos de un material compuesto,
% formado por una matriz y diferentes tipos de inclusiones, tambien se reportan
% las velocidad de fase y la atenuación de una onda que se propaga en el 
% compuesto.  Las implementaciones están divididas de la siguiente manera, 
% Caso Bifasico (matriz y un solo tipo de inclusión), 
% Caso Trifasico (matriz y dos tipos diferentes de inclusiones) y 
% Caso Multifasico (matriz y tres tipos diferentes de inclusiones)
clc
clear all
 close all
format short e
%matriz de constantes elásticas, para un medio transversalmente isótropo

alfa=0.7;     %---> factor de convergencia 
Wnor=0.1:0.1:5;    %frecuencia normalizada  **la frecuencia meterla como contador** 
u=cos(pi/8);      %coseno(en radianes) del ángulo de incidencia

%DATOS DE ENTRADA AL PROGRAMA
I=[1,0,0,1,1,1,1,1];  % vector de hill de la matriz identidad

k0=3.49e11; l0=0.837e11; q0=0.837e11; n0=2.653e11; m0=1.816e11; p0=1.816e11; 
rho01=2.991e3; rho03=2.991e3;
L0=[k0,l0,q0,n0,m0,p0,rho01,rho03];   %---> efectivas

k2=3.49e11; l2=0.837e11; q2=0.837e11; n2=2.653e11; m2=1.816e11; p2=1.816e11;
rho21=2.991e3; rho23=2.991e3;
L2=[k2,l2,q2,n2,m2,p2,rho21,rho23];   %---> matriz


k1=1.676e11; l1=0.571e11; q1=0.571e11; n1=1.105e11; m1=0.534e11; p1=0.534e11;
rho11=2.706e3; rho13=2.706e3;
L1=[k1,l1,q1,n1,m1,p1,rho11,rho13]; %---> inclusión 1  (los numeros nones son ctes de las inclusiones)

delta1= 0.33;     %razon de aspecto de la inclusión 1
theta1= 0.30;     %fracción volumétrica de la inclusión 1
%-------------------hasta aqui es bifásico---------------------------------

k3=5.722e11; l3=0.980e11; q3=0.980e11; n3=4.742e11; m3=3.762e11; p3=3.762e11;
rho31=3.181e3; rho33=3.181e3;
L3=[k3,l3,q3,n3,m3,p3,rho31,rho33]; %---> inclusión 2

delta3= 0.5;          %razon de aspecto de la inclusión 2
theta3= 0.25;       %fracción volumétrica de la inclusión 2

% %-------------------hasta aqui es trifásico---------------------------------

 


%% FUNCIONES PARA ONDA P, SR(SH) Y SP(SV) <-- duda en el tipo de onda
tol=1e-6;
     
   for  it=1:length(Wnor);
    
      Err=ones(8,1);
      ii=0;
%         while Err(1)>tol || Err(2)>tol || Err(3)>tol || Err(4)>tol || Err(5)>tol || Err(6)>tol || Err(7)>tol || Err(8)>tol
        for j=0:22;

ii=ii+1;
%--------------------------------------------------------------------------------------------------------
%Z ya esta con los parámetros normalizados
 z1=(Wnor(it)*Xi(u,delta1)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23))/c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03);  %---> inclusion 1 
 z3=(Wnor(it)*Xi(u,delta3)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23))/c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03);  %--->inclusion 2 

%--------------------------------------------------------------------------------------------------------
%Beta según LA INCLUSIÓN
  beta1= theta1*hrT(z1)*hrT(-z1);
  beta3= theta3*hrT(z3)*hrT(-z3);
  
 
%% PARA EL CASO TRIFÁSICO Y CUATRIFÁSICO LAS FUNCIONES AUXILIARES DEBEN ESTAR CONTENIDAS EN 
%EL PROGRAMA PRINCIPAL, CON EL FIN DE CAMBIAR delta EN Xi,
%F1,F2,F3,H1,H2,H3 Y LAS INTEGRALES.

%Convertimos las funciones que se van a integrar en handle functions
kss=@kssT;
lss=@lssT;
qss=@qssT;
nss=@nssT;
mss=@mssT;
pss=@pssT;
M1ss=@M1T;
M3ss=@M3T;

%Se resuelven las integrales numéricas con la cuadratura Gauss-Kronrod
%INTEGRALES PARA PRIMERA INCLUSIÓN
ks1=quadgk(@(u) kss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ls1=quadgk(@(u) lss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
qs1=quadgk(@(u) qss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ns1=quadgk(@(u) nss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ms1=quadgk(@(u) mss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ps1=(1/4)*quadgk(@(u) pss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
Mt11=quadgk(@(u) M1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);
Mt13=quadgk(@(u) M3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta1),0,1,'RelTol',1e-6,'AbsTol',1e-24);

%INTEGRALES PARA 2da INCLUSIÓN
ks3=quadgk(@(u) kss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ls3=quadgk(@(u) lss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
qs3=quadgk(@(u) qss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ns3=quadgk(@(u) nss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ms3=quadgk(@(u) mss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ps3=(1/4)*quadgk(@(u) pss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
Mt31=quadgk(@(u) M1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);
Mt33=quadgk(@(u) M3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta3),0,1,'RelTol',1e-6,'AbsTol',1e-24);


Sxx1=[ks1,ls1,qs1,ns1,ms1,ps1,Mt11,Mt13];
Sxx3=[ks3,ls3,qs3,ns3,ms3,ps3,Mt31,Mt33];

% METODO AUTOCONSISTENTE DESARROLLAD0

% <<PARA EL CASO TRIFÁSICO ONDA P>>

k0temp = alfa*(k2+((2*(l1-l2)*(ns1*q0-ns1*q1+k0*qs1)+k2*(-1+n0*ns1-n1*ns1+2*l0*qs1-2*l1*qs1)+k1*(1-n0*ns1+n1*ns1-2*l0*qs1+2*l2*qs1))*beta1)/...
    (1+k0*ks1*(-1+n0*ns1-n1*ns1)-2*ls1*q0+ns1*(-n0+n1-2*ks1*(l0-l1)*(q0-q1)) + 2*ls1*q1+2*k0*ls1*(-n0+n1)*qs1 + ...
    2*(l0-l1)*(-1+2*ls1*q0-2*ls1*q1)*qs1+k1*(ks1-ks1*n0*ns1+ks1*n1*ns1+2*ls1*n0*qs1-2*ls1*n1*qs1))+...
    ((-2*(l2-l3)*(ns3*q0-ns3*q3+k0*qs3)+k3*(1-n0*ns3+n3*ns3-2*l0*qs3+2*l2*qs3)+k2*(-1+n0*ns3-n3*ns3+2*l0*qs3-2*l3*qs3))*beta3)/...
    (1+k0*ks3*(-1+n0*ns3-n3*ns3)-2*ls3*q0+ns3*(-n0+n3-2*ks3*(l0-l3)*(q0-q3))+2*ls3*q3+2*k0*ls3*(-n0+n3)*qs3+...
    2*(l0-l3)*(-1+2*ls3*q0-2*ls3*q3)*qs3+k3*(ks3-ks3*n0*ns3+ks3*n3*ns3+2*ls3*n0*qs3-2*ls3*n3*qs3))) + k0*(1-alfa);


l0temp = alfa*(l2+((k2*(ks1*l0-ks1*l1+ls1*n0-ls1*n1)+k1*(ks1*(-l0+l2)+ls1*(-n0+n1))+(l1-l2)*(-1+k0*ks1+2*ls1*q0-2*ls1*q1))*beta1)/...
    (-1+k1*ks1*(-1+n0*ns1-n1*ns1)+2*ls1*q0+ns1*(n0-n1+2*ks1*(l0-l1)*(q0-q1))-2*ls1*q1+2*k1*ls1*(-n0+n1)*qs1-...
    2*(l0-l1)*(-1+2*ls1*q0-2*ls1*q1)*qs1+k0*(ks1*(1-n0*ns1+n1*ns1)+2*ls1*(n0-n1)*qs1))+...
    ((k2*(ks3*(l0-l3)+ls3*(n0-n3))+k3*(-ks3*l0+ks3*l2-ls3*n0+ls3*n3)-(l2-l3)*(-1+k0*ks3+2*ls3*q0-2*ls3*q3))*beta3)/...
    (-1+k3*ks3*(-1+n0*ns3-n3*ns3)+2*ls3*q0+ns3*(n0-n3+2*ks3*(l0-l3)*(q0-q3))-2*ls3*q3+2*k3*ls3*(-n0+n3)*qs3-...
    2*(l0-l3)*(-1+2*ls3*q0-2*ls3*q3)*qs3+k0*(ks3*(1-n0*ns3+n3*ns3)+2*ls3*(n0-n3)*qs3))) + l0*(1-alfa);


q0temp = alfa*(q2+((n2*(ns1*q0-ns1*q1+k0*qs1-k1*qs1)+n1*(ns1*(-q0+q2)+(-k0+k1)*qs1)+(q1-q2)*(-1+n0*ns1+2*l0*qs1-2*l1*qs1))*beta1)/...
    (-1+k1*ks1*(-1+n0*ns1-n1*ns1)+2*ls1*q0+ns1*(n0-n1+2*ks1*(l0-l1)*(q0-q1))-2*ls1*q1+2*k1*ls1*(-n0+n1)*qs1 -...
    2*(l0-l1)*(-1+2*ls1*q0-2*ls1*q1)*qs1+k0*(ks1*(1-n0*ns1+n1*ns1)+2*ls1*(n0-n1)*qs1))+...
    ((n2*(ns3*(q0-q3)+(k0-k3)*qs3)+n3*(-ns3*q0+ns3*q2-k0*qs3+k3*qs3)-(q2-q3)*(-1+n0*ns3+2*l0*qs3-2*l3*qs3))*beta3)/...
    (-1+k3*ks3*(-1+n0*ns3-n3*ns3)+2*ls3*q0+ns3*(n0-n3+2*ks3*(l0-l3)*(q0-q3))-2*ls3*q3+2*k3*ls3*(-n0+n3)*qs3-...
    2*(l0-l3)*(-1+2*ls3*q0-2*ls3*q3)*qs3+k0*(ks3*(1-n0*ns3+n3*ns3)+2*ls3*(n0-n3)*qs3))) + q0*(1-alfa);


n0temp= alfa*(n2+((n2*(-1+k0*ks1-k1*ks1+2*ls1*q0-2*ls1*q1)+2*(ks1*l0-ks1*l1+ls1*n0)*(q1-q2)+n1*(1-k0*ks1+k1*ks1-2*ls1*q0+2*ls1*q2))*beta1)/...
    (1+k0*ks1*(-1+n0*ns1-n1*ns1)-2*ls1*q0+ns1*(-n0+n1-2*ks1*(l0-l1)*(q0-q1))+2*ls1*q1+2*k0*ls1*(-n0+n1)*qs1+...
    2*(l0-l1)*(-1+2*ls1*q0-2*ls1*q1)*qs1+k1*(ks1-ks1*n0*ns1+ks1*n1*ns1+2*ls1*n0*qs1-2*ls1*n1*qs1))+...
    ((n3*(-1+k0*ks3-k3*ks3+2*ls3*q0-2*ls3*q2)+2*(ks3*l0-ks3*l3+ls3*n0)*(q2-q3)+n2*(1-k0*ks3+k3*ks3-2*ls3*q0+2*ls3*q3))*beta3)/...
    (-1+k3*ks3*(-1+n0*ns3-n3*ns3)+2*ls3*q0+ns3*(n0-n3+2*ks3*(l0-l3)*(q0-q3))-2*ls3*q3+2*k3*ls3*(-n0+n3)*qs3-...
    2*(l0-l3)*(-1+2*ls3*q0-2*ls3*q3)*qs3+k0*(ks3*(1-n0*ns3+n3*ns3)+2*ls3*(n0-n3)*qs3))) + n0*(1-alfa);


m0temp= alfa*(m2+((m1-m2)*beta1)/(1-m0*ms1+m1*ms1)+((-m2+m3)*beta3)/(1-m0*ms3+m3*ms3)) + m0*(1-alfa);


p0temp= alfa*(p2+((p1-p2)*beta1)/(1-p0*ps1+p1*ps1)+((-p2+p3)*beta3)/(1-p0*ps3+p3*ps3)) + p0*(1-alfa);


rho01temp= alfa*((beta1*(rho11-rho21))/(1+Mt11*(-rho01+rho11))+rho21+(beta3*(-rho21+rho31))/(1+Mt31*(-rho01+rho31))) + rho01*(1-alfa);


rho03temp= alfa*((beta1*(rho13-rho23))/(1+Mt13*(-rho03+rho13))+rho23+(beta3*(-rho23+rho33))/(1+Mt33*(-rho03+rho33))) + rho03*(1-alfa);


%ERROR
  Err=[k0temp-k0,l0temp-l0,q0temp-q0,n0temp-n0,m0temp-m0,p0temp-p0,rho01temp-rho01,rho03temp-rho03]';

 % SUSTITUIMOS LAS PROPIEDADES ANTERIORES POR LAS NUEVAS
  k0=k0temp; l0=l0temp; q0=q0temp; n0=n0temp; m0=m0temp; p0=p0temp;
  rho01=rho01temp; rho03=rho03temp;

   end
   
Dif=abs(Err)
it

%Normalización, respecro a la velocidad de onda P en la matriz
Vel_SV = real(c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03))/c3T(u,k2,l2,q2,n2,m2,p2,rho21,rho23);
Aten_SV = Wnor(it)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)*imag(1/(c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03)));

Tabla_SV(it,:)=[Wnor(it),Vel_SV,Aten_SV,k0/2,l0,q0,n0,m0/2,p0/2,rho01,rho03];


        end

Tabla_SV

figure(1)
plot(Tabla_SV(:,1),Tabla_SV(:,2),'r','linewidth',2) 
title('Trifásico onda SV')
xlabel('Frecuencia normalizada \omega ');
ylabel('velocidad de onda SV');  hold on

figure(2)
plot(Tabla_SV(:,1),Tabla_SV(:,3),'b','linewidth',2) 
title('Trifásico onda SV')
xlabel('Frecuencia normalizada \omega ');
ylabel('atenuación de onda SV');  hold on
