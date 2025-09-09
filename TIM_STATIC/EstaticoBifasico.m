%  JAIMES TEJEDA LUIS DANIEL
% METODO AUTOCONSISTENTE, SABINA 1993  BIFÁSICO ESTÁTICO

%ahora la variación será la facción volumétrica theta en vez de la
%frecuencia angular.


%CASO BIFÁSICO ONDA SH
clc
clear all
close all
format short e

alpha=0.7;     %---> factor de convergencia 
Wnor=0.0;    %frecuencia normalizada  **la frecuencia meterla como contador** 
u=cos(pi/4);      %coseno(en radianes) del ángulo de incidencia
 
delta= 0.33;     %razon de aspecto de la inclusión 1

theta=0.3:0.1:0.6;     %fracción volumétrica de la inclusión 1

%DATOS DE ENTRADA AL PROGRAMA
I=[1,0,0,1,1,1,1,1];  % vector de hill de la matriz identidad

%matriz de constantes elásticas, para un medio transversalmente isótropo
k0=1.676; l0=0.571; q0=0.571; n0=1.105;
m0=0.534; p0=10.534; rho01=2.706; rho03=2.706;
L0=[k0,l0,q0,n0,m0,p0,rho01,rho03];   %---> efectivas

k2=1.676; l2=0.571; q2=0.571; n2=1.105;
m2=0.534; p2=10.534; rho21=2.706; rho23=2.706;
L2=[k2,l2,q2,n2,m2,p2,rho21,rho23];   %---> matriz


k1=5.722; l1=0.980; q1=0.980; n1=4.742; m1=3.762; p1=3.762;
rho11=3.181; rho13=3.181;
L1=[k1,l1,q1,n1,m1,p1,rho11,rho13]; %---> inclusión 1  (los numeros nones son ctes de las inclusiones)
%-------------------hasta aqui es bifásico---------------------------------

tol=1e-6;
     
   for  it=1:length(theta);
    
      Err=ones(8,1);
      ii=0;
%         while Err(1)>tol || Err(2)>tol || Err(3)>tol || Err(4)>tol || Err(5)>tol || Err(6)>tol || Err(7)>tol || Err(8)>tol
        for j=0:22;

ii=ii+1;
%--------------------------------------------------------------------------------------------------------
%Z ya esta con los parámetros normalizados
 z1=(Wnor*Xi(u,delta)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23))/c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03);  %---> para onda P     
%  z2=(Wnor(it)*Xi(u,delta)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23))/c2T(u,m0,p0,rho01);  %---> para onda SH? SR
%  z3=(Wnor(it)*Xi(u,delta)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23))/c3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03);  %---> para onda SV? SP 

%--------------------------------------------------------------------------------------------------------
%Beta según el tipo de onda P, SH, SV
  beta1= theta(it)*hrTS(z1)*hrTS(-z1);
%   beta2= theta*hrT(z2)*hrT(-z2);
%   beta3= theta*hrT(z3)*hrT(-z3);
  
 
%% CALCULO DE LAS INTEGRALES CON 2 CUADRATURAS DISTINTAS

%Convertimos las funciones que se van a integrar en handle functions
kss=@kssT;
lss=@lssT;
qss=@qssT;
nss=@nssT;
mss=@mssT;
pss=@pssT;
M1ss=@M1T;
M3ss=@M3T;

%-------------------------------------------------------------------------------------------------------
%Se resuelven las integrales numéricas (CUADRATURA GLOBAL "integral") de todas las funciones que contienen
% ks=integral(@(u) kss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% ls=integral(@(u) lss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% qs=integral(@(u) qss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% ns=integral(@(u) nss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% ms=integral(@(u) mss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% ps=(1/4)*integral(@(u) pss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% M11=integral(@(u) M1ss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);
% M33=integral(@(u) M3ss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-14);

%-------------------------------------------------------------------------------------------------------
%Se resuelven las integrales numéricas con la cuadratura Gauss-Kronrod
ks=quadgk(@(u) kss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ls=quadgk(@(u) lss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
qs=quadgk(@(u) qss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ns=quadgk(@(u) nss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ms=quadgk(@(u) mss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ps=(1/4)*quadgk(@(u) pss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
M11=quadgk(@(u) M1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
M33=quadgk(@(u) M3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);

Sxx=[ks,ls,qs,ns,ms,ps,M11,M33];


% METODO AUTOCONSISTENTE DESARROLLAD0

% <<PARA EL CASO BIFÁSICO ONDA P>>

k0temp=alpha*(k2+(-(2*(l1-l2)*(ns*(-q0+q1)+(-k0+k1)*qs))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*... 
(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))+((k1-k2)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))/...
(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta1) + (1-alpha)*k0;

l0temp=alpha*(l2+(-((k1-k2)*(ks*(-l0+l1)+ls*(-n0+n1)))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*...
 (1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))+((l1-l2)*(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1))/ ...
 (-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta1)+(1-alpha)*l0;

q0temp= alpha*(q2+(-((n1-n2)*(ns*(-q0+q1)+(-k0+k1)*qs))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*...
  (1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))+((q1-q2)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))/...
  (-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta1)+(1-alpha)*q0;

n0temp= alpha*(n2+(((n1-n2)*(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*...
   (1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))-(2*(ks*(-l0+l1)+ls*(-n0+n1))*(q1-q2))/...
   (-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta1)+(1-alpha)*n0;

m0temp= alpha*(m2+((m1-m2)*beta1)/(1-m0*ms+m1*ms))+(1-alpha)*m0;

p0temp= alpha*(p2+((p1-p2)*beta1)/(1-p0*ps+p1*ps))+(1-alpha)*p0;

rho01temp= alpha*((beta1*(rho11-rho21))/(1+M11*(-rho01+rho11))+rho21)+(1-alpha)*rho01;

rho03temp= alpha*((beta1*(rho13-rho23))/(1+M33*(-rho03+rho13))+rho23)+(1-alpha)*rho03;

  %ERROR
  Err=[k0temp-k0,l0temp-l0,q0temp-q0,n0temp-n0,m0temp-m0,p0temp-p0,rho01temp-rho01,rho03temp-rho03]';

 % SUSTITUIMOS LAS PROPIEDADES ANTERIORES POR LAS NUEVAS
  k0=k0temp; l0=l0temp; q0=q0temp; n0=n0temp; m0=m0temp; p0=p0temp;
  rho01=rho01temp; rho03=rho03temp;


        end
%error  
Dif=abs(Err)
it

%Normalización, respecro a la velocidad de onda P en la matriz
% Vel_P = real(c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03))/c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23);
% Aten_P = Wnor(it)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)*imag(1/(c1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03)));

Tabla(it,:)=[theta(it),k0/2,l0,q0,n0,m0/2,p0/2,rho01,rho03];


   end

Tabla

% figure(1)
% plot(Tabla(:,1),Tabla(:,2),'r','linewidth',2) 
% title('Bifásico onda P')
% xlabel('Frecuencia normalizada \omega \bf');
% ylabel('velocidad de onda P \bf');  hold on
% 
% figure(2)
% plot(Tabla(:,1),Tabla(:,3),'b','linewidth',2)
% title('Bifásico onda P')
% xlabel('Frecuencia normalizada \omega \bf');
% ylabel('atenuación de onda P \bf');  hold on

