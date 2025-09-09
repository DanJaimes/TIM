%  JAIMES TEJEDA LUIS DANIEL
% METODO AUTOCONSISTENETE, SABINA 1993  caso DINÁMICO

%CASO BIFÁSICO ONDA SH
clc
clear all
%close all
format short e

alpha=0.7;     %---> factor de convergencia 
Wnor=0.1:0.1:5;    %frecuencia normalizada  **la frecuencia meterla como contador** 
u=cos(pi/2);      %coseno(en radianes) del ángulo de incidencia
 
delta= 0.33;     %razon de aspecto de la inclusión 1
theta= 0.5;     %fracción volumétrica de la inclusión 1

%DATOS DE ENTRADA AL PROGRAMA
I=[1,0,0,1,1,1,1,1];  % vector de hill de la matriz identidad

%matriz de constantes elásticas, para un medio transversalmente isótropo
k0=3.49*10^11; l0=0.837*10^11; q0=0.837*10^11; n0=2.653*10^11;
m0=1.816*10^11; p0=1.816*10^11; rho01=2.991*10^3; rho03=2.991*10^3;
L0=[k0,l0,q0,n0,m0,p0,rho01,rho03];   %---> efectivas

k2=3.49*10^11; l2=0.837*10^11; q2=0.837*10^11; n2=2.653*10^11;
m2=1.816*10^11; p2=1.816*10^11; rho21=2.991*10^3; rho23=2.991*10^3;
L2=[k2,l2,q2,n2,m2,p2,rho21,rho23];   %---> matriz


k1=1.676*10^11; l1=0.571*10^11; q1=0.571*10^11; n1=1.105*10^11; 
m1=0.534*10^11; p1=0.534*10^11; rho11=2.706*10^3; rho13=2.706*10^3;
L1=[k1,l1,q1,n1,m1,p1,rho11,rho13]; %---> inclusión 1  (los numeros nones son ctes de las inclusiones)
%-------------------hasta aqui es bifásico---------------------------------
% tol=1e-6;
       disp('Velocidad de Onda P en un medio bifásico');  

    for  it=1:length(Wnor);
        
         Err=ones(8,1);
         ii=0;
         
%          while Err(1)>tol || Err(2)>tol || Err(3)>tol || Err(4)>tol || Err(5)>tol || Err(6)>tol || Err(7)>tol || Err(8)>tol
         for j=0:22;

ii=ii+1;
%--------------------------------------------------------------------------------------------------------
%Z ya esta con los parámetros normalizados 
 z2=(Wnor(it)*Xi(u,delta)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23))/c2T(u,m0,p0,rho01);  %---> para onda SH? SR 

%--------------------------------------------------------------------------------------------------------
%Beta según el tipo de onda P, SH, SV
 beta2= theta*hrT(z2)*hrT(-z2);
 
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
% ks=integral(@(u) kss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% ls=integral(@(u) lss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% qs=integral(@(u) qss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% ns=integral(@(u) nss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% ms=integral(@(u) mss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% ps=(1/4)*integral(@(u) pss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% M11=integral(@(u) M1ss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
% M33=integral(@(u) M3ss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);

%-------------------------------------------------------------------------------------------------------
%Se resuelven las integrales numéricas con la cuadratura Gauss-Kronrod
ks=quadgk(@(u) kss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ls=quadgk(@(u) lss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
qs=quadgk(@(u) qss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ns=quadgk(@(u) nss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ms=quadgk(@(u) mss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
ps=(1/4)*quadgk(@(u) pss(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
M11=quadgk(@(u) M1T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);
M33=quadgk(@(u) M3T(u,k0,l0,q0,n0,m0,p0,rho01,rho03,k2,l2,q2,n2,m2,p2,rho21,rho23,Wnor,it,delta),0,1,'RelTol',1e-6,'AbsTol',1e-24);

Sxx=[ks,ls,qs,ns,ms,ps,M11,M33];

%.........................................................................................................................
% METODO AUTOCONSISTENTE DESARROLLAD0

% <<PARA EL CASO BIFÁSICO ONDA SH>>

k0temp=alpha*(k2+(-(2*(l1-l2)*(ns*(-q0+q1)+(-k0+k1)*qs))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*... 
(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))+((k1-k2)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))/...
(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta2) + (1-alpha)*k0;

l0temp=alpha*(l2+(-((k1-k2)*(ks*(-l0+l1)+ls*(-n0+n1)))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*...
 (1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))+((l1-l2)*(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1))/ ...
 (-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta2)+(1-alpha)*l0;

q0temp= alpha*(q2+(-((n1-n2)*(ns*(-q0+q1)+(-k0+k1)*qs))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*...
  (1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))+((q1-q2)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))/...
  (-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta2)+(1-alpha)*q0;

n0temp= alpha*(n2+(((n1-n2)*(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1))/(-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*...
   (1-n0*ns+n1*ns-2*l0*qs+2*l1*qs))-(2*(ks*(-l0+l1)+ls*(-n0+n1))*(q1-q2))/...
   (-2*(ks*(-l0+l1)+ls*(-n0+n1))*(ns*(-q0+q1)+(-k0+k1)*qs)+(1-k0*ks+k1*ks-2*ls*q0+2*ls*q1)*(1-n0*ns+n1*ns-2*l0*qs+2*l1*qs)))*beta2)+(1-alpha)*n0;

m0temp=alpha*(m2+((m1-m2)*beta2)/(1-m0*ms+m1*ms))+(1-alpha)*m0;

p0temp = alpha*(p2+((p1-p2)*beta2)/(1-p0*ps+p1*ps))+(1-alpha)*p0;

rho01temp = alpha*((beta2*(rho11-rho21))/(1+M11*(-rho01+rho11))+rho21)+(1-alpha)*rho01;

rho03temp = alpha*((beta2*(rho13-rho23))/(1+M33*(-rho03+rho13))+rho23)+(1-alpha)*rho03;

%%------------------------------------------------------------------------------------------------------------
  %ERROR
  Err=[k0temp-k0,l0temp-l0,q0temp-q0,n0temp-n0,m0temp-m0,p0temp-p0,rho01temp-rho01,rho03temp-rho03]';

 %SUSTITUIMOS LAS PROPIEDADES ANTERIORES POR LAS NUEVAS
  k0=k0temp; l0=l0temp; q0=q0temp; n0=n0temp; m0=m0temp; p0=p0temp;
  rho01=rho01temp; rho03=rho03temp;

    end
%erorr 
Dif=abs(Err)

%%Normalización, respecro a la velocidad de onda P en la matriz
Vel_SH = real(c2T(u,m0,p0,rho01))/c2T(u,m2,p2,rho21);
Aten_SH = Wnor(it)*c1T(u,k2,l2,q2,n2,m2,p2,rho21,rho23)*imag(1/(c2T(u,m0,p0,rho01)));

Tabla_SH(it,:)=[Wnor(it),Vel_SH,Aten_SH,k0/2,l0,q0,n0,m0/2,p0/2,rho01,rho03];


       end

Tabla_SH

figure(1)
plot(Tabla_SH(:,1),Tabla_SH(:,2),'b','linewidth',2) 
title('Bifásico onda SH')
xlabel('Frecuencia normalizada  \omega \bf');
ylabel('velocidad de onda SH  \bf');  hold on

figure(2)
plot(Tabla_SH(:,1),Tabla_SH(:,3),'b','linewidth',2) 
title('Bifásico onda SH')
xlabel('Frecuencia normalizada  \omega \bf');
ylabel('atenuación de onda SH \bf');  hold on
