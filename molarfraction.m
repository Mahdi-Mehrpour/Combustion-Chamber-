function [F] = molarfraction(f,x,EA,A)

%% CxHy + ath(1+EA)(O2+3.76N2) ==> a CO2 +b CO +c O2 +d H2O +e N2 +g NO 

%% CxHy + ath(1+EA)(Z(1)O2+Z(2)N2+Z(3)CO2+Z(4)H2O) ==> a CO2 +b CO +c O2 +d H2O +e N2 +g NO 

Z(1) = 1;
Z(2) = A(2)/A(1);
Z(3) = A(3)/A(1);
Z(4) = A(4)/A(1);

y = 2*x +2;

ath = (x +(y/4));

%% equlibrium constant
% f(1)CO2  f(2)O2  f(3)H2O  f(4)N2 

F(1) = x + (ath*(1+EA)*Z(3))-f(1); %c

F(2) = y + (2*ath*(1+EA)*Z(4))-(2*f(4)); %H

F(3) = (2*ath*(1+EA))*Z(1) + (2*ath*(1+EA)*Z(3)) + (ath*(1+EA)*Z(4))-2*f(1)-2*f(2)-f(3); %O

F(4) = (2*ath*(1+EA)*Z(2)) -(2*f(4)); %N
end
