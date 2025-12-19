function [Error,y,mol_f,Ex,ch_Ex_flue,AF,hp_flue,sp_flue,phi_Ex_flue,ch_Ex_Air,ch_Ex_fuel,B]=Combustion2_2(Tad,EA,RP,T0,P0,x,eta_ac,A)
%% Combustion Chmber - with Excees Air
%CH4 + ath(1+EA)(Z(1)*O2+Z(2)*N2+Z(3)*CO2+Z(4)*H2O) ==> mol_f(1)CO2 + mol_f(2)O2 + mol_f(3)H2O + mol_f(4)N2   
%% Input  parameters

% A = Air components;
% A(1) = 0.2059;
% A(2) = 0.7748;
% A(3) = 0.0003;
% A(4) = 0.019;

[TC,PC] = compressor(T0,P0,RP,eta_ac);

T(4) = Tad;  %K
T(3) = TC(2); %K
P(3) = PC(2); %pa
P(4) = P(3);  %pa

%LHV = 802361;   %KJ/Kmol

Z(1) = 1;
Z(2) = A(2)/A(1);
Z(3) = A(3)/A(1);
Z(4) = A(4)/A(1);

H = 2*x + 2;

%% Type of fuel

% T0 = 298.15;  %K
% P0 = 101325;  %pa
h0 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'Air');
s0 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'Air');

    if x == 1
        hf_fuel = -74850;
        ch_ex_fuel = 831.2*1000;
    end
    
    if x == 2
        hf_fuel = -84680;
        ch_ex_fuel = 1495*1000;
    end
    
    if x == 3
        hf_fuel = -103850;
        ch_ex_fuel = 2152.8*1000;
    end
    
    if x == 4
        hf_fuel = -126150;
        ch_ex_fuel = 2804.2*1000;
    end
    
    
ath = (x + (H/4));
 

x0 = [x,0.5,H/2,(1+EA)*ath*3.76];

[y] = fsolve(@(f)molarfraction(f,x,EA,A) ,x0);

nCO2_p = y(1);
nO2_p = y(2);
nH2O_p = y(3);
nN2_p  = y(4);

Nt = y(1)+ y(2)+ y(3)+ y(4);

mol_f(1) = y(1)/Nt;   %y_CO2
mol_f(2) = y(2)/Nt;   %y_O2
mol_f(3) = y(3)/Nt;   %y_H2O
mol_f(4) = y(4)/Nt;    %y_N2

%Emthalpy of formation
hfH2O = -285829;
hfCO2 = -393521;
%hfCO = -110530;
%hfNO = 90291;
%chemical exergy
ch_ex_N2 = 720;
ch_ex_O2 = 3970;
ch_ex_H2O = 9490;  %H2O(L)
ch_ex_CO2 = 19870;
%ch_ex_CO = 275000;
%ch_ex_NO = 89020;


h0N2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'N2');
h0O2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'O2');
h0CO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'CO2');
h0H2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'H2O');
%h0CO = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'CO');
%h0NO = 0;

s0N2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'N2');
s0O2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'O2');
s0CO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'CO2');
s0H2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'H2O');
%s0CO = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'CO');
%s0NO = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'NO'); %!
% s0CO = 0;
% s0NO = 0;

hrN2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(3),'P',P(3),'N2')-h0N2;
hrO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(3),'P',P(3),'O2')-h0O2;
 if A(4) == 0
     hrH2O = 0;
 else
     hrH2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(3),'P',P(3),'H2O')-h0H2O;
 end
 
 if A(3) == 0
     hrCO2 = 0;
 else
     hrCO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(3),'P',P(3),'CO2')-h0CO2;
 end
 
srN2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(3),'P',P(3),'N2')-h0N2;
srO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(3),'P',P(3),'O2')-h0O2;
 if A(4) == 0
     srH2O = 0;
 else
     srH2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(3),'P',P(3),'H2O')-h0H2O;
 end
 
 if A(3) == 0
     srCO2 = 0;
 else
     srCO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(3),'P',P(3),'CO2')-h0CO2;
 end
 
hpN2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(4),'P',mol_f(4)*P(4),'N2')-h0N2;
hpO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(4),'P',mol_f(2)*P(4),'O2')-h0O2;
hpCO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(4),'P',mol_f(1)*P(4),'CO2')-h0CO2;
hpH2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(4),'P',mol_f(3)*P(4),'H2O')-h0H2O;
%hpCO = 0;
%hpNO = 0;

spN2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(4),'P',mol_f(4)*P(4),'N2')-s0N2;
spO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(4),'P',mol_f(2)*P(4),'O2')-s0O2;
spCO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(4),'P',mol_f(1)*P(4),'CO2')-s0CO2;
spH2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(4),'P',mol_f(3)*P(4),'H2O')-s0H2O;
%spCO = 0;
%spNO = 0;

%% mole number

n_fuel = 1;

nN2_r = ath*(1+EA)*Z(2);

nO2_r = ath*(1+EA)*Z(1);

nH2O_r = ath*(1+EA)*Z(4);

nCO2_r = ath*(1+EA)*Z(3);

H_fuel = n_fuel*(hf_fuel);

H_Air = nN2_r*(hrN2) + nO2_r*(hrO2) + nCO2_r*(hrCO2) + nH2O_r*(hrH2O);

Hproducts = nCO2_p*(hfCO2 + hpCO2)+nN2_p*(0 + hpN2)+nO2_p*(0 + hpCO2)+...
    nH2O_p*(hfH2O + hpH2O);

%Hproducts_prim = nCO2_p*(hpN2)+nN2_p*(hpN2)+nO2_p*(hpN2)+...
    %nH2O_p*(hpN2);

%Error_prim = Hproducts_prim - (H_Air + H_fuel);

Error = Hproducts - (H_Air + H_fuel); 

molp = (28.01*mol_f(4)+32*mol_f(2)+44.01*mol_f(1)+18.02*mol_f(3))/1000;
                                      
molAir = (32*A(1)+28.01*A(2)+44.01*A(3)+18.02*A(4))/1000; 
                                         
molfuel = n_fuel*((x*12)+(H))/1000;

sp_flue = ((spN2*mol_f(4))+(spO2*mol_f(2))+(spCO2*mol_f(1))+(spH2O*mol_f(3)))/molp;
    

AF = ((nO2_r+nO2_r+nH2O_r+nCO2_r)*28.5)/((x*12)+(H));

R =8.314;

hp_flue = ((hpN2*mol_f(4))+(hpO2*mol_f(2))+(hpCO2*mol_f(1))+(hpH2O*mol_f(3)) )/molp;
   
    
sr_Air = ((srN2*0.79) + (srO2*0.21))/molAir; 

hr_Air = ((hrN2*0.79) + (hrO2*0.21))/molAir;

phi_Ex_Air = (hr_Air - (T0*sr_Air));

phi_Ex_flue = ((hp_flue) - (T0*(sp_flue)));

ch_Ex_fuel = (n_fuel*ch_ex_fuel)/molfuel;


    ch_Ex_flue = ((mol_f(1)*ch_ex_CO2) + (R*T0*mol_f(1)*log(mol_f(1))))+...
    (mol_f(2)*ch_ex_O2) + (R*T0*mol_f(2)*log(mol_f(2)))+...
    (mol_f(3)*ch_ex_H2O) + (R*T0*mol_f(3)*log(mol_f(3)))+...
    (mol_f(4)*ch_ex_N2) + (R*T0*mol_f(4)*log(mol_f(4)))/molp;
   

    for i=1:1:4
        if A(i) == 0
            A2(i) = 1;
            A22(i) = 0;
        else
            A2(i) = A(i);
            A22(i) = A(i);
        end
    end
    
    ch_Ex_Air = ((A2(1)*ch_ex_O2) + (R*T0*A2(1)*log(A2(1))))+...
    (A2(2)*ch_ex_N2) + (R*T0*A2(2)*log(A2(2)))+...
    (A22(3)*ch_ex_CO2) + (R*T0*A2(3)*log(A2(3)))+...
    (A22(4)*ch_ex_H2O) + (R*T0*A2(4)*log(A2(4)))/molAir;
 
Ex(2) = phi_Ex_Air + ch_Ex_Air;

Ex(3) = ch_Ex_fuel;

Ex(4) = phi_Ex_flue + ch_Ex_flue;

B = ath*(1+EA)*Z;
end