function [Error,W_gt,houtac_flue]=isentropic(Tout,RP,GTIT,mol_f,T0,P0,eta_gt)

%T0 = 298.15;
%P0 = 101325;
%eta_gt = 0.88;
Pin = P0*RP;

h0N2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'N2');
h0O2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'O2');
h0CO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'CO2');
h0H2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'H2O');
%h0CO = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'CO');
%h0NO = 0;

hinN2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',GTIT,'P',mol_f(4)*Pin,'N2')-h0N2;
hinO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',GTIT,'P',mol_f(2)*Pin,'O2')-h0O2;
hinCO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',GTIT,'P',mol_f(1)*Pin,'CO2')-h0CO2;
hinH2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',GTIT,'P',mol_f(3)*Pin,'H2O')-h0H2O;
%hinCO = 0;
%hinNO = 0;

s0N2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'N2');
s0O2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'O2');
s0CO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'CO2');
s0H2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'H2O');
%s0CO = 0;
%s0NO = 0; 

sinN2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',GTIT,'P',mol_f(4)*Pin,'N2')-s0N2;
sinO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',GTIT,'P',mol_f(2)*Pin,'O2')-s0O2;
sinCO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',GTIT,'P',mol_f(1)*Pin,'CO2')-s0CO2;
sinH2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',GTIT,'P',mol_f(3)*Pin,'H2O')-s0H2O;
% sinCO = 0;
% sinNO = 0;

molp = (28.01*mol_f(4)+32*mol_f(2)+44.01*mol_f(1)+18.02*mol_f(3))/1000;

sin_flue = ((sinN2*mol_f(4))+(sinO2*mol_f(2))+(sinCO2*mol_f(1))+(sinH2O*mol_f(3)))/molp;

hin_flue = ((hinN2*mol_f(4))+(hinO2*mol_f(2))+(hinCO2*mol_f(1))+(hinH2O*mol_f(3)))/molp;
    

houtN2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(4)*P0,'N2')-h0N2;
houtO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(2)*P0,'O2')-h0O2;
houtCO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(1)*P0,'CO2')-h0CO2;
houtH2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(3)*P0,'H2O')-h0H2O;
houtCO = 0;
houtNO = 0;

soutN2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(4)*P0,'N2')-s0N2;
soutO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(2)*P0,'O2')-s0O2;
soutCO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(1)*P0,'CO2')-s0CO2;
soutH2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(3)*P0,'H2O')-s0H2O;
soutCO = 0;
soutNO = 0;

sout_flue = ((soutN2*mol_f(4))+(soutO2*mol_f(2))+(soutCO2*mol_f(1))+(soutH2O*mol_f(3)))/molp;
    
hout_flue = ((houtN2*mol_f(4))+(houtO2*mol_f(2))+(houtCO2*mol_f(1))+(houtH2O*mol_f(3)))/molp;

Error = sin_flue - sout_flue;

Molp = (28.01*mol_f(4)+32*mol_f(2)+44.01*mol_f(1)+18.02*mol_f(3))/1000; %kg/mol
    
w_gt = (eta_gt*(hin_flue - hout_flue)); %j/kg

houtac_flue = hin_flue - w_gt;

W_gt = w_gt/Molp;

end
