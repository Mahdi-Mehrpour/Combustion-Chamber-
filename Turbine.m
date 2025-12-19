function [Error,W_gt,Ex,m_dot_f,m_dot_Air,hout_flue,sout_flue,phi_Ex_flue] = Turbine(Tout,houtact_flue,w_gt,mol_f,ch_Ex_flue,AF,T0,P0,Power)

%T0 = 298.15;
%P0 = 101325;

h0N2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'N2');
h0O2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'O2');
h0CO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'CO2');
h0H2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'H2O');
% h0CO = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'CO');
% h0NO = 0;

s0N2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'N2');
s0O2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'O2');
s0CO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'CO2');
s0H2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'H2O');
% s0CO = 0;
% s0NO = 0; 


houtN2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(4)*P0,'N2')-h0N2;
houtO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(2)*P0,'O2')-h0O2;
houtCO2 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(1)*P0,'CO2')-h0CO2;
houtH2O = py.CoolProp.CoolProp.PropsSI('Hmolar','T',Tout,'P',mol_f(3)*P0,'H2O')-h0H2O;
% houtCO = 0;
% houtNO = 0;

soutN2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(4)*P0,'N2')-s0N2;
soutO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(2)*P0,'O2')-s0O2;
soutCO2 = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(1)*P0,'CO2')-s0CO2;
soutH2O = py.CoolProp.CoolProp.PropsSI('Smolar','T',Tout,'P',mol_f(3)*P0,'H2O')-s0H2O;
% soutCO = 0;
% soutNO = 0;

molp = (28.01*mol_f(4)+32*mol_f(2)+44.01*mol_f(1)+18.02*mol_f(3))/1000; 
    
sout_flue = ((soutN2*mol_f(4))+(soutO2*mol_f(2))+(soutCO2*mol_f(1))+(soutH2O*mol_f(3)))/molp;
   
hout_flue = ((houtN2*mol_f(4))+(houtO2*mol_f(2))+(houtCO2*mol_f(1))+(houtH2O*mol_f(3)))/molp;

phi_Ex_flue = ((hout_flue) - (T0*(sout_flue)));

Ex = phi_Ex_flue + ch_Ex_flue;

Error = hout_flue - houtact_flue;

W_gt = w_gt;

m_dot = (Power*1000000)/W_gt;

m_dot_f = m_dot/(AF +1);

m_dot_Air = AF*m_dot_f;

end