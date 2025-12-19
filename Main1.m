function [Q_dot,W_gt,EA,Error,y,mol_f,prop,Ext,Eff,Ex_d_total,B] = Main1(RP,x,T0,P0,eta_ac,eta_gt,eta_cc,Power,A,EA,GTIT)
%eta_cc = 0.98;
%% CxHy + ath(1+EA)((Z(1)O2+Z(2)N2+Z(3)CO2+Z(4)H2O) ==> aCO2 + bO2 +cH2O + dN2
%%Input parameters

H = 2*x + 2;

Z(1) = 1;
Z(2) = A(2)/A(1);
Z(3) = A(3)/A(1);
Z(4) = A(4)/A(1);

[TC,PC,hC,sC,Ex_comp,W_comp] = compressor(T0,P0,RP,eta_ac);

%EA = fzero(@ (EA)Combustion2_1(EA,RP,T0,P0,GTIT,x,eta_ac,A),3);
%GTIT = fzero(@ (Tad)Combustion2_2(Tad,EA,RP,T0,P0,x,eta_ac,A),1600);

[Q_dot,y,mol_f,Ex_c,ch_Ex_flue,AF,hp_flue,sp_flue,phi_Ex_flue(1),ch_Ex_Air,ch_Ex_fuel,B]=Combustion1(GTIT,EA,RP,T0,P0,x,eta_ac,A);


[Tisen] = fzero(@ (Tisen) isentropic(Tisen,RP,GTIT,mol_f,T0,P0,eta_gt),GTIT-400);


[Error(2),w_gt,houtact_flue]=isentropic(Tisen,RP,GTIT,mol_f,T0,P0,eta_gt);


[Tout]= fzero(@ (Tout) Turbine(Tout,houtact_flue,w_gt,mol_f,ch_Ex_flue,AF,T0,P0,Power),GTIT-400);


[Error(3),W_gt,Ex_t,m_dot_f,m_dot_Air,hout_flue,sout_flue,phi_Ex_flue(2)]= Turbine(Tout,houtact_flue,w_gt,mol_f,ch_Ex_flue,AF,T0,P0,Power);


molp = (28.01*mol_f(4)+32*mol_f(2)+44.01*mol_f(1)+18.02*mol_f(3))/1000; 
   
Molf = ((x*12)+(H))/1000;
 
molAir = (32*A(1)+28.01*A(2)+44.01*A(3)+18.02*A(4))/1000; 

Ex(1) = m_dot_Air*Ex_comp(1);
Ex(2) = m_dot_Air*Ex_comp(2);                                       
Ex(3) = m_dot_f*Ex_c(3);
Ex(4) =(m_dot_Air+m_dot_f)*Ex_c(4);
Ex(5) =(m_dot_Air+m_dot_f)*Ex_t;

%nfuel = m_dot_f/(((x*12)+(H))/1000);

% m_NO = (nfuel*y(6)*0.030);
% 
% m_CO = (nfuel*y(2)*0.028);

prop (1,1) = PC(1)/1000;
prop (1,2) = TC(1);
prop (1,3) = hC(1)/1000;
prop (1,4) = sC(1)/1000;
prop (1,5) = m_dot_Air;

prop (2,1) = PC(2)/1000;
prop (2,2) = TC(2);
prop (2,3) = hC(2)/1000;
prop (2,4) = sC(2)/1000;
prop (2,5) = m_dot_Air;

if x==1
 f = 'METHANE';
 LHV = 50050*1000; %J/kg
end

if x==2
 f = 'ETHANE';
 LHV = 47520*1000;
end

if x==3
 f = 'PROPANE';
 LHV = 46340*1000;
end

if x==4
 f = 'BUTANE';
 LHV = 45370*1000;
end

if x== 5||x==8
 f = 'OCTANE';
 LHV = 44430*1000;
end

prop (3,1) = 101.325;
prop (3,2) = 298.15;
prop (3,3) = (py.CoolProp.CoolProp.PropsSI('H','T',prop (3,2),'P',prop (3,1)*1000,f)/1000);
prop (3,4) = (py.CoolProp.CoolProp.PropsSI('S','T',prop (3,2),'P',prop (3,1)*1000,f)/1000);
prop (3,5) = m_dot_f;

prop (4,1) = prop (2,1);
prop (4,2) = GTIT;
prop (4,3) = ((hp_flue)/(1000));
prop (4,4) = ((sp_flue)/(1000));
prop (4,5) = m_dot_f + m_dot_Air;

prop (5,1) = 101.325;
prop (5,2) = Tout;
prop (5,3) = ((hout_flue)/(1000));
prop (5,4) = ((sout_flue)/(1000));
prop (5,5) = m_dot_f + m_dot_Air;

%% physical exergy

Ext(1,1) = (Ex_comp(1))/1000;
Ext(1,2) = (ch_Ex_Air)/(1000*molAir);
Ext(1,3) = Ext(1,1) + Ext(1,2);

Ext(2,1) = (Ex_comp(2))/1000;
Ext(2,2) = (ch_Ex_Air)/(1000*molAir);
Ext(2,3) = Ext(2,1) + Ext(2,2);

Ext(3,1) = 0;
Ext(3,2) = (ch_Ex_fuel)/(1000*Molf);
Ext(3,3) = Ext(3,1) + Ext(3,2);

Ext(4,1) = (phi_Ex_flue(1))/1000;
Ext(4,2) = (ch_Ex_flue)/(1000*molp);
Ext(4,3) = Ext(4,1) + Ext(4,2);

Ext(5,1) = (phi_Ex_flue(2))/1000;
Ext(5,2) = (ch_Ex_flue)/(1000*molp);
Ext(5,3) = Ext(5,1) + Ext(5,2);

%% Exergy Destrution +Eff of components
% compressor
W_Aircomp = m_dot_Air*W_comp;
Ex_d_ac = (Ex(1) + W_Aircomp - Ex(2))/1000;
comp_ex_eff = ((Ex(2) - Ex(1))/W_Aircomp);
% combustion Chamber
Ex_d_CC = (Ex(2) +  Ex(3) - Ex(4))/1000;
CC_ex_eff = (Ex(4) - Ex(2))/Ex(3);
% Turbine
W_T = 100*1000000;
Ex_d_T = (Ex(4) -  W_T - Ex(5))/1000;
Turbine_ex_eff = W_T/(Ex(4) - Ex(5));

Ex_d_total = (Ex_d_ac+Ex_d_CC+Ex_d_T)/1000; %MW

ex_eff = ((W_T - W_Aircomp)/Ex(3));
en_eff = ((W_T - W_Aircomp)/(LHV*m_dot_f));

Eff(1,1) = en_eff;
Eff(2,1) = eta_gt;
Eff(3,1) = eta_ac;
Eff(4,1) = eta_cc;

Eff(1,2) = ex_eff;
Eff(2,2) = Turbine_ex_eff;
Eff(3,2) = comp_ex_eff;
Eff(4,2) = CC_ex_eff;


end
