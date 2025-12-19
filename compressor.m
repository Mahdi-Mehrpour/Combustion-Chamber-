function[T,P,h,s,Ex_comp,W_comp] = compressor(T0,P0,RP,eta_ac)
% T0 = 298.15;
% p0 = 101325;
h0 = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T0,'P',P0,'Air');           %J/kmol
s0 = py.CoolProp.CoolProp.PropsSI('Smolar','T',T0,'P',P0,'Air');           %J/kmol.K
%% state 1
T(1) = T0;
P(1) = P0;
h(1) = py.CoolProp.CoolProp.PropsSI('Hmolar','T',T(1),'P',P(1),'Air');     %J/kmol
s(1) = py.CoolProp.CoolProp.PropsSI('Smolar','T',T(1),'P',P(1),'Air');     %J/kmol.K
%eta_ac = 0.81;
Ex_comp(1) = (h(1)- h0)- T0*(s(1)- s0);                                    %J/kmol.K
%% state 2
P(2) = RP*P(1);                                                            %pa
h2s = py.CoolProp.CoolProp.PropsSI('Hmolar','Smolar',s(1),'P',P(2),'Air'); %J/kmol
W_ideal = h2s-h(1);                                                        %J/kmol
W_ac = W_ideal/eta_ac;                                                     %J/kmol
h(2) = h(1)+W_ac;                                                          %J/kmol  
s(2) = py.CoolProp.CoolProp.PropsSI('Smolar','Hmolar',h(2),'P',P(2),'Air');%J/kmol.K
T(2) = py.CoolProp.CoolProp.PropsSI('T','Hmolar',h(2),'P',P(2),'Air');     %K 
W_comp = h(2) - h(1);                                                      %J/kmol
Ex_comp(2) = (h(2)- h0)- T0*(s(2)- s0);                                    %J/kmol.K

end
