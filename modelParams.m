%% parameters for CO2SYS
params.SI = 5; % (umol/kgSW) from WOCE:https://www.nodc.noaa.gov/cgi-bin/OC5/WOA09F/woa09f.pl show less than 10 mmol/m^3 in most of the ocean
params.PO4 = 0.5;  % (umol/kgSW) from WOCE:https://www.nodc.noaa.gov/cgi-bin/OC5/WOA09F/woa09f.pl
params.NH4 = 0;  % (umol/kgSW) ammonium https://www.researchgate.net/figure/Seasonal-mean-surface-seawater-concentration-of-total-ammonium-NHxsw-simulated-by_fig2_346365160
params.H2S = 0;  % (umol/kgSW) usually small at the surface: https://www.researchgate.net/figure/Hydrogen-Sulphide-concentrations-in-the-Black-Sea_fig2_320416797
params.pHSC  = 1; % 1 = Total pH scale, 2 = Seawater scale
params.K1K2   = 10; % Constants from Leuker et al (2000) K1K2
params.KSO4    = 1; % Constants from Dickson (1990) KSO4
params.KF     = 2; % Constants from Perez & Fraga (1987) KF
params.BOR    = 2; % Lee et al (2010) TB
params.rho0 = 1024; %[kg/m^3]