%% This code runs the 1D model in a 2000m deep ocean and assesses the sensitivity of the CDR calculation
%% to a variety of model parameters
%% RCM Nov 2025
%% RCM Sep 2026:  modified to include sensitivity to time varying DIC


%% load CO2SYS parameters
modelParams
p = params;

p.fs = 14; p.fn = 'times';


%% directory
p.diname = 'mld-sensitivities-2000m';
if ~exist(p.diname,'dir')
    mkdir(p.diname)
end
copyfile([mfilename '.m'],[p.diname '/' mfilename '_' p.diname '.m']);


%% base model parameters
p.D = 2000; % depth
p.Tend = 50*365*24*3600; % total run time [s]
p.mld = 60;
p.lgkapUp = -2; % upper
p.lgkapPyc = -5; % pycnocline (this is really the deep diffusivity)
p.alk0 = 2300;
p.dic0 = 2000;
p.MTA = 100*p.rho0*20; % conc*dens*depth [mol/kg * kg/m3 * m] = [mol/m2]
p.pCO2atm = 450;
p.T = 15;
p.S = 32;
p.Zdep = p.mld*0.95; % max depth of deployment
p.u = 6.64;
p.kg = calcKg(p.T,p.u);    % cm/hr

p.rname = 'sensitivity_KAPseasonal';
[p] = initialize1DKAP(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')


p.rname = 'sensitivity_KAPseasonal+20';
p.mld = p.mld+20;
[p] = initialize1DKAP(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.mld = p.mld - 20;

p.rname = 'sensitivity_KAPseasonal-20';
p.mld = p.mld-20;
[p] = initialize1DKAP(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.mld = p.mld + 20;

return
p.rname = 'sensitivity_DICseasonal+100';
p.dic0 = p.dic0 + 50;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg_dic(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg_dic(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.dic0 = p.dic0 - 50;

p.rname = 'sensitivity_DICseasonal-100';
p.dic0 = p.dic0 - 50;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg_dic(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg_dic(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.dic0 = p.dic0 + 50;


return
% p.rname = 'sensitivity_base';
% [p] = initialize1D(p);

% % first the perturbed condition
% tic
% [ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
% toc
% % now the unperturbed (control) condition
% tic
% [ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
% toc
% save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')


% p.rname = 'sensitivity_DIC+50';
% p.dic0 = p.dic0 + 50;
% [p] = initialize1D(p);
% % first the perturbed condition
% tic
% [ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
% toc
% % now the unperturbed (control) condition
% tic
% [ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
% toc
% save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
% p.dic0 = p.dic0 - 50;

p.rname = 'sensitivity_DIC-50';
p.dic0 = p.dic0 - 50;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.dic0 = p.dic0 + 50;

p.rname = 'sensitivity_ALK+50';
p.alk0 = p.alk0 + 50;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.alk0 = p.alk0 - 50;

p.rname = 'sensitivity_ALK-50';
p.alk0 = p.alk0 - 50;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.alk0 = p.alk0 + 50;



p.rname = 'sensitivity_kg-4';
p.kg = p.kg-4;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.kg = p.kg+4;

p.rname = 'sensitivity_kg+4';
p.kg = p.kg+4;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.kg = p.kg-4;

p.rname = 'sensitivity_lgkap-1';
p.lgkapPyc = p.lgkapPyc - 1;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.lgkapPyc = p.lgkapPyc + 1;

p.rname = 'sensitivity_lgkap+1';
p.lgkapPyc = p.lgkapPyc + 1;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.lgkapPyc = p.lgkapPyc - 1;


p.rname = 'sensitivity_Temp+5';
p.T = p.T + 5;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.T = p.T - 5;

p.rname = 'sensitivity_Temp-5';
p.T = p.T - 5;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.T = p.T + 5;

p.rname = 'sensitivity_Sal+2';
p.S = p.S + 2;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.S = p.S - 2;

p.rname = 'sensitivity_Sal-2';
p.S = p.S - 2;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.S = p.S + 2;

p.rname = 'sensitivity_patm+5';
p.pCO2atm = p.pCO2atm + 5;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.pCO2atm = p.pCO2atm - 5;

p.rname = 'sensitivity_patm-5';
p.pCO2atm = p.pCO2atm - 5;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.pCO2atm = p.pCO2atm + 5;

p.rname = 'sensitivity_uwind-2';
p.u = p.u - 2;
p.kg = calcKg(p.T,p.u);    % cm/hr
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.u = p.u + 2;
p.kg = calcKg(p.T,p.u);    % cm/hr

p.rname = 'sensitivity_uwind+2';
p.u = p.u + 2;
p.kg = calcKg(p.T,p.u);    % cm/hr
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.u = p.u - 2;
p.kg = calcKg(p.T,p.u);    % cm/hr

p.rname = 'sensitivity_mld+20';
p.mld = p.mld + 20;
p.Zdep = p.mld;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.mld = p.mld - 20;
p.Zdep = p.mld;

p.rname = 'sensitivity_mld-20';
p.mld = p.mld - 20;
p.Zdep = p.mld;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.mld = p.mld + 20;
p.Zdep = p.mld;

p.rname = 'sensitivity_Zdep+20';
p.Zdep = p.Zdep + 20;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.Zdep = p.Zdep - 20;

p.rname = 'sensitivity_Zdep+40';
p.Zdep = p.Zdep + 40;
[p] = initialize1D(p);
% first the perturbed condition
tic
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')
p.Zdep = p.Zdep - 40;

function [p] = initialize1D(p)
    % vertical grid
    %nz = 100; % grid points
    p.zF = [-p.D:20:0]'; %linspace(-p.D,0,nz)';
    p.zC = 0.5*(p.zF(1:end-1)+p.zF(2:end));
    nz = length(p.zC);
    p.dz = mean(diff(p.zC));
    
    % timestepping and file saving
    dt = 10*3600;           % timestep [s] (check stability for CN)
    nt = p.Tend/dt+1;
    p.ti = 0:dt:(nt-1)*dt;
    p.DT = 10*3600;

    %% diffusivity

    dlgkap = p.lgkapUp-p.lgkapPyc;

    %lgkap = (1+tanh((z+mld)/4))*dlgkap/2 + lgkap0; - z*(lgkap0-lgkapPyc)/bs.D ;%- (1+tanh(z+2))*(dkap+kap0/2);
    %lgkap = (1+tanh((p.z+p.mld)/4))*dlgkap/2 - dlgkap + p.lgkapUp - p.z*(p.lgkapUp-p.lgkapPyc)/p.D;
    lgkap = tanh((p.zC+p.mld)/4)*dlgkap/2+dlgkap/2+p.lgkapPyc;
    p.kap = 10.^lgkap;

    p.KAP = repmat(p.kap,1,nt)';

    % numerical stability check:
    disp(['dz^2/max(kap) = ' num2str(p.dz^2/max(p.kap(:))) ' ?> dt = ' num2str(dt)])

    %% initial akalinity and dic profiles
    p.dicI = ones(nz,1)*p.dic0; % [umol/kgSW]

    depThick = 60; % 3*dz
    alkU = p.alk0 + p.MTA/(p.rho0*depThick);    % [umol/kgSW] (these are the units required by CO2SYS)
    %    alkU = p.alk0 + p.MTA/(p.rho0*p.mld);    % [umol/kgSW] (these are the units required by CO2SYS) 
    alkD = p.alk0; % [umol/kgSW]


    p.alkI = alkD*ones(nz,1);
    [~,depind] = min(abs(p.Zdep+p.zC));
    p.alkI(depind:depind+2) = alkU;

    p.alkI2 = alkD*ones(nz,1);
    [~,depind] = min(abs((p.Zdep+20)+p.zC));
    p.alkI2(depind:depind+2) = alkU;

    p.alkI3 = alkD*ones(nz,1);
    [~,depind] = min(abs((p.Zdep+40)+p.zC));
    p.alkI3(depind:depind+2) = alkU;
%    p.alkI(p.zC>=-p.Zdep) = alkU;
    
    %dalk = alkU - alkD;

    %p.alkI = (1+tanh((p.z+p.Zdep)/2))*dalk/2 + alkD; % - (1+tanh(z+2))*(dalk+alkD/2);
    %    p.alkI = (1+tanh((p.z+p.mld)/2))*dalk/2 + alkD; % - (1+tanh(z+2))*(dalk+alkD/2);

    p.alkIup = ones(nz,1)*alkD; % unperturbed alkalinity profile

    disp(num2str(sum(p.alkI)))

    %% setup figure
    figure
    set(gcf,'paperpositionmode','auto','color','w','position',[67 542 940 877])
    subplot('position',[0.1 0.1 0.35 0.8])
    pl1= plot(p.alkIup-2300,p.zC,'r','linewidth',2);
    hold on; grid on

    pl3 = plot(p.alkI2-2300,p.zC,'color',[90 90 90]/256,'linewidth',1);
    pl4 = plot(p.alkI3-2300,p.zC,'color',[180 180 180]/256,'linewidth',1);
    pl2 = plot(p.alkI-2300,p.zC,'k','linewidth',1);
    pl5 = plot(p.dicI-2000,p.zC,'b--','linewidth',2);
    legend([pl1 pl2 pl5],'Baseline TA','Intervention TA','Intervention & Baseline DIC','location','southeast')
    xlabel('Initial TA/DIC [$\mu$mol/kg]','interpreter','latex')
    ylabel('z [m]')
    xlim([-0.5 50])
    title('Initial DIC and TA anomalies')
    %    title(['Total added ALK = ' num2str(sum(p.alkI)-sum(p.alkIup)) 'mol/kg'])
    text(0.9,0.95,'a)','units','normalized','fontsize',16,'fontname','times')
    set(gca,'fontsize',18,'fontname','times')
    
    subplot('position',[0.57 0.1 0.35 0.8])
    plot(log10(p.kap),p.zC,'k','linewidth',2)
    grid on
    xlim([-7 0])
    xlabel('log10($\kappa$)','interpreter','latex')
    ylabel('z [m]')
    text(0.9,0.95,'b)','units','normalized','fontsize',16,'fontname','times')
    set(gca,'fontsize',18,'fontname','times')


    descr = [mfilename ': initial conditions'];
    plotLabelRCM(descr,p.fs,p.fn)

    print('-dpng',[p.diname '/modelInput-' p.rname '.png'])
    close

end

function [p] = initialize1DKAP(p)
    % vertical grid
    %nz = 100; % grid points
    p.zF = [-p.D:20:0]'; %linspace(-p.D,0,nz)';
    p.zC = 0.5*(p.zF(1:end-1)+p.zF(2:end));
    nz = length(p.zC);
    p.dz = mean(diff(p.zC));
    
    % timestepping and file saving
    dt = 10*3600;           % timestep [s] (check stability for CN)
    nt = p.Tend/dt+1;
    p.ti = 0:dt:(nt-1)*dt;
    p.DT = 10*3600;

    %% diffusivity

    dlgkap = p.lgkapUp-p.lgkapPyc;

    %lgkap = (1+tanh((z+mld)/4))*dlgkap/2 + lgkap0; - z*(lgkap0-lgkapPyc)/bs.D ;%- (1+tanh(z+2))*(dkap+kap0/2);
    %lgkap = (1+tanh((p.z+p.mld)/4))*dlgkap/2 - dlgkap + p.lgkapUp - p.z*(p.lgkapUp-p.lgkapPyc)/p.D;

    %lgkap = tanh((p.zC+p.mld)/4)*dlgkap/2+dlgkap/2+p.lgkapPyc;
    %p.kap = 10.^lgkap;

    omyr = 2*pi/(24*365*3600);
    for ii = 1:length(p.ti)
        z0 = p.mld+20*sin(omyr*p.ti(ii));
        lgkap = tanh((p.zC+z0)/4)*dlgkap/2+dlgkap/2+p.lgkapPyc;
        p.KAP(ii,:) = 10.^lgkap;
    end



    % numerical stability check:
    disp(['dz^2/max(kap) = ' num2str(p.dz^2/max(p.KAP(:))) ' ?> dt = ' num2str(dt)])

    %% initial akalinity and dic profiles
    p.dicI = ones(nz,1)*p.dic0; % [umol/kgSW]

    depThick = 60; % 3*dz
    alkU = p.alk0 + p.MTA/(p.rho0*depThick);    % [umol/kgSW] (these are the units required by CO2SYS)
    %    alkU = p.alk0 + p.MTA/(p.rho0*p.mld);    % [umol/kgSW] (these are the units required by CO2SYS) 
    alkD = p.alk0; % [umol/kgSW]


    p.alkI = alkD*ones(nz,1);
    [~,depind] = min(abs(p.Zdep+p.zC));
    p.alkI(depind:depind+2) = alkU;

    p.alkI2 = alkD*ones(nz,1);
    [~,depind] = min(abs((p.Zdep+20)+p.zC));
    p.alkI2(depind:depind+2) = alkU;

    p.alkI3 = alkD*ones(nz,1);
    [~,depind] = min(abs((p.Zdep+40)+p.zC));
    p.alkI3(depind:depind+2) = alkU;
%    p.alkI(p.zC>=-p.Zdep) = alkU;
    
    %dalk = alkU - alkD;

    %p.alkI = (1+tanh((p.z+p.Zdep)/2))*dalk/2 + alkD; % - (1+tanh(z+2))*(dalk+alkD/2);
    %    p.alkI = (1+tanh((p.z+p.mld)/2))*dalk/2 + alkD; % - (1+tanh(z+2))*(dalk+alkD/2);

    p.alkIup = ones(nz,1)*alkD; % unperturbed alkalinity profile

    disp(num2str(sum(p.alkI)))

    %% setup figure
    figure
    set(gcf,'paperpositionmode','auto','color','w','position',[67 542 940 877])
    subplot('position',[0.1 0.1 0.35 0.8])
    pl1= plot(p.alkIup-2300,p.zC,'r','linewidth',2);
    hold on; grid on

    pl3 = plot(p.alkI2-2300,p.zC,'color',[90 90 90]/256,'linewidth',1);
    pl4 = plot(p.alkI3-2300,p.zC,'color',[180 180 180]/256,'linewidth',1);
    pl2 = plot(p.alkI-2300,p.zC,'k','linewidth',1);
    pl5 = plot(p.dicI-2000,p.zC,'b--','linewidth',2);
    legend([pl1 pl2 pl5],'Baseline TA','Intervention TA','Intervention & Baseline DIC','location','southeast')
    xlabel('Initial TA/DIC [$\mu$mol/kg]','interpreter','latex')
    ylabel('z [m]')
    xlim([-0.5 50])
    title('Initial DIC and TA anomalies')
    %    title(['Total added ALK = ' num2str(sum(p.alkI)-sum(p.alkIup)) 'mol/kg'])
    text(0.9,0.95,'a)','units','normalized','fontsize',16,'fontname','times')
    set(gca,'fontsize',18,'fontname','times')
    
    subplot('position',[0.57 0.1 0.35 0.8])
    [~,ind] = min(abs(p.ti-365*24*3600));
    plot(log10(p.KAP(1:ind,:)),p.zC,'k','linewidth',2)
    grid on
    xlim([-7 0])
    xlabel('log10($\kappa$)','interpreter','latex')
    ylabel('z [m]')
    text(0.9,0.95,'b)','units','normalized','fontsize',16,'fontname','times')
    set(gca,'fontsize',18,'fontname','times')


    descr = [mfilename ': initial conditions'];
    plotLabelRCM(descr,p.fs,p.fn)

    print('-dpng',[p.diname '/modelInput-' p.rname '.png'])
    close

end


function [kg] = calcKg(T,u)
    Sc = Schmidt_CO2(T);

    % Gas transfer velocity (cm h⁻¹)
    kg = 0.251 .* (u.^2) .* ((Sc / 660) .^ -0.5);

end

function Sc = Schmidt_CO2(SST)
    % Schmidt number for CO2 (salinity = 35, -2°C to 40°C)
    A = 2116.8; B = -136.25; C = 4.7353; D = -0.092307; E = 0.0007555;
    Sc = A + B.*SST + C.*SST.^2 + D.*SST.^3 + E.*SST.^4;
end
