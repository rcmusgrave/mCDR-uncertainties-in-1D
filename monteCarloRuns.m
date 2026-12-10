%% This code runs the 1D model in a 2000m deep ocean and assesses the sensitivity of the CDR 
%% calculation to a variety of model parameters simultaneously using a Monte Carlo approach
%% RCM Nov 2025



%% load CO2SYS parameters
modelParams
p = params;
makefig = 0;

p.fs = 14; p.fn = 'times';

%% directory
p.diname = 'monteCarlo-2000m-new';
if ~exist(p.diname,'dir')
    mkdir(p.diname)
end
copyfile([mfilename '.m'],[p.diname '/' mfilename '_' p.diname '.m']);

%% base model parameters
p.D = 2000; % depth
p.Tend = 50*365*24*3600; % total run time [s]

p.mld = 60;
p.mld_sig = 20;
p.lgkapUp = -2; % upper - fixed
p.lgkapPyc = -5; % or -4? This sets the deep diffusivity
p.lgkapPyc_sig = 1; % pycnocline
p.alk0 = 2300;
p.alk0_sig = 100;
p.dic0 = 2000;
p.dic0_sig = 25;
p.MTA = 100*p.rho0*20; % conc*dens*depth [mol/kg * kg/m3 * m] = [mol/m2]
p.pCO2atm = 450;
p.pCO2atm_sig = 5;
p.u = 6.64;
p.u_sig = 2;
p.T = 15;
p.T_sig = 5;
p.S = 32;
p.S_sig = 2;
p.Zdep = p.mld; % max depth of deployment
p.Zdep_sig = 20; % 

p.kg = calcKg(p.T,p.u);    
p.kg_sig = 4;

N = 100; % number of simulations to run
n = 1000; % number in normal distribution

pCO2atmdist = p.pCO2atm + p.pCO2atm_sig * randn(n,1);
ALKdist = p.alk0 + p.alk0_sig * randn(n,1);
pDICfit = [0.8527 72.0517]; % results from polyfit(alk,dic,2) for Revelle Factor >10, <11
%DICdist = p.dic0 + p.dic0_sig * randn(n,1);
DICdist = p.dic0_sig * randn(n,1);
Tdist = p.T + p.T_sig * randn(n,1);
Sdist = p.S + p.S_sig * randn(n,1);
udist = p.u + p.u_sig * randn(n,1);

lgkapdist = pearsrnd(p.lgkapPyc,p.lgkapPyc_sig,0.9,4,1,n); % this sets the deep diffusivity
bads = find(lgkapdist>p.lgkapUp);
lgkapdist(bads) = p.lgkapUp; % don't allow the pycnocline to be more diffusive than the ML

MLDdist = pearsrnd(p.mld,p.mld_sig,1,4,1,n);
bads = find(MLDdist < 10);
MLDdist(bads) = 10; % don't allow ML to be shallower than 10m


p.rname = 'monteCarlo_base';
[p] = initialize1D(p,makefig);
% first the perturbed condition
tic
%[ALK,DIC,F,TI,tiF]=diff1D_OAE(p.alkI,p.dicI,p.KAP,p.u+0*p.ti,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
[ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
% now the unperturbed (control) condition
tic
%[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE(p.alkIup,p.dicI,p.KAP,p.u+0*p.ti,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
[ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
toc
save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')


for ii = 1:251
    tic 
    disp([num2str(ii) ' of ' num2str(N) ' sims'])

    % Uncertain values
    p.pCO2atm = pCO2atmdist(randi(n)); % uatm
    p.alk0 = ALKdist(randi(n));
    p.dic0 = pDICfit(2)+pDICfit(1)*p.alk0 + DICdist(randi(n));
    %    p.dic0 = DICdist(randi(n));
    p.T = Tdist(randi(n));
    p.S = Sdist(randi(n));
    p.u = udist(randi(n));
    p.lgkapPyc = lgkapdist(randi(n));
    p.mld = MLDdist(randi(n));
    Zdepdist = pearsrnd(p.mld*1.1,p.Zdep_sig,1,4,1,n); % want about 50% of the possible deployments to be below the MLD
    p.Zdep = Zdepdist(randi(n));
    if(p.Zdep<p.dz) % model resolution is 20m
        p.Zdep = p.dz;
    end
    p.Zdep = round(p.Zdep/p.dz)*p.dz; % make the deployment depth equal to an integer number of grid points

    %% incorporating uncertainty in kg
    % calculate the central kg for this T and wind speed
    p.kg = calcKg(p.T,p.u); % cm/hr
    % now use this and the prescribed SD get a distribution in kg
    kgdist = p.kg + p.kg_sig * randn(n,1);
    % randomly select a value from that distribution
    p.kg = kgdist(randi(n));
    if(p.kg<0)
        disp('p.kg < 0: skipping')
        continue
    end
    disp(['p.Zdep = ' num2str(p.Zdep) '; p.mld = ' num2str(p.mld)])

    
    p.rname = ['monteCarlo_' num2str(ii,'%05g')];
    [p] = initialize1D(p,makefig);
    % first the perturbed condition

    
    tic
    %    [ALK,DIC,F,TI,tiF]=diff1D_OAE(p.alkI,p.dicI,p.KAP,p.u+0*p.ti,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
    [ALK,DIC,F,TI,tiF]=diff1D_OAE_kg(p.alkI,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
    toc
    % now the unperturbed (control) condition
    tic
    %    [ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE(p.alkIup,p.dicI,p.KAP,p.u+0*p.ti,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
    [ALKup,DICup,Fup,TIup,tiFup]=diff1D_OAE_kg(p.alkIup,p.dicI,p.KAP,p.kg,p.T+0*p.ti,p.S+0*p.ti,p.ti,p.zC,p);
    toc
    save([p.diname '/1Dout-' p.rname '.mat'],'ALK','DIC','F','TI','tiF','ALKup','DICup','Fup','TIup','tiFup','p')

end

function [p] = initialize1D(p,makefig)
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

    alkD = p.alk0; % [umol/kgSW]
    p.alkI = alkD*ones(nz,1);

    if(p.Zdep<=p.mld)
        depThick = p.Zdep;
        alkU = p.alk0 + p.MTA/(p.rho0*depThick);
        p.alkI(p.zC>=-p.Zdep) = alkU;        
    else
        depThick = 60;
        alkU = p.alk0 + p.MTA/(p.rho0*depThick);
        [~,depind] = min(abs(p.Zdep+p.zC));
        p.alkI(depind:depind+2) = alkU;
    end
    
    p.alkIup = ones(nz,1)*alkD; % unperturbed alkalinity profile
    

    disp(['Total Alk: ' num2str(sum(p.alkI-p.alkIup))])
   
    if(makefig)
        %% setup figure

        figure
        set(gcf,'paperpositionmode','auto','color','w','position',[560   154   609   694])
        subplot('position',[0.1 0.1 0.35 0.8])
        plot(p.alkI,p.zC,'k.','markersize',10)
        hold on; grid on
        plot(p.alkIup,p.zC,'r')
        plot(p.dicI,p.zC,'b.','markersize',10)
        legend('Intervention ALK','Baseline ALK','Intervention & Baseline DIC','location','southeast')
        xlabel('Initial ALK/DIC')
        title(['Total added ALK = ' num2str(sum(p.alkI)-sum(p.alkIup)) 'mol/kg'])
        ylabel('z [m]')

        subplot('position',[0.55 0.1 0.35 0.8])
        plot(log10(p.kap),p.zC)
        grid on
        xlim([-7 0])
        xlabel('log10(kappa)')
        ylabel('z [m]')

        descr = [mfilename ': initial conditions'];
        plotLabelRCM(descr,p.fs,p.fn)

        print('-dpng',[p.diname '/modelInput-' p.rname '.png'])
        close
    end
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
