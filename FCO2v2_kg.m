function [F_CO2, dpCO2] = FCO2v2_kg(pCO2_water, pCO2_atm, SST, SSS, K_CO2)
% MODIFIED FCO2v2 TO ALLOW USER TO PASS IN Kg
%======================================================================
% FCO2v2 - Calculate air-sea CO2 fluxes (Wanninkhof 2014; Weiss 1974)
%
% Author: Victor Ebolo Nkongo
% University of Douala / Institute of Fisheries and Aquatic Sciences
% 
% Version history:
%   - v2.0 (12/10/2025) Added automatic SST conversion (K → °C)
%   - v1.0 (07/06/2024) Initial release by Victor Ebolo Nkongo
%   - Original base: FCO2 (03/23/2015 by Cecilia Chapa-Balcorta)
%
% Copyright © 2024-2025 Victor Ebolo Nkongo
%======================================================================
%
% Syntax:
%   [Flux, dpCO2, K_CO2] = FCO2v2(pCO2_water, pCO2_atm, SST, SSS, u)
%
% Inputs:
%   pCO2_water - seawater pCO2 (µatm)
%   pCO2_atm   - atmospheric pCO2 (µatm)
%   SST        - sea surface temperature (°C or K)
%   SSS        - sea surface salinity
%   u          - wind speed (m/s)
%
% Outputs:
%   F_CO2 - air-sea CO2 flux (mmol m⁻² d⁻¹)
%   dpCO2 - difference in partial pressure (µatm)
%   K_CO2 - gas transfer velocity (cm h⁻¹)
%
% Reference:
%   - Wanninkhof, R. (2014). Relationship between wind speed and gas
%     exchange over the ocean revisited. *Limnology and Oceanography*.
%   - Weiss, R. F. (1974). Carbon dioxide in water and seawater: the 
%     solubility of a non-ideal gas. *Marine Chemistry*.
%======================================================================

    %Temperature conversion (Kelvin → Celsius)
    if mean(SST, 'omitnan') > 100  % assume data in Kelvin
        SST = SST - 273.15;
    end


    %ΔpCO2 (µatm)
    dpCO2 = pCO2_water - pCO2_atm;

    %CO2 solubility (mol kg⁻¹ atm⁻¹)
    a = KO_Weiss1974(SST, SSS);

    %Air-sea CO2 flux (mmol m⁻² d⁻¹)
    F_CO2 = 0.24 * K_CO2 .* a .* dpCO2;

end

% Subfunctions 

function Ko = KO_Weiss1974(SST, SSS)
    % Weiss (1974) CO2 solubility equation
    A = [-58.0931, 90.5069, 22.2940];
    B = [0.027766, -0.025888, 0.0050578];
    T = SST + 273.15; % Convert °C to K

    Ln_Ko = A(1) + (A(2).*(100./T)) + (A(3).*log(T./100)) + ...
            SSS .* (B(1) + B(2).*(T./100) + B(3).*(T./100).^2);

    Ko = exp(Ln_Ko);
end

