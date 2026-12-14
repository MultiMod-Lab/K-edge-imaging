%% ================================================================
% DUAL-ENERGY TWO-BASIS DECOMPOSITION
%
% Inputs:
%   output_W-vs_Er_2_sorted(1).txt
%   output_Ce-vs_MO_2_sorted.txt
%   carbon.txt
%   Zinc.txt
%
% Outputs:
%   Carbon basis fraction 32x32
%   Zinc basis fraction 32x32
%   Electron density 32x32
%   Zeff basis proxy 32x32
%
% IMPORTANT:
% This reproduces the basis-ratio approach used in the previous
% calculation. It is NOT yet an absolute Zeff according to a unique
% physical definition.
%
% ================================================================

clear;
clc;
close all;


%% ================================================================
% 1. FILES
% ================================================================

baseDir = fileparts(mfilename('fullpath'));   % carpeta tarea3
if isempty(baseDir), baseDir = pwd; end

escenario = 'T2';                             % 'T1' o 'T2'
dataDir   = fullfile(baseDir,'datos',escenario);
tableDir  = fullfile(baseDir,'tablas');
outDir = fullfile(baseDir,'resultados','4_filtros',['4F_RS12-34_' escenario]);
if ~exist(outDir,'dir'), mkdir(outDir); end

file_1 = fullfile(dataDir,['output_raw_Ce-Mo_' escenario '.txt']);
file_2 = fullfile(dataDir,['output_raw_Dy-Ce_' escenario '.txt']);
file_3 = fullfile(dataDir,['output_raw_Er-Dy_' escenario '.txt']);
file_4 = fullfile(dataDir,['output_raw_W-Er_' escenario '.txt']);

fileC  = fullfile(tableDir,'carbon.txt');
fileZn = fullfile(tableDir,'Zinc.txt');


%% ================================================================
% 2. PARAMETERS
% ================================================================

Nseconds = 1024;

thetaMin = 110;
thetaMax = 180;

Emin = 0.001;      % MeV
Emax = 0.130;      % MeV

mc2 = 0.511;       % electron rest energy, MeV

% Assumed sample thickness
L = 5.0;           % cm


%% ================================================================
% 3. BASIS MATERIAL PARAMETERS
% ================================================================

NA = 6.02214076e23;


% Carbon
rho_C = 2.267;     % g/cm^3
Z_C   = 6;
M_C   = 12.011;    % g/mol


% Zinc
rho_Zn = 7.14;     % g/cm^3
Z_Zn   = 30;
M_Zn   = 65.38;    % g/mol


% Electron densities

rho_e_C = ...
    rho_C * NA * Z_C / M_C;

rho_e_Zn = ...
    rho_Zn * NA * Z_Zn / M_Zn;


% Numerical scaling to avoid 1e24 magnitudes
rhoScale = 1e24;

rho_e_C_norm  = rho_e_C  / rhoScale;
rho_e_Zn_norm = rho_e_Zn / rhoScale;


fprintf('Carbon electron density = %.4e e-/cm^3\n',rho_e_C);
fprintf('Zinc electron density   = %.4e e-/cm^3\n',rho_e_Zn);


%% ================================================================
% 4. READ EVENT FILES
% ================================================================

T_1 = readtable( ...
    file_1, ...
    'FileType','text', ...
    'VariableNamingRule','preserve');


T_2 = readtable( ...
    file_2, ...
    'FileType','text', ...
    'VariableNamingRule','preserve');

T_3 = readtable( ...
    file_3, ...
    'FileType','text', ...
    'VariableNamingRule','preserve');

T_4 = readtable( ...
    file_4, ...
    'FileType','text', ...
    'VariableNamingRule','preserve');


%% ================================================================
% 5. EXTRACT COLUMNS
%
% Column 1  = AbsTime(s)
% Column 3  = Ekine(MeV)
% Column 10 = Theta(deg)
% ================================================================

time_1  = T_1{:,1};
Esc_1   = T_1{:,3};
theta_1 = T_1{:,10};


time_2  = T_2{:,1};
Esc_2   = T_2{:,3};
theta_2 = T_2{:,10};


time_3  = T_3{:,1};
Esc_3   = T_3{:,3};
theta_3 = T_3{:,10};


time_4  = T_4{:,1};
Esc_4   = T_4{:,3};
theta_4 = T_4{:,10};


%% ================================================================
% 6. FILTER EVENTS
% ================================================================

valid_1 = ...
    isfinite(time_1)  & ...
    isfinite(Esc_1)   & ...
    isfinite(theta_1) & ...
    theta_1 >= thetaMin & ...
    theta_1 <= thetaMax & ...
    Esc_1 >= Emin & ...
    Esc_1 <= Emax;


time_1  = time_1(valid_1);
Esc_1   = Esc_1(valid_1);
theta_1 = theta_1(valid_1);



valid_2 = ...
    isfinite(time_2)  & ...
    isfinite(Esc_2)   & ...
    isfinite(theta_2) & ...
    theta_2 >= thetaMin & ...
    theta_2 <= thetaMax & ...
    Esc_2 >= Emin & ...
    Esc_2 <= Emax;

time_2  = time_2(valid_2);
Esc_2   = Esc_2(valid_2);
theta_2 = theta_2(valid_2);


valid_3 = ...
    isfinite(time_3)  & ...
    isfinite(Esc_3)   & ...
    isfinite(theta_3) & ...
    theta_3 >= thetaMin & ...
    theta_3 <= thetaMax & ...
    Esc_3 >= Emin & ...
    Esc_3 <= Emax;

time_3  = time_3(valid_3);
Esc_3   = Esc_3(valid_3);
theta_3 = theta_3(valid_3);


valid_4 = ...
    isfinite(time_4)  & ...
    isfinite(Esc_4)   & ...
    isfinite(theta_4) & ...
    theta_4 >= thetaMin & ...
    theta_4 <= thetaMax & ...
    Esc_4 >= Emin & ...
    Esc_4 <= Emax;

time_4  = time_4(valid_4);
Esc_4   = Esc_4(valid_4);
theta_4 = theta_4(valid_4);


%% ================================================================
% 7. RECONSTRUCT INCIDENT ENERGY USING COMPTON RELATION
%
% 1/E0 =
%
% 1/Esc - (1-cos(theta))/mc2
%
% ================================================================

theta_1rad = deg2rad(theta_1);

invE0_1 = ...
    1./Esc_1 - ...
    (1-cos(theta_1rad))/mc2;

E0_1 = 1 ./ invE0_1;



theta_2rad = deg2rad(theta_2);

invE0_2 = ...
    1./Esc_2 - ...
    (1-cos(theta_2rad))/mc2;

E0_2 = 1 ./ invE0_2;

theta_3rad = deg2rad(theta_3);

invE0_3 = ...
    1./Esc_3 - ...
    (1-cos(theta_3rad))/mc2;

E0_3 = 1 ./ invE0_3;

theta_4rad = deg2rad(theta_4);

invE0_4 = ...
    1./Esc_4 - ...
    (1-cos(theta_4rad))/mc2;

E0_4 = 1 ./ invE0_4;


%% ================================================================
% 8. REMOVE INVALID COMPTON SOLUTIONS
% ================================================================

good_1 = ...
    invE0_1 > 0 & ...
    isfinite(E0_1);


time_1      = time_1(good_1);
Esc_1       = Esc_1(good_1);
theta_1rad  = theta_1rad(good_1);
E0_1        = E0_1(good_1);



good_2 = ...
    invE0_2 > 0 & ...
    isfinite(E0_2);


time_2      = time_2(good_2);
Esc_2       = Esc_2(good_2);
theta_2rad  = theta_2rad(good_2);
E0_2        = E0_2(good_2);


good_3 = ...
    invE0_3 > 0 & ...
    isfinite(E0_3);


time_3      = time_3(good_3);
Esc_3       = Esc_3(good_3);
theta_3rad  = theta_3rad(good_3);
E0_3        = E0_3(good_3);


good_4 = ...
    invE0_4 > 0 & ...
    isfinite(E0_4);


time_4      = time_4(good_4);
Esc_4       = Esc_4(good_4);
theta_4rad  = theta_4rad(good_4);
E0_4        = E0_4(good_4);

%% ================================================================
% 9. RELATIVE KLEIN-NISHINA FACTOR
% ================================================================

ratioW = Esc_1 ./ E0_1;

KN_1 = ...
    ratioW.^2 .* ...
    ( ...
        E0_1./Esc_1 + ...
        Esc_1./E0_1 - ...
        sin(theta_1rad).^2 ...
    );


ratio_2 = Esc_2 ./ E0_2;

KN_2 = ...
    ratio_2.^2 .* ...
    ( ...
        E0_2./Esc_2 + ...
        Esc_2./E0_2 - ...
        sin(theta_2rad).^2 ...
    );

ratio_3 = Esc_3 ./ E0_3;

KN_3 = ...
    ratio_3.^2 .* ...
    ( ...
        E0_3./Esc_3 + ...
        Esc_3./E0_3 - ...
        sin(theta_3rad).^2 ...
    );

ratio_4 = Esc_4 ./ E0_4;

KN_4 = ...
    ratio_4.^2 .* ...
    ( ...
        E0_4./Esc_4 + ...
        Esc_4./E0_4 - ...
        sin(theta_4rad).^2 ...
    );
%% ================================================================
% 10. ASSIGN EVENTS TO 1-SECOND BINS
%
% 0 <= t < 1   -> pixel 1
% 1 <= t < 2   -> pixel 2
% ...
% ================================================================

sec_1 = floor(time_1) + 1;

sec_2 = floor(time_2) + 1;

sec_3 = floor(time_3) + 1;

sec_4 = floor(time_4) + 1;

keep_1 = ...
    sec_1 >= 1 & ...
    sec_1 <= Nseconds;


sec_1 = sec_1(keep_1);
E0_1  = E0_1(keep_1);
Esc_1 = Esc_1(keep_1);
KN_1  = KN_1(keep_1);



keep_2 = ...
    sec_2 >= 1 & ...
    sec_2 <= Nseconds;


sec_2 = sec_2(keep_2);
E0_2  = E0_2(keep_2);
Esc_2 = Esc_2(keep_2);
KN_2  = KN_2(keep_2);

keep_3 = ...
    sec_3 >= 1 & ...
    sec_3 <= Nseconds;


sec_3 = sec_3(keep_3);
E0_3  = E0_3(keep_3);
Esc_3 = Esc_3(keep_3);
KN_3  = KN_3(keep_3);

keep_4 = ...
    sec_4 >= 1 & ...
    sec_4 <= Nseconds;


sec_4 = sec_4(keep_4);
E0_4  = E0_4(keep_4);
Esc_4 = Esc_4(keep_4);
KN_4  = KN_4(keep_4);



%% ================================================================
% 11. COUNTS PER SECOND
% ================================================================

N_1 = accumarray( ...
    sec_1, ...
    1, ...
    [Nseconds 1], ...
    @sum, ...
    0);


N_2 = accumarray( ...
    sec_2, ...
    1, ...
    [Nseconds 1], ...
    @sum, ...
    0);

N_3 = accumarray( ...
    sec_3, ...
    1, ...
    [Nseconds 1], ...
    @sum, ...
    0);

N_4 = accumarray( ...
    sec_4, ...
    1, ...
    [Nseconds 1], ...
    @sum, ...
    0);

%% ================================================================
% 12. MEAN ENERGIES PER SECOND
% ================================================================

E0_1mean = accumarray( ...
    sec_1, ...
    E0_1, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);


Esc_1mean = accumarray( ...
    sec_1, ...
    Esc_1, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);


E0_2mean = accumarray( ...
    sec_2, ...
    E0_2, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);


Esc_2mean = accumarray( ...
    sec_2, ...
    Esc_2, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);

E0_3mean = accumarray( ...
    sec_3, ...
    E0_3, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);


Esc_3mean = accumarray( ...
    sec_3, ...
    Esc_3, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);

E0_4mean = accumarray( ...
    sec_4, ...
    E0_4, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);


Esc_4mean = accumarray( ...
    sec_4, ...
    Esc_4, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);

%% ================================================================
% 13. MEAN KN FACTOR PER SECOND
% ================================================================

KN_1mean = accumarray( ...
    sec_1, ...
    KN_1, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);


KN_2mean = accumarray( ...
    sec_2, ...
    KN_2, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);

KN_3mean = accumarray( ...
    sec_3, ...
    KN_3, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);

KN_4mean = accumarray( ...
    sec_4, ...
    KN_4, ...
    [Nseconds 1], ...
    @mean, ...
    NaN);



%% ================================================================
% 14. KN-CORRECTED COUNTS
% ================================================================

I_1 = N_1 ./ KN_1mean;

I_2 = N_2 ./ KN_2mean;

I_3 = N_3 ./ KN_3mean;

I_4 = N_4 ./ KN_4mean;

Robs = I_1 ./ I_2; %this factor is used to avoid big numbers
Robs2 = I_3 ./ I_4; %this factor is used to avoid big numbers
%%%I1/I2.... I3/I4 CUATRO FILTROS...
%%Foru our case, we will 
%%no se que es

%% ================================================================
% 16. READ XCOM DATA
%
% XCOM files used here:
%
% column 1 = energy (MeV)
% column 7 = total mass attenuation including coherent scattering
%
% ================================================================

Cdata  = readmatrix(fileC,  'Delimiter','|', 'NumHeaderLines',3);
Zndata = readmatrix(fileZn, 'Delimiter','|', 'NumHeaderLines',3);


EC_raw = Cdata(:,1);
muC_mass_raw = Cdata(:,7);


EZn_raw = Zndata(:,1);
muZn_mass_raw = Zndata(:,7);


%% ================================================================
% 17. REMOVE NaNs
% ================================================================

valid = ...
    isfinite(EC_raw) & ...
    isfinite(muC_mass_raw);

EC_raw = EC_raw(valid);
muC_mass_raw = muC_mass_raw(valid);


valid = ...
    isfinite(EZn_raw) & ...
    isfinite(muZn_mass_raw);

EZn_raw = EZn_raw(valid);
muZn_mass_raw = muZn_mass_raw(valid);


%% ================================================================
% 18. SORT XCOM DATA
% ================================================================

[EC_raw,idx] = sort(EC_raw);
muC_mass_raw = muC_mass_raw(idx);


[EZn_raw,idx] = sort(EZn_raw);
muZn_mass_raw = muZn_mass_raw(idx);


%% ================================================================
% 19. REMOVE DUPLICATE ENERGIES
%
% Important around absorption edges.
% Keep LAST occurrence.
% ================================================================

[EC,idx] = unique(EC_raw,'last');

muC_mass = muC_mass_raw(idx);


[EZn,idx] = unique(EZn_raw,'last');

muZn_mass = muZn_mass_raw(idx);


%% ================================================================
% 20. MASS ATTENUATION -> LINEAR ATTENUATION
%
% cm^2/g -> cm^-1
% ================================================================

muC = ...
    muC_mass .* rho_C;


muZn = ...
    muZn_mass .* rho_Zn;


%% ================================================================
% 21. INTERPOLATION FUNCTIONS
% ================================================================

mu_C = @(E) ...
    interp1( ...
        EC, ...
        muC, ...
        E, ...
        'linear', ...
        NaN);


mu_Zn = @(E) ...
    interp1( ...
        EZn, ...
        muZn, ...
        E, ...
        'linear', ...
        NaN);


%% ================================================================
% 22. ARRAYS
% ================================================================

fC = nan(Nseconds,1);

fitError = nan(Nseconds,1);


%% ================================================================
% 23. SOLVE CARBON/ZINC BASIS FRACTION
%
% Constraint:
%
% fC + fZn = 1
%
% Therefore:
%
% fZn = 1 - fC
%
% This leaves only ONE unknown.
%
% ================================================================

options = optimset( ...
    'Display','off', ...
    'TolX',1e-8);


for s = 1:Nseconds


    % Require finite data

    if ...
        ~isfinite(Robs(s)) || ...
         ~isfinite(Robs2(s)) || ...
        ~isfinite(E0_1mean(s)) || ...
        ~isfinite(E0_2mean(s)) || ...
        ~isfinite(E0_3mean(s)) || ...
        ~isfinite(E0_4mean(s)) || ...
        ~isfinite(Esc_1mean(s)) || ...
        ~isfinite(Esc_2mean(s)) || ...
        ~isfinite(Esc_3mean(s)) || ...
        ~isfinite(Esc_4mean(s))

        continue;

    end


    if N_1(s) == 0 || N_2(s) == 0 || N_3(s) == 0 || N_4(s) == 0

        continue;

    end


    % ------------------------------------------------------------
    % Objective function
    %
    % Compare measured dual-energy ratio with model ratio
    % ------------------------------------------------------------

    objective = @(fc) ...
        ( ...
            forwardBasis( ...
                fc, ...
                E0_1mean(s), ...
                Esc_1mean(s), ...
                L, ...
                mu_C, ...
                mu_Zn, ...
                rho_e_C_norm, ...
                rho_e_Zn_norm) ...
            / ...
            forwardBasis( ...
                fc, ...
                E0_2mean(s), ...
                Esc_2mean(s), ...
                L, ...
                mu_C, ...
                mu_Zn, ...
                rho_e_C_norm, ...
                rho_e_Zn_norm) ...
            - ...
            Robs(s) ...
        ).^2+...
   (...
    forwardBasis( ...
                fc, ...
                E0_3mean(s), ...
                Esc_3mean(s), ...
                L, ...
                mu_C, ...
                mu_Zn, ...
                rho_e_C_norm, ...
                rho_e_Zn_norm) ...
            / ...
            forwardBasis( ...
                fc, ...
                E0_4mean(s), ...
                Esc_4mean(s), ...
                L, ...
                mu_C, ...
                mu_Zn, ...
                rho_e_C_norm, ...
                rho_e_Zn_norm) ...
            - ...
            Robs2(s) ...
        ).^2;


    % ------------------------------------------------------------
    % Solve between 0 and 1
    % ------------------------------------------------------------

    [f_est,fval] = fminbnd( ...
        objective, ...
        0, ...
        1, ...
        options);


    fC(s) = f_est;

    fitError(s) = sqrt(fval);


end


%% ================================================================
% 24. ZINC FRACTION
% ================================================================

fZn = 1 - fC;


%% ================================================================
% 25. ELECTRON DENSITY
% ================================================================

rhoElectron = ...
    fC .* rho_e_C + ...
    fZn .* rho_e_Zn;


%% ================================================================
% 26. BASIS-COORDINATE ZEFF PROXY
%
% IMPORTANT:
%
% This is a linear basis-coordinate proxy:
%
% Zeff_proxy =
%
% fC*Z_C + fZn*Z_Zn
%
% It is NOT yet the rigorous absolute Zeff formula.
%
% ================================================================

ZeffProxy = ...
    fC .* Z_C + ...
    fZn .* Z_Zn;


%% ================================================================
% 27. RESHAPE TO 32 x 32
% ================================================================

fCImage = ...
    reshape(fC,[32 32])';


fZnImage = ...
    reshape(fZn,[32 32])';


rhoImage = ...
    reshape( ...
        rhoElectron / 1e24, ...
        [32 32])';


ZeffImage = ...
    reshape( ...
        ZeffProxy, ...
        [32 32])';


%% ================================================================
% 28. CARBON IMAGE
% ================================================================

figure;

imagesc(fCImage);

axis image;

set(gca,'YDir','normal');

colorbar;

xlabel('Pixel X');
ylabel('Pixel Y');

title('Carbon basis fraction');


%% ================================================================
% 29. ZINC IMAGE
% ================================================================

figure;

imagesc(fZnImage);

axis image;

set(gca,'YDir','normal');

colorbar;

xlabel('Pixel X');
ylabel('Pixel Y');

title('Zinc basis fraction');


%% ================================================================
% 30. ELECTRON DENSITY IMAGE
% ================================================================

figure;

imagesc(rhoImage);

axis image;

set(gca,'YDir','normal');

colorbar;

xlabel('Pixel X');
ylabel('Pixel Y');

title('Electron density');

cb = colorbar;
ylabel(cb,'10^{24} e^-/cm^3');


%% ================================================================
% 31. ZEFF PROXY IMAGE
% ================================================================

figZeff = figure;

imagesc(ZeffImage);

axis image;

set(gca,'YDir','normal');

cb = colorbar;
ylabel(cb,'Z_{eff}');
      

xlabel('Pixel X');
ylabel('Pixel Y');

title('Z_{eff} basis proxy');

drawnow;


%% ================================================================
% 32. SAVE DATA
% ================================================================

save( ...
    fullfile(outDir,'basis_decomposition_results.mat'), ...
    'fC', ...
    'fZn', ...
    'rhoElectron', ...
    'ZeffProxy', ...
    'fCImage', ...
    'fZnImage', ...
    'rhoImage', ...
    'ZeffImage', ...
    'N_1', ...
    'N_2', ...
    'N_3', ...
    'N_4', ...
    'Robs', ...
    'Robs2', ...
    'fitError');


writematrix( ...
    fCImage, ...
    fullfile(outDir,'carbon_basis_fraction_32x32.txt'));


writematrix( ...
    fZnImage, ...
    fullfile(outDir,'zinc_basis_fraction_32x32.txt'));


writematrix( ...
    rhoImage, ...
    fullfile(outDir,'electron_density_32x32.txt'));


writematrix( ...
    ZeffImage, ...
    fullfile(outDir,'Zeff_basis_proxy_32x32.txt'));


exportgraphics(figZeff, ...
    fullfile(outDir,'Zeff_basis_proxy_32x32.png'), ...
    'Resolution',300);


%% ================================================================
% 33. SUMMARY
% ================================================================

fprintf('\n=====================================\n');

fprintf('Accepted filter1 photons = %d\n',sum(N_1));

fprintf('Accepted filter2 photons = %d\n',sum(N_2));

fprintf('Accepted filter3 photons = %d\n',sum(N_3));

fprintf('Accepted filter4 photons = %d\n',sum(N_4));

fprintf('\n');

fprintf( ...
    'Median Carbon fraction = %.4f\n', ...
    median(fC,'omitnan'));

fprintf( ...
    'Median Zinc fraction = %.4f\n', ...
    median(fZn,'omitnan'));

fprintf( ...
    'Median Zeff proxy = %.4f\n', ...
    median(ZeffProxy,'omitnan'));

fprintf( ...
    'Minimum Zeff proxy = %.4f\n', ...
    min(ZeffProxy,[],'omitnan'));

fprintf( ...
    'Maximum Zeff proxy = %.4f\n', ...
    max(ZeffProxy,[],'omitnan'));

fprintf( ...
    'Median fit residual = %.4e\n', ...
    median(fitError,'omitnan'));

fprintf('=====================================\n');


%% ================================================================
% LOCAL FUNCTION
%
% MUST BE AT THE END OF THE SCRIPT
% ================================================================

function S = forwardBasis( ...
    fC, ...
    E0, ...
    Esc, ...
    L, ...
    mu_C, ...
    mu_Zn, ...
    rho_e_C, ...
    rho_e_Zn)


    % Zinc fraction
    fZn = 1 - fC;


    % ------------------------------------------------------------
    % Incident attenuation coefficient
    % ------------------------------------------------------------

    muIncident = ...
        fC .* mu_C(E0) + ...
        fZn .* mu_Zn(E0);


    % ------------------------------------------------------------
    % Scattered attenuation coefficient
    % ------------------------------------------------------------

    muScatter = ...
        fC .* mu_C(Esc) + ...
        fZn .* mu_Zn(Esc);


    % ------------------------------------------------------------
    % Combined attenuation
    % ------------------------------------------------------------

    muTotal = ...
        muIncident + ...
        muScatter;


    % ------------------------------------------------------------
    % Electron density
    % ------------------------------------------------------------

    rho_e = ...
        fC .* rho_e_C + ...
        fZn .* rho_e_Zn;


    % ------------------------------------------------------------
    % Attenuation integral
    % ------------------------------------------------------------

    if ...
        ~isfinite(muTotal) || ...
        muTotal <= 0

        S = NaN;
        return;

    end


    attenuation = ...
        ( ...
            1 - exp(-muTotal .* L) ...
        ) ...
        ./ muTotal;


    % ------------------------------------------------------------
    % Relative predicted signal
    % ------------------------------------------------------------

    S = ...
        attenuation .* ...
        rho_e;

end