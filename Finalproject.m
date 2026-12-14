%% ACE635 FINAL PROJECT
% Numerical Simulation of One-Dimensional Contaminant Transport
% Considering Linear and Nonlinear Sorption
%
% Final integrated version:
%   Part 1. Controlled sorption comparison
%   Part 2. Numerical verification (Ogata-Banks + grid/time sensitivity)
%   Part 3. Serrano (2003) benchmark-style checks
%   Part 4. Sensitivity analyses
%   Part 5. Hanford 300 Area U(VI) pulse-injection field application
%
% IMPORTANT:
% - The controlled study is the main numerical experiment.
% - The Hanford section is a simplified field-informed scenario analysis.
% - It is NOT intended to reproduce the full 3-D transient Hanford system.
%
% Units in the controlled study:
%   x [m], t [month], C [kg/m^3], v [m/month], D [m^2/month]
%
% Hanford section:
%   x [m], t [day], C [ug/L], v [m/day], D [m^2/day]
%
% -------------------------------------------------------------------------
clear; clc; close all;

%% ========================================================================
% PART 1. CONTROLLED SORPTION COMPARISON
% =========================================================================

% --- Base transport parameters
p.L     = 10.0;       % domain length [m]
p.dx    = 0.10;       % grid spacing [m]
p.dt    = 0.02;       % time step [month]
p.tEnd  = 1400;       % total simulation time [month]

p.v     = 0.10;       % pore-water velocity [m/month]
p.D     = 0.10;       % dispersion coefficient [m^2/month]
p.theta = 0.10;       % porosity [-]
p.rhob  = 1000;       % bulk density [kg/m^3]
p.C0    = 1.0;        % inlet concentration [kg/m^3]
p.Cmin  = 1e-12;      % numerical floor only for Freundlich retardation

% --- Reference concentration
Cref = 1.0;           % [kg/m^3]

% --- Langmuir parameters
p.KL = 0.10;          % [m^3/kg]
p.qm = 0.01;          % [kg/kg]

% --- Match local slope dS/dC at Cref
dSdC_ref = p.qm*p.KL/(1 + p.KL*Cref)^2;

% Linear
p.Kd = dSdC_ref;      % [m^3/kg]

% Freundlich
p.nF = 0.60;
p.KF = dSdC_ref/(p.nF*Cref^(p.nF-1));

Rref = 1 + (p.rhob/p.theta)*dSdC_ref;

fprintf('\n============================================================\n');
fprintf('CONTROLLED SORPTION COMPARISON\n');
fprintf('Reference concentration Cref = %.3f kg/m^3\n',Cref);
fprintf('Matched dS/dC at Cref        = %.8g m^3/kg\n',dSdC_ref);
fprintf('Matched retardation R(Cref)  = %.4f\n',Rref);
fprintf('Linear Kd                    = %.8g m^3/kg\n',p.Kd);
fprintf('Langmuir KL                  = %.4f m^3/kg\n',p.KL);
fprintf('Langmuir qm                  = %.4f kg/kg\n',p.qm);
fprintf('Freundlich n                 = %.3f\n',p.nF);
fprintf('Freundlich KF                = %.10g\n',p.KF);
fprintf('============================================================\n');

% --- Conservative stability screen (R=1)
Co = p.v*p.dt/p.dx;
Fo = p.D*p.dt/p.dx^2;
stab = Co + 2*Fo;

fprintf('\nSTABILITY SCREEN (conservative R = 1)\n');
fprintf('Co       = %.4f\n',Co);
fprintf('Fo       = %.4f\n',Fo);
fprintf('Co+2Fo   = %.4f\n',stab);
if stab <= 1
    fprintf('Status   = PASS\n');
else
    fprintf('Status   = FAIL\n');
end

%% ------------------------------------------------------------------------
% FIGURE A1. Sorption isotherms with matched retardation at Cref
% -------------------------------------------------------------------------
Cplot = linspace(0,2,400);

Slin  = p.Kd*Cplot;
Slang = p.qm*p.KL*Cplot./(1+p.KL*Cplot);
Sfre  = p.KF*(Cplot.^p.nF);

figure('Name','A1 - Matched Sorption Isotherms');
plot(Cplot,Slin,'LineWidth',1.8); hold on;
plot(Cplot,Slang,'LineWidth',1.8);
plot(Cplot,Sfre,'LineWidth',1.8);
xline(Cref,'--','C_{ref}','HandleVisibility','off');
xlabel('Dissolved concentration, C [kg/m^3]');
ylabel('Sorbed concentration, S [kg/kg]');
title('Sorption Isotherms with Matched Retardation at C_{ref} = 1');
legend('Linear','Langmuir','Freundlich','Location','best');
grid on;

%% ------------------------------------------------------------------------
% FIGURE A2. Concentration-dependent retardation
% -------------------------------------------------------------------------
Cret = linspace(1e-4,2,500);

Rlin  = 1 + (p.rhob/p.theta)*p.Kd*ones(size(Cret));
Rlang = 1 + (p.rhob/p.theta)*(p.qm*p.KL)./(1+p.KL*Cret).^2;
Rfre  = 1 + (p.rhob/p.theta)*(p.nF*p.KF).*Cret.^(p.nF-1);

figure('Name','A2 - Retardation');
plot(Cret,Rlin,'LineWidth',1.8); hold on;
plot(Cret,Rlang,'LineWidth',1.8);
plot(Cret,Rfre,'LineWidth',1.8);
xline(Cref,'--','C_{ref}','HandleVisibility','off');
xlabel('Dissolved concentration, C [kg/m^3]');
ylabel('Retardation factor, R(C) [-]');
title('Concentration-Dependent Retardation');
legend('Linear','Langmuir','Freundlich','Location','best');
grid on;

%% ------------------------------------------------------------------------
% Solve four controlled cases
% -------------------------------------------------------------------------
models = ["none","linear","langmuir","freundlich"];
names  = ["No sorption","Linear","Langmuir","Freundlich"];

sol = struct();

for k = 1:numel(models)
    [x,t,C] = solveConstantInletReactiveADE(p,models(k));
    sol(k).model = models(k);
    sol(k).name  = names(k);
    sol(k).x     = x;
    sol(k).t     = t;
    sol(k).C     = C;
end

%% ------------------------------------------------------------------------
% FIGURE A3. Spatial profiles at t = 300 months
% -------------------------------------------------------------------------
tShow = 300;

figure('Name','A3 - Controlled Spatial Profiles');
hold on;

for k = 1:numel(models)
    [~,it] = min(abs(sol(k).t-tShow));
    plot(sol(k).x,sol(k).C(it,:)/p.C0,'LineWidth',1.8,...
        'DisplayName',sol(k).name);
end

xlabel('Distance, x [m]');
ylabel('Normalized concentration, C/C_0');
title(sprintf('Controlled Sorption Model Comparison at t = %.0f months',tShow));
legend('Location','best');
grid on;
ylim([0 1.05]);

%% ------------------------------------------------------------------------
% FIGURE A4. Breakthrough curves at x = 5 m
% -------------------------------------------------------------------------
xObs = 5.0;

t50 = nan(numel(models),1);
t90 = nan(numel(models),1);

figure('Name','A4 - Breakthrough Curves');
hold on;

for k = 1:numel(models)
    [~,ix] = min(abs(sol(k).x-xObs));
    cNorm = sol(k).C(:,ix)/p.C0;

    plot(sol(k).t,cNorm,'LineWidth',1.8,...
        'DisplayName',sol(k).name);

    t50(k) = firstCrossingTime(sol(k).t,cNorm,0.50);
    t90(k) = firstCrossingTime(sol(k).t,cNorm,0.90);
end

yline(0.50,'--','50%','HandleVisibility','off');
yline(0.90,'--','90%','HandleVisibility','off');

xlabel('Time [month]');
ylabel('Normalized concentration, C/C_0');
title('Breakthrough Curves at x = 5 m');
legend('Location','southeast');
grid on;
ylim([0 1.05]);

BreakthroughTable = table(names(:),t50,t90,...
    'VariableNames',{'Model','t50_month','t90_month'});
disp(BreakthroughTable);

%% ========================================================================
% PART 2. NUMERICAL VERIFICATION
% =========================================================================

%% ------------------------------------------------------------------------
% 2A. Ogata-Banks analytical verification for linear retardation
% -------------------------------------------------------------------------
pv = p;
pv.tEnd = 36;

% Use the controlled linear retardation
Rlin_const = 1 + (pv.rhob/pv.theta)*pv.Kd;

[xV,tV,CnumV] = solveLinearConstantR(pv,Rlin_const);

tVerify = 36;
[~,itV] = min(abs(tV-tVerify));

Cana = ogataBanksStep(xV,tVerify,pv.v,pv.D,Rlin_const,pv.C0);

rmseOB = sqrt(mean((CnumV(itV,:)-Cana).^2));

figure('Name','Verification - Ogata Banks');
plot(xV,Cana/pv.C0,'LineWidth',2.0); hold on;
plot(xV,CnumV(itV,:)/pv.C0,'--','LineWidth',1.8);
xlabel('Distance, x [m]');
ylabel('Normalized concentration, C/C_0');
title(sprintf('Ogata-Banks Analytical Verification at t = %.0f months',tVerify));
legend('Analytical','Numerical','Location','best');
grid on;

fprintf('\nOGATA-BANKS VERIFICATION\n');
fprintf('t = %.1f month, RMSE = %.8f\n',tVerify,rmseOB);

%% ------------------------------------------------------------------------
% 2B. Grid sensitivity
% -------------------------------------------------------------------------
dxList = [0.20 0.10 0.05];
gridRMSE = nan(size(dxList));

for j = 1:numel(dxList)

    pg = pv;
    pg.dx = dxList(j);

    % Keep the same dt so the grid test isolates spatial resolution.
    % For this verification case, the constant retardation R > 1 reduces
    % the effective explicit update coefficients.
    pg.dt = 0.02;

    [xg,tg,Cg] = solveLinearConstantR(pg,Rlin_const);
    [~,itg] = min(abs(tg-tVerify));

    Cag = ogataBanksStep(xg,tVerify,pg.v,pg.D,Rlin_const,pg.C0);
    gridRMSE(j) = sqrt(mean((Cg(itg,:)-Cag).^2));
end

GridTable = table(dxList(:),gridRMSE(:),...
    'VariableNames',{'dx_m','RMSE'});
disp(GridTable);

figure('Name','Grid Sensitivity');
plot(dxList,gridRMSE,'-o','LineWidth',1.8);
xlabel('\Deltax [m]');
ylabel('RMSE');
title('Grid Sensitivity');
grid on;

%% ------------------------------------------------------------------------
% 2C. Time-step sensitivity
% -------------------------------------------------------------------------
dtList = [0.04 0.02 0.01];
timeRMSE = nan(size(dtList));

for j = 1:numel(dtList)

    pt = pv;
    pt.dt = dtList(j);

    [xt,tt,Ct] = solveLinearConstantR(pt,Rlin_const);
    [~,itt] = min(abs(tt-tVerify));

    Cat = ogataBanksStep(xt,tVerify,pt.v,pt.D,Rlin_const,pt.C0);
    timeRMSE(j) = sqrt(mean((Ct(itt,:)-Cat).^2));
end

TimeTable = table(dtList(:),timeRMSE(:),...
    'VariableNames',{'dt_month','RMSE'});
disp(TimeTable);

figure('Name','Time-Step Sensitivity');
plot(dtList,timeRMSE,'-o','LineWidth',1.8);
xlabel('\Deltat [month]');
ylabel('RMSE');
title('Time-Step Sensitivity');
grid on;

%% ========================================================================
% PART 3. SERRANO (2003) BENCHMARK-STYLE CHECKS
% =========================================================================

% Common benchmark-style parameters
ps.L     = 30;          % domain length [m]
ps.xMin  = -15;         % left coordinate [m]
ps.xMax  = 15;          % right coordinate [m]
ps.dx    = 0.05;
ps.dt    = 0.005;
ps.theta = 0.10;
ps.rhob  = 1000;
ps.v     = 0.10;
ps.D     = 0.10;
ps.Cbar  = 1.0;
ps.Cmin  = 1e-12;

%% ------------------------------------------------------------------------
% B1. Langmuir benchmark-style reproduction
% -------------------------------------------------------------------------
ps.tEnd = 18;
ps.Ci   = 80;       % initial plume mass parameter
ps.KL   = 0.10;
ps.qm   = 0.01;

% Equivalent low-concentration linear slope
ps.Kd = ps.KL*ps.qm;

[xS,tS,CnoneS] = solveInitialGaussianPlume(ps,"none");
[~,~,ClinearS] = solveInitialGaussianPlume(ps,"linear");
[~,~,ClangS]   = solveInitialGaussianPlume(ps,"langmuir");

figure('Name','B1 - Serrano Langmuir Benchmark');
plot(xS,CnoneS(end,:),'LineWidth',1.8); hold on;
plot(xS,ClinearS(end,:),'LineWidth',1.8);
plot(xS,ClangS(end,:),'LineWidth',1.8);
xlabel('Distance, x [m]');
ylabel('Concentration, C [kg/m^3]');
title('Reproduction of the Serrano (2003) Langmuir Benchmark');
legend('No sorption','Linear','Langmuir','Location','best');
grid on;

% Center of mass and peak
xcm_none = centerOfMass(xS,CnoneS(end,:));
xcm_lin  = centerOfMass(xS,ClinearS(end,:));
xcm_lang = centerOfMass(xS,ClangS(end,:));

peak_none = max(CnoneS(end,:));
peak_lin  = max(ClinearS(end,:));
peak_lang = max(ClangS(end,:));

fprintf('\nSERRANO LANGMUIR BENCHMARK STYLE CHECK\n');
fprintf('No sorption: x_cm = %.5f m, peak = %.5f\n',xcm_none,peak_none);
fprintf('Linear     : x_cm = %.5f m, peak = %.5f\n',xcm_lin,peak_lin);
fprintf('Langmuir   : x_cm = %.5f m, peak = %.5f\n',xcm_lang,peak_lang);

%% ------------------------------------------------------------------------
% Mass balance / total storage
% -------------------------------------------------------------------------
[M0_none,~,~] = totalStorage(xS,CnoneS(1,:),ps,"none");
[Mf_none,~,~] = totalStorage(xS,CnoneS(end,:),ps,"none");

[M0_lin,~,~] = totalStorage(xS,ClinearS(1,:),ps,"linear");
[Mf_lin,~,~] = totalStorage(xS,ClinearS(end,:),ps,"linear");

[M0_lang,~,~] = totalStorage(xS,ClangS(1,:),ps,"langmuir");
[Mf_lang,~,~] = totalStorage(xS,ClangS(end,:),ps,"langmuir");

rec_none = 100*Mf_none/M0_none;
rec_lin  = 100*Mf_lin/M0_lin;
rec_lang = 100*Mf_lang/M0_lang;

MassTable = table(...
    ["No sorption";"Linear";"Langmuir"],...
    [xcm_none;xcm_lin;xcm_lang],...
    [peak_none;peak_lin;peak_lang],...
    [M0_none;M0_lin;M0_lang],...
    [Mf_none;Mf_lin;Mf_lang],...
    [rec_none;rec_lin;rec_lang],...
    'VariableNames',{'Model','xcm_m','Peak_C','M_initial','M_final','Recovery_percent'});

disp(MassTable);

%% ------------------------------------------------------------------------
% B2. Freundlich benchmark-style comparison
%
% NOTE:
% b = 0.5 and 1.5 should only be described as an "exact reproduction"
% after direct confirmation from the published Figure 4 legend.
% -------------------------------------------------------------------------
pf = ps;
pf.tEnd = 6;
pf.Ci   = 100;
pf.KF   = 1e-4;

bLow  = 0.5;
bHigh = 1.5;

pf.nF = bLow;
[xF,tF,CFlow] = solveInitialGaussianPlume(pf,"freundlich");

pf.nF = bHigh;
[~,~,CFhigh] = solveInitialGaussianPlume(pf,"freundlich");

figure('Name','B2 - Serrano Freundlich Benchmark');
plot(xF,CFlow(end,:),'LineWidth',1.8); hold on;
plot(xF,CFhigh(end,:),'LineWidth',1.8);
xlabel('Distance, x [m]');
ylabel('Concentration, C [kg/m^3]');
title('Serrano-Based Freundlich Benchmark Comparison');
legend(sprintf('Freundlich, b = %.1f',bLow),...
       sprintf('Freundlich, b = %.1f',bHigh),...
       'Location','best');
grid on;

%% ========================================================================
% PART 4. SENSITIVITY ANALYSES
% =========================================================================

% Use the controlled Freundlich case as the base
psen = p;
psen.tEnd = 1400;

%% ------------------------------------------------------------------------
% C1. Velocity sensitivity
% -------------------------------------------------------------------------
vList = [0.05 0.10 0.20];
x50_v = nan(size(vList));

tSens = 300;

figure('Name','C1 - Velocity Sensitivity');
hold on;

for j = 1:numel(vList)

    pv2 = psen;
    pv2.v = vList(j);

    [xv,tv,Cv] = solveConstantInletReactiveADE(pv2,"freundlich");
    [~,it] = min(abs(tv-tSens));
    cprof = Cv(it,:)/pv2.C0;

    plot(xv,cprof,'LineWidth',1.8,...
        'DisplayName',sprintf('v = %.2f m/month',vList(j)));

    x50_v(j) = frontCrossingPosition(xv,cprof,0.50);
end

xlabel('Distance, x [m]');
ylabel('Normalized concentration, C/C_0');
title(sprintf('Velocity Sensitivity at t = %.0f months',tSens));
legend('Location','best');
grid on;
ylim([0 1.05]);

VelocityTable = table(vList(:),x50_v(:),...
    'VariableNames',{'v_m_per_month','x_at_C50_m'});
disp(VelocityTable);

%% ------------------------------------------------------------------------
% C2. Dispersion sensitivity
% -------------------------------------------------------------------------
DList = [0.05 0.10 0.20];
frontWidth = nan(size(DList));

figure('Name','C2 - Dispersion Sensitivity');
hold on;

for j = 1:numel(DList)

    pd2 = psen;
    pd2.D = DList(j);

    [xd,td,Cd] = solveConstantInletReactiveADE(pd2,"freundlich");
    [~,it] = min(abs(td-tSens));
    cprof = Cd(it,:)/pd2.C0;

    plot(xd,cprof,'LineWidth',1.8,...
        'DisplayName',sprintf('D = %.2f m^2/month',DList(j)));

    x10 = frontCrossingPosition(xd,cprof,0.10);
    x90 = frontCrossingPosition(xd,cprof,0.90);
    frontWidth(j) = abs(x10-x90);
end

xlabel('Distance, x [m]');
ylabel('Normalized concentration, C/C_0');
title(sprintf('Dispersion Sensitivity at t = %.0f months',tSens));
legend('Location','best');
grid on;
ylim([0 1.05]);

DispersionTable = table(DList(:),frontWidth(:),...
    'VariableNames',{'D_m2_per_month','C10_to_C90_width_m'});
disp(DispersionTable);

%% ------------------------------------------------------------------------
% C3. Inlet concentration sensitivity
% -------------------------------------------------------------------------
C0List = [0.5 1.0 2.0];

t50_C0 = nan(size(C0List));
t90_C0 = nan(size(C0List));

figure('Name','C3 - Inlet Concentration Sensitivity');
hold on;

for j = 1:numel(C0List)

    pc = psen;
    pc.C0 = C0List(j);

    [xc,tc,Cc] = solveConstantInletReactiveADE(pc,"freundlich");
    [~,ix] = min(abs(xc-xObs));
    cn = Cc(:,ix)/pc.C0;

    plot(tc,cn,'LineWidth',1.8,...
        'DisplayName',sprintf('C_0 = %.1f kg/m^3',C0List(j)));

    t50_C0(j) = firstCrossingTime(tc,cn,0.50);
    t90_C0(j) = firstCrossingTime(tc,cn,0.90);
end

xlabel('Time [month]');
ylabel('Normalized concentration, C/C_0');
title('Effect of Inlet Concentration on Freundlich Breakthrough');
legend('Location','best');
grid on;
ylim([0 1.05]);

C0Table = table(C0List(:),t50_C0(:),t90_C0(:),...
    'VariableNames',{'C0_kg_per_m3','t50_month','t90_month'});
disp(C0Table);

%% ------------------------------------------------------------------------
% C4. Freundlich exponent sensitivity with matched dS/dC at Cref
% -------------------------------------------------------------------------
nList = [0.60 0.80 1.00];

KFList = nan(size(nList));
t50_n  = nan(size(nList));
t90_n  = nan(size(nList));

figure('Name','C4 - Freundlich Exponent Sensitivity');
hold on;

for j = 1:numel(nList)

    pn = psen;
    pn.nF = nList(j);

    % Match dS/dC at Cref
    pn.KF = dSdC_ref/(pn.nF*Cref^(pn.nF-1));
    KFList(j) = pn.KF;

    [xn,tn,Cn] = solveConstantInletReactiveADE(pn,"freundlich");
    [~,ix] = min(abs(xn-xObs));
    cn = Cn(:,ix)/pn.C0;

    plot(tn,cn,'LineWidth',1.8,...
        'DisplayName',sprintf('n = %.1f',nList(j)));

    t50_n(j) = firstCrossingTime(tn,cn,0.50);
    t90_n(j) = firstCrossingTime(tn,cn,0.90);
end

xlabel('Time [month]');
ylabel('Normalized concentration, C/C_0');
title('Effect of Freundlich Exponent on Breakthrough');
legend('Location','best');
grid on;
ylim([0 1.05]);

NTable = table(nList(:),KFList(:),t50_n(:),t90_n(:),...
    'VariableNames',{'n','KF','t50_month','t90_month'});
disp(NTable);

%% PART 5. HANFORD 300 AREA U(VI) - FREUNDLICH PULSE SCENARIOS
% Field-informed sensitivity scenarios, NOT field validation.
% C in ug/L, S in ug/kg, rho_b in kg/L; time in days internally.
% C0=45 and nF=0.6 are representative assumptions, not fitted field data.
% Rref values refer to Cref=45 ug/L; Rref=1 is the no-sorption control.
pH.L=100; pH.dx=0.25; pH.dt=0.001; pH.tEnd=90;
pH.v=15; pH.alphaL=1; pH.D=pH.v*pH.alphaL;
pH.theta=0.30; pH.rhob=2; pH.C0=45; pH.Cref=45;
pH.nF=0.6; pH.Cmin=1e-12; pH.tInj=5/24;
xObsH=5; R_H=[1 3.5 17];
CoH=pH.v*pH.dt/pH.dx; FoH=pH.D*pH.dt/pH.dx^2;
assert(CoH+2*FoH<=1,'Hanford stability criterion exceeded');
fprintf('Hanford Co + 2Fo = %.3f\n',CoH+2*FoH);
KF_H=(R_H-1)*pH.theta./(pH.rhob*pH.nF*pH.Cref^(pH.nF-1));
Hanford_peakTime=zeros(3,1); Hanford_peakNorm=zeros(3,1);
Hanford_tail50=nan(3,1);
for k=1:numel(R_H)
    [tH,CnormH]=solveHanfordFreundlich(pH,R_H(k),xObsH);
    if k==1, YH=zeros(numel(tH),numel(R_H)); end
    YH(:,k)=CnormH;
    [Hanford_peakNorm(k),ip]=max(CnormH);
    Hanford_peakTime(k)=tH(ip)*24;
    Hanford_tail50(k)=fallingCrossingTime(tH*24,CnormH,ip,0.5*Hanford_peakNorm(k));
end
HanfordTable=table(R_H(:),KF_H(:),Hanford_peakTime,Hanford_peakNorm,...
    pH.C0*Hanford_peakNorm,Hanford_tail50,'VariableNames',...
    {'Rref','KF','Peak_time_h','Peak_C_over_C0','Peak_C_ug_L','Falling_half_peak_h'});
disp(HanfordTable);
% Falling_half_peak_h is elapsed time since injection start, not since peak.
outH=fullfile(pwd,'Hanford_results');
if ~exist(outH,'dir'), mkdir(outH); end
writetable(HanfordTable,fullfile(outH,'Hanford_peak_metrics.csv'));
% Preserve historical CSV header names for direct comparison.
fid=fopen(fullfile(outH,'Hanford_Freundlich_R_45.csv'),'w');
assert(fid~=-1,'Cannot open Hanford output CSV');
fprintf(fid,'Time_h,Rref_1,Rref_3.5,Rref_17\n');
fprintf(fid,'%.16g,%.16g,%.16g,%.16g\n',[tH*24,YH].');
fclose(fid);
% Both full-range and early-time views; no graph title.
for viewH=1:2
    figure('Color','w','Name','Hanford Freundlich pulse scenarios'); hold on;
    for k=1:numel(R_H)
        if viewH==1
            plot(tH*24,YH(:,k),'LineWidth',1.8,'DisplayName',sprintf('R_{ref} = %g',R_H(k)));
        else
            semilogx(tH(2:end)*24,YH(2:end,k),'LineWidth',1.8,'DisplayName',sprintf('R_{ref} = %g',R_H(k)));
        end
    end
    xlabel('Time (h)'); ylabel('Normalized concentration (C/C_0)');
    legend('Location','northeast','Box','off'); box on; grid off;
    set(gca,'FontName','Arial','FontSize',12);
    if viewH==1
        xlim([0 400]); nameH='Hanford_Freundlich_400h';
    else
        set(gca,'XScale','log'); xlim([0.024 2160]); nameH='Hanford_Freundlich_logtime';
    end
    print(gcf,fullfile(outH,[nameH '.png']),'-dpng','-r600');
end
% The Rref=17 peak lies outside the 400-hour view.

%% ========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function [x,t,C] = solveConstantInletReactiveADE(p,model)

    x = 0:p.dx:p.L;
    t = 0:p.dt:p.tEnd;

    Nx = numel(x);
    Nt = numel(t);

    C = zeros(Nt,Nx);
    C(:,1) = p.C0;

    for n = 1:Nt-1

        Cold = C(n,:);

        % Boundary conditions
        Cold(1)   = p.C0;
        Cold(end) = Cold(end-1);

        Cnew = Cold;

        for i = 2:Nx-1

            R = retardationValue(Cold(i),p,model);

            dispTerm = p.D*(Cold(i+1)-2*Cold(i)+Cold(i-1))/p.dx^2;
            advTerm  = -p.v*(Cold(i)-Cold(i-1))/p.dx;

            Cnew(i) = Cold(i) + (p.dt/R)*(dispTerm + advTerm);

            % Prevent tiny negative roundoff concentrations
            if Cnew(i) < 0 && Cnew(i) > -1e-12
                Cnew(i) = 0;
            end
        end

        Cnew(1)   = p.C0;
        Cnew(end) = Cnew(end-1);

        C(n+1,:) = Cnew;
    end
end

function R = retardationValue(C,p,model)

    switch lower(string(model))

        case "none"
            R = 1;

        case "linear"
            R = 1 + (p.rhob/p.theta)*p.Kd;

        case "langmuir"
            R = 1 + (p.rhob/p.theta)*...
                (p.qm*p.KL)/(1+p.KL*C)^2;

        case "freundlich"
            Ceff = max(C,p.Cmin);
            R = 1 + (p.rhob/p.theta)*...
                p.nF*p.KF*Ceff^(p.nF-1);

        otherwise
            error('Unknown sorption model.');
    end
end

function S = sorbedConcentration(C,p,model)

    switch lower(string(model))

        case "none"
            S = zeros(size(C));

        case "linear"
            S = p.Kd*C;

        case "langmuir"
            S = p.qm*p.KL*C./(1+p.KL*C);

        case "freundlich"
            S = p.KF*max(C,0).^p.nF;

        otherwise
            error('Unknown sorption model.');
    end
end

function tcross = firstCrossingTime(t,y,level)

    idx = find(y >= level,1,'first');

    if isempty(idx)
        tcross = NaN;
        return;
    end

    if idx == 1
        tcross = t(1);
        return;
    end

    t1 = t(idx-1); t2 = t(idx);
    y1 = y(idx-1); y2 = y(idx);

    if y2 == y1
        tcross = t2;
    else
        tcross = t1 + (level-y1)*(t2-t1)/(y2-y1);
    end
end

function xcross = frontCrossingPosition(x,c,level)

    % Assumes concentration generally decreases downstream.
    idx = find(c <= level,1,'first');

    if isempty(idx)
        xcross = NaN;
        return;
    end

    if idx == 1
        xcross = x(1);
        return;
    end

    x1 = x(idx-1); x2 = x(idx);
    c1 = c(idx-1); c2 = c(idx);

    if c2 == c1
        xcross = x2;
    else
        xcross = x1 + (level-c1)*(x2-x1)/(c2-c1);
    end
end

function [x,t,C] = solveLinearConstantR(p,R)

    x = 0:p.dx:p.L;
    t = 0:p.dt:p.tEnd;

    Nx = numel(x);
    Nt = numel(t);

    C = zeros(Nt,Nx);
    C(:,1) = p.C0;

    for n = 1:Nt-1

        Cold = C(n,:);
        Cold(1)   = p.C0;
        Cold(end) = Cold(end-1);

        Cnew = Cold;

        for i = 2:Nx-1

            dispTerm = p.D*(Cold(i+1)-2*Cold(i)+Cold(i-1))/p.dx^2;
            advTerm  = -p.v*(Cold(i)-Cold(i-1))/p.dx;

            Cnew(i) = Cold(i) + (p.dt/R)*(dispTerm+advTerm);
        end

        Cnew(1)   = p.C0;
        Cnew(end) = Cnew(end-1);

        C(n+1,:) = Cnew;
    end
end

function C = ogataBanksStep(x,t,v,D,R,C0)

    % Analytical solution for a semi-infinite domain with a constant inlet
    % and zero initial concentration, with constant retardation R.
    %
    % R*dC/dt = D*d2C/dx2 - v*dC/dx
    %
    % Equivalent effective coefficients:
    ve = v/R;
    De = D/R;

    if t <= 0
        C = zeros(size(x));
        C(1) = C0;
        return;
    end

    term1 = erfc((x-ve*t)./(2*sqrt(De*t)));
    term2 = exp(ve*x/De).*erfc((x+ve*t)./(2*sqrt(De*t)));

    C = 0.5*C0*(term1+term2);

    % Avoid tiny numerical overshoot in analytical evaluation
    C(C<0) = 0;
end

function [x,t,C] = solveInitialGaussianPlume(p,model)

    x = p.xMin:p.dx:p.xMax;
    t = 0:p.dt:p.tEnd;

    Nx = numel(x);
    Nt = numel(t);

    C = zeros(Nt,Nx);

    % Serrano-style Gaussian initial plume
    C(1,:) = p.Ci*exp(-(x.^2)/4)/sqrt(4*pi);

    for n = 1:Nt-1

        Cold = C(n,:);

        % Far-field zero boundaries
        Cold(1)   = 0;
        Cold(end) = 0;

        Cnew = Cold;

        for i = 2:Nx-1

            R = retardationValue(Cold(i),p,model);

            dispTerm = p.D*(Cold(i+1)-2*Cold(i)+Cold(i-1))/p.dx^2;
            advTerm  = -p.v*(Cold(i)-Cold(i-1))/p.dx;

            Cnew(i) = Cold(i) + (p.dt/R)*(dispTerm+advTerm);

            if Cnew(i) < 0 && Cnew(i) > -1e-12
                Cnew(i) = 0;
            end
        end

        Cnew(1)   = 0;
        Cnew(end) = 0;

        C(n+1,:) = Cnew;
    end
end

function xcm = centerOfMass(x,C)

    denom = trapz(x,C);

    if denom == 0
        xcm = NaN;
    else
        xcm = trapz(x,x.*C)/denom;
    end
end

function [Mtotal,Mdiss,Msorb] = totalStorage(x,C,p,model)

    S = sorbedConcentration(C,p,model);

    Mdiss  = trapz(x,p.theta*C);
    Msorb  = trapz(x,p.rhob*S);
    Mtotal = Mdiss + Msorb;
end

function [t,y]=solveHanfordFreundlich(p,Rref,xObs)
% Same explicit Euler/upwind/central scheme as the archived CSV.
    x=0:p.dx:p.L; t=(0:round(p.tEnd/p.dt))'*p.dt;
    [~,ix]=min(abs(x-xObs));
    C=zeros(size(x)); y=zeros(size(t));
    Co=p.v*p.dt/p.dx; Fo=p.D*p.dt/p.dx^2;
    for j=1:numel(t)-1
        C(1)=p.C0*(t(j)<=p.tInj); C(end)=C(end-1);
        a=C(2:end-1);
        % Algebraically equivalent to 1+rho_b/theta*nF*KF*Ceff^(nF-1).
        R=1+(Rref-1)*(max(a,p.Cmin)/p.Cref).^(p.nF-1);
        C(2:end-1)=a+(Fo*(C(3:end)-2*a+C(1:end-2))-Co*(a-C(1:end-2)))./R;
        C(1)=p.C0*(t(j+1)<=p.tInj); C(end)=C(end-1);
        y(j+1)=C(ix)/p.C0;
    end
end

function tfall = fallingCrossingTime(t,y,ipeak,level)

    yPost = y(ipeak:end);
    tPost = t(ipeak:end);

    idx = find(yPost <= level,1,'first');

    if isempty(idx)
        tfall = NaN;
        return;
    end

    if idx == 1
        tfall = tPost(1);
        return;
    end

    t1 = tPost(idx-1); t2 = tPost(idx);
    y1 = yPost(idx-1); y2 = yPost(idx);

    if y2 == y1
        tfall = t2;
    else
        tfall = t1 + (level-y1)*(t2-t1)/(y2-y1);
    end
end
