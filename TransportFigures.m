% Run the entire script to generate the report figures and tables.
out = fullfile(fileparts(mfilename('fullpath')), 'results');
if ~isfolder(out), mkdir(out); end
p = struct('L',10,'dx',0.1,'dt',0.02,'v',0.1,'D',0.1,'theta',0.1,...
    'rho',1000,'C0',1,'floor',1e-12,'qm',0.01,'KL',0.1,'n',0.6);
Cref = 1;
p.Kd = p.qm*p.KL/(1+p.KL*Cref)^2;
p.KF = p.Kd/(p.n*Cref^(p.n-1));
models = {'No sorption','Linear','Langmuir','Freundlich'};
fprintf('Co = %.4f, Fo = %.4f, Co + 2Fo = %.4f, matched R = %.6f\n',...
    p.v*p.dt/p.dx,p.D*p.dt/p.dx^2,p.v*p.dt/p.dx+2*p.D*p.dt/p.dx^2,...
    1+p.rho/p.theta*p.Kd);

%% Figure 1 and Figure 4
[baseError,x,analytical,numerical] = verifyLinear(p);
f = canvas('Figure 1');
plot(x,analytical,'-',x,numerical,'--','LineWidth',1.8);
decorate('Distance (m)','C/C_0',{'Ogata-Banks','Numerical'});
title('Linear sorption at 36 months');
savePlot(f,out,'Fig01_Ogata_Banks');
dx = [0.20;0.10;0.05]; dt = [0.04;0.02;0.01];
spaceError = zeros(3,1); timeError = zeros(3,1);
for i = 1:3
    q = p; q.dx = dx(i); spaceError(i) = verifyLinear(q);
    q = p; q.dt = dt(i); timeError(i) = verifyLinear(q);
end
f = canvas('Figure 4');
subplot(1,2,1); plot(dx,spaceError,'-o','LineWidth',1.6);
decorate('Grid spacing (m)','RMSE (kg/m^3)',{}); title('(a) Spatial refinement');
subplot(1,2,2); plot(dt,timeError,'-o','LineWidth',1.6);
decorate('Time step (month)','RMSE (kg/m^3)',{}); title('(b) Temporal refinement');
savePlot(f,out,'Fig04_Refinement');
writetable(table(dx,spaceError,dt,timeError),fullfile(out,'Table05_refinement.csv'));

%% Figure 2b and Appendix A
g = p; g.dx = 0.05; g.dt = 0.005; g.Kd = g.qm*g.KL;
x = (-15:g.dx:15)'; initial = 80*exp(-x.^2/4)/sqrt(4*pi);
peaks = zeros(3,1); centroid = peaks; M0 = peaks; Mf = peaks;
f = canvas('Figure 2b'); hold on
for i = 1:3
    y = march(g,models{i},x,initial,18,18,'gaussian');
    plot(x,y,'LineWidth',1.8);
    peaks(i) = max(y); centroid(i) = trapz(x,x.*y)/trapz(x,y);
    M0(i) = trapz(x,g.theta*initial+g.rho*sorbed(g,models{i},initial));
    Mf(i) = trapz(x,g.theta*y+g.rho*sorbed(g,models{i},y));
end
decorate('Distance (m)','Concentration (kg/m^3)',models(1:3));
title('(b) Contaminant migration under different sorption models at 18 months'); savePlot(f,out,'Fig02b_Gaussian');
Model = models(1:3)'; recovery_pct = 100*Mf./M0;
writetable(table(Model,centroid,peaks,M0,Mf,recovery_pct),fullfile(out,'Table04_storage.csv'));
initial = 100*exp(-x.^2/4)/sqrt(4*pi); g.KF = 1e-4;
f = canvas('Figure A1'); hold on
for exponent = [0.5 1.5]
    g.n = exponent;
    y = march(g,'Freundlich',x,initial,6,6,'gaussian');
    plot(x,y,'LineWidth',1.8);
end
decorate('Distance (m)','Concentration (kg/m^3)',{'n = 0.5','n = 1.5'});
title('Effect of the Freundlich exponent on contaminant migration at 6 months'); savePlot(f,out,'FigA1_Freundlich');

%% Figure 3
f = canvas('Figure 3');
subplot(1,2,1); hold on; c = linspace(1e-4,2,501);
for i = 2:4
    plot(c,retardation(p,models{i},c),'LineWidth',1.8);
end
set(gca,'YScale','log'); xline(Cref,'k:','HandleVisibility','off');
decorate('C (kg/m^3)','R(C)',models(2:4)); title('(a) Retardation');
subplot(1,2,2); hold on; c = linspace(0,2,501);
for i = 2:4
    plot(c,sorbed(p,models{i},c),'LineWidth',1.8);
end
xline(Cref,'k:','HandleVisibility','off');
decorate('C (kg/m^3)','S (kg/kg)',models(2:4)); legend('Location','northeast');
title('(b) Equilibrium isotherms'); savePlot(f,out,'Fig03_Sorption');

%% Figure 7
x = (0:p.dx:p.L)'; initial = zeros(size(x));
Model = models'; t50 = nan(4,1); t90 = t50;
f = canvas('Figure 7');
ax1 = subplot(1,2,1); hold(ax1,'on'); ax2 = subplot(1,2,2); hold(ax2,'on');
for i = 1:4
    [profile,t,btc] = march(p,models{i},x,initial,1400,300,'step');
    plot(ax1,x,profile/p.C0,'LineWidth',1.8);
    plot(ax2,t,btc/p.C0,'LineWidth',1.8);
    t50(i) = crossAt(t,btc/p.C0,0.5); t90(i) = crossAt(t,btc/p.C0,0.9);
end
axes(ax1); decorate('Distance (m)','C/C_0',models); title('(a) Profiles at 300 months');
axes(ax2); decorate('Time (months)','C/C_0',models); title('(b) Breakthrough at 5 m');
savePlot(f,out,'Fig07_Controlled_transport');
writetable(table(Model,t50,t90),fullfile(out,'Table07_breakthrough_months.csv'));

%% Figure 5 and exponent sensitivity from section 5.2.
for varyExponent = [false true]
    f = canvas('Freundlich sensitivity'); hold on
    if varyExponent
        values = [0.6;0.8;1]; labels = compose('n = %.1f',values);
    else
        values = [0.5;1;2]; labels = compose('C_0 = %.1f kg/m^3',values);
    end
    t50 = nan(3,1); t90 = t50;
    for i = 1:3
        q = p;
        if varyExponent
            q.n = values(i); q.KF = p.Kd/(q.n*Cref^(q.n-1));
        else
            q.C0 = values(i);
        end
        [~,t,btc] = march(q,'Freundlich',x,initial,1400,300,'step');
        y = btc/q.C0; plot(t,y,'LineWidth',1.8);
        t50(i) = crossAt(t,y,0.5); t90(i) = crossAt(t,y,0.9);
    end
    decorate('Time (months)','C/C_0',labels);
    if varyExponent
        title('Freundlich exponent sensitivity at 5 m');
        name = 'Supplement_exponent'; exponent = values;
        metrics = table(exponent,t50,t90);
    else
        title('Inlet concentration sensitivity at 5 m');
        name = 'Fig05_Inlet_concentration'; C0_kg_m3 = values;
        metrics = table(C0_kg_m3,t50,t90);
    end
    savePlot(f,out,name);
    if varyExponent, csv = 'Supplement_exponent.csv'; else, csv = 'Table06_inlet.csv'; end
    writetable(metrics,fullfile(out,csv));
end

%% Figure 6
f = canvas('Figure 6'); values = [0.05;0.1;0.2];
x50_m = zeros(3,1); width_m = zeros(3,1);
for panel = 1:2
    subplot(1,2,panel); hold on
    for i = 1:3
        q = p;
        if panel == 1, q.v = values(i); else, q.D = values(i); end
        y = march(q,'Freundlich',x,initial,300,300,'step')/q.C0;
        plot(x,y,'LineWidth',1.8);
        if panel == 1
            x50_m(i) = crossAt(x,-y,-0.5);
        else
            width_m(i) = crossAt(x,-y,-0.1)-crossAt(x,-y,-0.9);
        end
    end
    if panel == 1
        labels = compose('v = %.2f m/month',values); title('(a) Velocity');
    else
        labels = compose('D = %.2f m^2/month',values); title('(b) Dispersion');
    end
    decorate('Distance (m)','C/C_0',labels); legend('Location','northeast');
end
savePlot(f,out,'Fig06_Hydraulic_sensitivity');
v_m_month = values; D_m2_month = values;
writetable(table(v_m_month,x50_m,D_m2_month,width_m),fullfile(out,'Fig06_front_metrics.csv'));

%% Hanford application
q = p; q.dx = 0.25; q.dt = 0.001; q.v = 15; q.D = 15;
q.C0 = 45; q.n = 0.6; q.floor = 1e-12;  % concentration floor in ug/L
x = (0:q.dx:100)'; Rref = [1;3.5;17]; peak_h = zeros(3,1);
peak_norm = peak_h; falling_half_h = peak_h;
for i = 1:3
    q.Rref = Rref(i);
    [~,days,btc] = march(q,'Hanford',x,zeros(size(x)),90,90,'pulse');
    hours = 24*days;
    if i == 1, curves = zeros(numel(hours),3); end
    y = btc/q.C0; curves(:,i) = y;
    [peak_norm(i),idx] = max(y); peak_h(i) = hours(idx);
    falling_half_h(i) = crossAt(hours(idx:end),-y(idx:end),-peak_norm(i)/2);
end
peak_ug_L = peak_norm*q.C0;
writetable(table(Rref,peak_h,peak_norm,peak_ug_L,falling_half_h),fullfile(out,'Table09_Hanford.csv'));
f = canvas('Hanford pulse');
semilogx(hours(2:end),curves(2:end,:),'LineWidth',1.8);
labels = {'R_{ref} = 1','R_{ref} = 3.5','R_{ref} = 17'};
decorate('Time since injection (h)','C/C_0',labels); legend('Location','northeast');
title('Hanford U(VI) pulse at 5 m'); xlim([1 2160]);
axes('Position',[0.59 0.42 0.28 0.28]);
plot(hours,curves(:,3),'LineWidth',1.5,'Color',[0.929 0.694 0.125]);
xlim([0 2160]); grid on; title('R_{ref} = 17'); xlabel('Time (h)'); ylabel('C/C_0');
savePlot(f,out,'Fig08_Hanford_pulse');
fprintf('Results saved to %s\n',out);

function [profile,t,observed] = march(p,model,x,c,tEnd,snapshot,bc)

co = p.v*p.dt/p.dx; fo = p.D*p.dt/p.dx^2;
minR = 1;
if strcmp(model,'Linear'), minR = 1+p.rho/p.theta*p.Kd; end
assert(co+2*fo <= minR+eps(minR),'Time step violates stability bound.');
steps = round(tEnd/p.dt); snap = round(snapshot/p.dt);
t = (0:steps)'*p.dt; [~,monitor] = min(abs(x-5));
observed = zeros(steps+1,1); observed(1) = c(monitor); profile = c;
for k = 1:steps
    if strcmp(bc,'gaussian')
        c([1 end]) = 0;
    elseif strcmp(bc,'pulse')
        c(1) = p.C0*(t(k)<=5/24);
    else
        c(1) = p.C0;
    end
    mid = c(2:end-1);
    rhs = fo*(c(3:end)-2*mid+c(1:end-2))-co*(mid-c(1:end-2));
    c(2:end-1) = mid+rhs./retardation(p,model,mid);
    if ~strcmp(bc,'gaussian'), c(end) = c(end-1); end
    if strcmp(bc,'pulse'), c(1) = p.C0*(t(k+1)<=5/24); end
    observed(k+1) = c(monitor);
    if k == snap, profile = c; end
end
end

function R = retardation(p,model,c)
switch model
    case 'Hanford'
        R = 1+(p.Rref-1)*(max(c,p.floor)/p.C0).^(p.n-1);
    case 'No sorption'
        R = 1;
    case 'Linear'
        R = (1+p.rho/p.theta*p.Kd)*ones(size(c));
    case 'Langmuir'
        R = 1+p.rho/p.theta*p.qm*p.KL./(1+p.KL*c).^2;
    case 'Freundlich'
        R = 1+p.rho/p.theta*p.n*p.KF*max(c,p.floor).^(p.n-1);
    otherwise
        error('Unrecognized sorption model.');
end
end

function s = sorbed(p,model,c)
switch model
    case 'No sorption', s = zeros(size(c));
    case 'Linear', s = p.Kd*c;
    case 'Langmuir', s = p.qm*p.KL*c./(1+p.KL*c);
    case 'Freundlich', s = p.KF*c.^p.n;
    otherwise, error('Unrecognized isotherm.');
end
end

function [rmse,x,analytical,numerical] = verifyLinear(p)
x = (0:p.dx:p.L)'; months = 36;
numerical = march(p,'Linear',x,zeros(size(x)),months,months,'step');
R = 1+p.rho/p.theta*p.Kd; travel = p.v*months/R; spread = 2*sqrt(p.D*months/R);
analytical = p.C0/2*(erfc((x-travel)/spread)+exp(p.v*x/p.D).*erfc((x+travel)/spread));
rmse = sqrt(mean((numerical-analytical).^2));
end

function value = crossAt(axisValues,y,level)

idx = find(y>=level,1);
if isempty(idx)
    value = NaN;
elseif idx == 1
    value = axisValues(1);
else
    weight = (level-y(idx-1))/(y(idx)-y(idx-1));
    value = axisValues(idx-1)+weight*(axisValues(idx)-axisValues(idx-1));
end
end

function f = canvas(name)
f = figure('Name',name,'NumberTitle','off','Color','w','Position',[80 80 1000 480]);
end

function decorate(xText,yText,labels)
xlabel(xText); ylabel(yText); grid on; box on
if ~isempty(labels), legend(labels,'Location','best'); end
end

function savePlot(f,out,name)
exportgraphics(f,fullfile(out,[name '.png']),'Resolution',300);
end
