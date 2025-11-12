%--------------------------------------------------------------------------
% Matlab M-file Project: HyEQ Toolbox @  Hybrid Systems Laboratory (HSL), 
% https://hybrid.soe.ucsc.edu/software
% http://hybridsimulator.wordpress.com/
%--------------------------------------------------------------------------
% Project: Simulation of a hybrid system
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
%   See also HYEQSOLVER, PLOTARC, PLOTARC3, PLOTFLOWS, PLOTHARC,
%   PLOTHARCCOLOR, PLOTHARCCOLOR3D, PLOTHYBRIDARC, PLOTJUMPS.
%   Copyright @ Hybrid Systems Laboratory (HSL),
%   Revision: 0.0.0.3 Date: 05/20/2015 3:42:00

clearvars
close all
clc

%% Parameters
theta = [-1; -2; 1; 2; 3];

gamma = 1; % 0;
lambda = 0.1; % 0.01;
alpha = 0.2;

parameters.theta = theta;
parameters.gamma = gamma;
parameters.lambda = lambda;
parameters.alpha = alpha;

parameters.yr = 1;

%% initial condition
x0 = [0; 0; 0];
thetahat0 = [0; 0; 0; 0; 0];
psi0 = zeros(3,5);
eta0 = -x0;
Phi0 = eye(5);
Q0 = zeros(5,5);
m0 = thetahat0;
z0 = [x0;thetahat0;psi0(:);eta0;Phi0(:);Q0(:);m0];

%% simulation horizon
tspan = [0 10];
jspan = [0 1000];
config = HybridSolverConfig('RelTol', 1e-3, 'AbsTol', 1e-4,  ...
                            'Refine', 4, 'MaxStep', 0.01);

%% simulate
parameters.noise = 0;
sys = NonlinSys(parameters);
sol = sys.solve(z0, tspan, jspan, config);

parameters.noise = 1;
sys_noise = NonlinSys(parameters);
sol_noise = sys_noise.solve(z0, tspan, jspan, config);

for i = 1:length(sol.t)
    x = sol.x(i,1:3);
    Phi = reshape(sol.x(i,27:51),5,5);
    Q = reshape(sol.x(i,52:76),5,5); 

    condn(i) = cond(Phi - eye(5));

    psi1 = [x(1); 0; 0; 0; 0];
    psi2 = [0; x(1); 0; 0; 0];
    psi3 = [0; 0; x(1)^3; x(2); x(3)];
    phi = [psi1'; psi2'; psi3'];
    frobNorm(i) = norm(phi,'fro');
    
   
    eigmin(i) = min(eigs(Q));
end

condn(condn==inf) = max(condn(condn~=inf));

condn_arc = HybridArc(sol.t,sol.j,condn');

mu = 0.2;
phi_M = 6.64;
T = 2.93;

psi_M = phi_M / lambda;
sigma = sqrt(1 - 2*gamma*alpha / ((1 + gamma*psi_M^2 * T)^2) );
condn_bound = ( 1+sigma ) / ( 1 - sigma );

% figure; clf;
% plot(sol.t,condn)
% yline(condn_bound)
% ylim([0 18e+8])


%%
lineColor = linspecer(5);
blue = lineColor(1,:);
red = lineColor(2,:);
green = lineColor(3,:);
orange = lineColor(4,:);
purple = lineColor(5,:);

HybridPlotBuilder.defaults.reset()

% journal
% HybridPlotBuilder.defaults.set('flow line width', 3, ...
%                                'jump line width', 2,...
%                                'label size', 30,...
%                                'tick label size', 25,...
%                                'jump_color', red,...
%                                'jump line style',':')  
% legendFontSize = 25;

% report
% HybridPlotBuilder.defaults.set('flow line width', 3, ...
%                                'jump line width', 2,...
%                                'label size', 24,...
%                                'tick label size', 22,...
%                                't_label', '$t$ [s]',...
%                                'flow_color', blue,...
%                                'jump_color', red,...
%                                'jump line style','--')  
% scaling = 1.8;
% legendFontSize = 22;

% dissertation
HybridPlotBuilder.defaults.set('flow line width', 3, ...
                               'jump line width', 2,...
                               'label size', 23,...
                               'tick label size', 22,...
                               't_label', '$t$ [s]',...
                               'flow_color', 'blue',...
                               'jump_color', 'red',...
                               'jump line style',':')  
scaling = 1.8;
legendFontSize = 22;

% slides
% HybridPlotBuilder.defaults.set('flow line width', 3, ...
%                                'jump line width', 2,...
%                                'label size', 18,...
%                                'tick label size', 18,...
%                                'Title Size', 18, ...
%                                't_label', '$t$ [s]',...
%                                'flow_color', blue,...
%                                'jump_color', red,...
%                                'jump line style',':')  
% scaling = 1.5;
% legendFontSize = 18;

figure; clf;
tlt = tiledlayout(3, 1);
nexttile(1)
hold on
% plot(sol.t,sin(sol.t),'--r')
HybridPlotBuilder()...
    .labels('$x_1$')...
    .tLabel('')...
    .jumpMarker('none')...
    .plotFlows(sol.select(1))
grid on; box on;
xlim(tspan)

nexttile(2)
hold on
% plot(sol.t,sin(sol.t),'--r')
HybridPlotBuilder()...
    .labels('$x_2$')...
    .tLabel('')...
    .jumpMarker('none')...
    .plotFlows(sol.select(2))
grid on; box on;
xlim(tspan)

nexttile(3)
hold on
% plot(sol.t,sin(sol.t),'--r')
HybridPlotBuilder()...
    .labels('$x_3$')...
    .jumpMarker('none')...
    .plotFlows(sol.select(3))
grid on; box on;
xlim(tspan)

tlt.Padding = "none";
tlt.TileSpacing = "compact";
pos = get(gcf, 'Position');
set(gcf, 'Position',  [pos(1), pos(2), scaling*pos(3), 1.8*pos(4)])
movegui(gcf,'center')


figure; clf;
hold on
hpb = HybridPlotBuilder();
hpb.labels('$|\theta - \hat \theta|$')...
   .jumpMarker('none')...
   .flowColor(blue)...
   .legend({'Noise free'},'FontSize',legendFontSize)...
   .plotFlows(sol.select(4:8),@(x) norm(theta - x))
hpb.labels('$|\theta - \hat \theta|$')...
   .jumpMarker('none')...
   .flowColor(orange)...
   .legend({'Noisy'},'FontSize',legendFontSize)...
   .plotFlows(sol_noise.select(4:8),@(x) norm(theta - x))
grid on; box on;
xlim(tspan)
ylim([0 5])

pos = get(gcf, 'Position');
set(gcf, 'Position',  [pos(1), pos(2), scaling*pos(3), pos(4)])
set(gca, 'LooseInset', get(gca,'TightInset'))
movegui(gcf,'center')



figure; clf;
tlt = tiledlayout(3, 1);
nexttile(1)
hold on
hpb = HybridPlotBuilder();
hpb.labels('$|\theta - \hat \theta|$')...
   .tLabel('')...
   .jumpMarker('none')...
   .flowColor(blue)...
   .plotFlows(sol.select(4:8),@(x) norm(theta - x))
grid on; box on;
xlim(tspan)
yticks(0:2:5)
ylim([0 5])

nexttile(2)
hold on
hpb = HybridPlotBuilder();
hpb.labels('cond$(\Phi - I)$')...
   .tLabel('')...
   .jumpMarker('none')...
   .flowColor(blue)...
   .plotFlows(condn_arc)
p = yline(condn_bound,'k--','LineWidth',2);
grid on; box on;
xlim(tspan)
ylim([0 5e12])
yticks([0.1, 1e+05, 1e+10])
legend(p,'Upper bound on cond$(\Phi(t_1,0) - I)$','FontSize',legendFontSize-3,'interpreter','Latex')
set(gca, 'YScale', 'log')

nexttile(3)
hold on
hpb = HybridPlotBuilder();
hpb.labels('$x_1 - x_r$')...
   .jumpMarker('none')...
   .flowColor(blue)...
   .plotFlows(sol.select(1),@(x1) x1 - parameters.yr)
grid on; box on;
xlim(tspan)

tlt.Padding = "none";
tlt.TileSpacing = "compact";
pos = get(gcf, 'Position');
set(gcf, 'Position',  [pos(1), pos(2), scaling*pos(3), 1.8*pos(4)])
movegui(gcf,'center')
