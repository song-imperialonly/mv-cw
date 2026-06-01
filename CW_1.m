%%
clc;
clear;
close all;

set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');


%%
num1 = [1 -2];
num2 = [1 1 1.25];
num3 = [1 0.6 9.09];

den1 = [1 -1];
den2 = [1 0.2 1.01];
den3 = [1 0.2 25.01];

num = conv(conv(num1,num2),num3);
den = conv(conv(den1,den2),den3);

g = tf(num,den);

disp(num);

disp(den);

g

[A,B,C,D] = tf2ss(num,den);

disp('A = '); disp(A);
disp('B = '); disp(B);
disp('C = '); disp(C);
disp('D = '); disp(D);

g_ss = ss(A,B,C,D);
g_ss

poles_eig = eig(A);
zeros_tzero = tzero(A,B,C,D);

disp(poles_eig);

disp(zeros_tzero);

poles_roots = roots(den);
zeros_roots = roots(num);

disp(poles_roots);

disp(zeros_roots);




%%

w = logspace(-2,3,150);

[mag,~,wout] = bode(g,w);
mag = squeeze(mag);
wout = wout(:);
mag_dB = 20*log10(mag(:));

wp_real   = 1;
wp_pair_1 = sqrt(1.01);
wp_pair_2 = sqrt(25.01);

wz_real   = 2;
wz_pair_1 = sqrt(1.25);
wz_pair_2 = sqrt(9.09);

asym_dB = 20*log10(abs(dcgain(g))) * ones(size(wout));

asym_dB = asym_dB + 20*log10(max(wout/wz_real,1));
asym_dB = asym_dB + 40*log10(max(wout/wz_pair_1,1));
asym_dB = asym_dB + 40*log10(max(wout/wz_pair_2,1));

asym_dB = asym_dB - 20*log10(max(wout/wp_real,1));
asym_dB = asym_dB - 40*log10(max(wout/wp_pair_1,1));
asym_dB = asym_dB - 40*log10(max(wout/wp_pair_2,1));

figure;
h1 = semilogx(wout,mag_dB,'LineWidth',1.2);
hold on;
h2 = semilogx(wout,asym_dB,'-.','LineWidth',1.2);
set(gca, 'FontSize',15);
grid on;

xlabel('$\omega$ (rad/s)');
ylabel('$20\log_{10}|g(j\omega)|$ (dB)');

break_freqs = [wp_real, wp_pair_1, wz_pair_1, wz_real, wz_pair_2, wp_pair_2];

for k = 1:length(break_freqs)
    hx = xline(break_freqs(k),'--','LineWidth',1.2);
    hx.Annotation.LegendInformation.IconDisplayStyle = 'off';
end

legend([h1 h2], ...
    {'Frequency response of $g(s)$','Change of asymptotes'}, ...
    'Location','best');

hold off;


% savefig('S2.4.fig');
% 
% filename = 'S2.4.pdf';  
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position'); 
% 
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]); 
% 
% print(gcf, filename, '-dpdf', '-painters');




%%

s = tf('s');

Gam = 15;

W1 = Gam/(s+5)^2;
W1_inv = minreal(1/W1);

W1

W1_inv


W2 = tf(1e-4);
W3 = tf(1e-4);

W2_inv = minreal(1/W2);
W3_inv = minreal(1/W3);

W2

W3

W3_inv

G = g;


P = augw(G,W1,W2,W3);

P


nmeas = 1;
ncont = 1;

[K,CL,gopt] = hinfsyn(P,nmeas,ncont);

K = minreal(K);

K


K_tf = minreal(tf(K),1e-7);
K_zpk = zpk(K_tf);

K_tf

K_zpk

[Ak,Bk,Ck,Dk] = ssdata(K);

disp('Ak = '); disp(Ak);
disp('Bk = '); disp(Bk);
disp('Ck = '); disp(Ck);
disp('Dk = '); disp(Dk);



L = minreal(G*K);

S = minreal(feedback(1,L));      
T = minreal(feedback(L,1));     
KS = minreal(K*S);             

W1S = minreal(W1*S);
W2KS = minreal(W2*KS);
W3T = minreal(W3*T);

Obj = [W1S; W2KS; W3T];



[W1S_norm,W1S_fpeak] = norm(W1S,inf);
[Obj_norm,Obj_fpeak] = norm(Obj,inf);



disp(pole(S));

disp(pole(K));

disp(tzero(K));



w = logspace(-2,3,400);

figure;
bodemag(W1_inv,W3_inv,S,T,w);
grid on;

h = gcr;
opt = getoptions(h);

opt.Title.FontSize = 15;
opt.XLabel.FontSize = 15;
opt.YLabel.FontSize = 15;
opt.TickLabel.FontSize = 15;

setoptions(h,opt);

% savefig('S8.1.fig');
% 
% filename = 'S8.1.pdf';
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position');
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]);
% 
% print(gcf, filename, '-dpdf', '-painters');


[magW1S,~,wout] = bode(W1S,w);
magW1S = squeeze(magW1S);

figure;
h5 = semilogx(wout,20*log10(magW1S),'LineWidth',1.2);
hold on;
h6 = yline(0,'--','LineWidth',1.2);
hx = xline(5,'r:','LineWidth',1.2);

set(gca, 'FontSize',15);
grid on;
ylim([-95 5]);

xlabel('Frequency (rad/s)');
ylabel('Magnitude (dB)');

legend([h5 h6 hx], ...
       {'$|W_1S|$','Bound','Frequency range'}, ...
       'Location','best');

hold off;

% savefig('S8.2.fig');
% 
% filename = 'S8.2.pdf';
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position');
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]);
% 
% print(gcf, filename, '-dpdf', '-painters');


[magW2KS,~,wout] = bode(W2KS,w);
magW2KS = squeeze(magW2KS);

[magW3T,~,~] = bode(W3T,w);
magW3T = squeeze(magW3T);

figure;
h7 = semilogx(wout,20*log10(magW1S),'LineWidth',1.2);
hold on;
h8 = semilogx(wout,20*log10(magW2KS),'LineWidth',1.2);
h9 = semilogx(wout,20*log10(magW3T),'LineWidth',1.2);
h10 = yline(0,'--','LineWidth',1.2);
hx = xline(5,'r:','LineWidth',1.2);

set(gca, 'FontSize',15);
grid on;
ylim([-95 5]);

xlabel('Frequency (rad/s)');
ylabel('Magnitude (dB)');

legend([h7 h8 h9 h10 hx], ...
       {'$|W_1S|$','$|W_2KS|$','$|W_3T|$','Bound','Frequency range'}, ...
       'Location','best');

hold off;

% savefig('S8.3.fig');
% 
% filename = 'S8.3.pdf';
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position');
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]);
% 
% print(gcf, filename, '-dpdf', '-painters');



%% 

format short e

L = G*K;

S = feedback(1,L);     
T = feedback(L,1);     

cl_poles_S = pole(S);
cl_poles_T = pole(T);

cl_poles_CL = pole(CL);

disp(cl_poles_S);

disp(cl_poles_T);

disp(cl_poles_CL);

tol = 1e-7;


K_poles = pole(K);
K_zeros = tzero(K);

disp(K_poles);

disp(K_zeros);


G_poles = pole(G);
G_zeros = tzero(G);

disp(G_poles);

disp(G_zeros);

G_stable_poles = G_poles(real(G_poles) < 0);

G_stable_minphase_zeros = G_zeros(real(G_zeros) < 0);

G_unstable_poles = G_poles(real(G_poles) > 0);

G_nmp_zeros = G_zeros(real(G_zeros) > 0);

disp(G_stable_poles);

disp(G_stable_minphase_zeros);

disp(G_unstable_poles);

disp(G_nmp_zeros);


nearest_K_zero = zeros(size(G_stable_poles));
distance_zero_match = zeros(size(G_stable_poles));

for i = 1:length(G_stable_poles)
    [distance_zero_match(i),idx] = min(abs(K_zeros - G_stable_poles(i)));
    nearest_K_zero(i) = K_zeros(idx);
end

T_zero_match = table(G_stable_poles, nearest_K_zero, distance_zero_match, ...
    'VariableNames', {'StablePlantPole','NearestControllerZero','Distance'});

disp(T_zero_match);


nearest_K_pole = zeros(size(G_stable_minphase_zeros));
distance_pole_match = zeros(size(G_stable_minphase_zeros));

for i = 1:length(G_stable_minphase_zeros)
    [distance_pole_match(i),idx] = min(abs(K_poles - G_stable_minphase_zeros(i)));
    nearest_K_pole(i) = K_poles(idx);
end

T_pole_match = table(G_stable_minphase_zeros, nearest_K_pole, distance_pole_match, ...
    'VariableNames', {'StableMinPhasePlantZero','NearestControllerPole','Distance'});

disp(T_pole_match);


KS = K*S;
GS = G*S;

internal_maps = [S; T; KS; GS];


L = minreal(G*K);
T = minreal(feedback(L,1));

[T_norm,T_fpeak] = norm(T,inf);


delta_max = 1/T_norm;



%% 

s = tf('s');
G = g;

w = logspace(-2,3,400);


Gam_old = 15;

W1_old = Gam_old/(s+5)^2;
W1_inv_old = minreal(1/W1_old);

W2_old = tf(1e-4);
W3_old = tf(1e-4);
W3_inv_old = minreal(1/W3_old);

P_old = augw(G,W1_old,W2_old,W3_old);

nmeas = 1;
ncont = 1;

[K_old,CL_old,gopt_old] = hinfsyn(P_old,nmeas,ncont);
K_old = minreal(K_old);

L_old = minreal(G*K_old);
S_old = minreal(feedback(1,L_old));
T_old = minreal(feedback(L_old,1));
KS_old = minreal(K_old*S_old);

W1S_old = minreal(W1_old*S_old);
W2KS_old = minreal(W2_old*KS_old);
W3T_old = minreal(W3_old*T_old);

Obj_old = [W1S_old; W2KS_old; W3T_old];

[W1S_old_norm,W1S_old_fpeak] = norm(W1S_old,inf);
[W3T_old_norm,W3T_old_fpeak] = norm(W3T_old,inf);
[Obj_old_norm,Obj_old_fpeak] = norm(Obj_old,inf);
[T_old_norm,T_old_fpeak] = norm(T_old,inf);

delta_old = 1/T_old_norm;


Gam_new = 11;

W1_new = Gam_new/(s+5)^2;
W1_inv_new = minreal(1/W1_new);

W2_new = tf(1e-4);

W3_inv_new = (1 + 0.01*s)/(0.01*s);
W3_new = minreal(1/W3_inv_new);

W1_new

W1_inv_new

W2_new

W3_new

W3_inv_new

P_new = augw(G,W1_new,W2_new,W3_new);

P_new


[K_new,CL_new,gopt_new] = hinfsyn(P_new,nmeas,ncont);
K_new = minreal(K_new);

K_new


K_new_tf = minreal(tf(K_new),1e-7);
K_new_zpk = zpk(K_new_tf);

K_new_tf

K_new_zpk

[Ak_new,Bk_new,Ck_new,Dk_new] = ssdata(K_new);

disp('Ak_new = '); disp(Ak_new);
disp('Bk_new = '); disp(Bk_new);
disp('Ck_new = '); disp(Ck_new);
disp('Dk_new = '); disp(Dk_new);

L_new = minreal(G*K_new);

S_new = minreal(feedback(1,L_new));
T_new = minreal(feedback(L_new,1));
KS_new = minreal(K_new*S_new);

W1S_new = minreal(W1_new*S_new);
W2KS_new = minreal(W2_new*KS_new);
W3T_new = minreal(W3_new*T_new);

Obj_new = [W1S_new; W2KS_new; W3T_new];


[W1S_new_norm,W1S_new_fpeak] = norm(W1S_new,inf);
[W2KS_new_norm,W2KS_new_fpeak] = norm(W2KS_new,inf);
[W3T_new_norm,W3T_new_fpeak] = norm(W3T_new,inf);
[Obj_new_norm,Obj_new_fpeak] = norm(Obj_new,inf);
[T_new_norm,T_new_fpeak] = norm(T_new,inf);

delta_new = 1/T_new_norm;

improvement_factor = delta_new/delta_old;


figure;
bodemag(W1_inv_new,W3_inv_new,S_new,T_new,w);
grid on;

h = gcr;
opt = getoptions(h);

opt.Title.FontSize = 15;
opt.XLabel.FontSize = 15;
opt.YLabel.FontSize = 15;
opt.TickLabel.FontSize = 15;

setoptions(h,opt);

% savefig('S14.1.fig');
% 
% filename = 'S14.1.pdf';
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position');
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]);
% 
% print(gcf, filename, '-dpdf', '-painters');


[magT_old,~,wout] = bode(T_old,w);
magT_old = squeeze(magT_old);

[magT_new,~,~] = bode(T_new,w);
magT_new = squeeze(magT_new);

[magW3inv_new,~,~] = bode(W3_inv_new,w);
magW3inv_new = squeeze(magW3inv_new);

figure;
h2 = semilogx(wout,20*log10(magT_new),'LineWidth',1.2);
hold on;
h1 = semilogx(wout,20*log10(magT_old),'LineWidth',1.2);
h3 = semilogx(wout,20*log10(magW3inv_new),'k--','LineWidth',1.2);

set(gca,'FontSize',15);
grid on;

xlabel('Frequency (rad/s)');
ylabel('Magnitude (dB)');

legend([h1 h2 h3], ...
       {'$|T|_{\mathrm{old}}$','$|T|_{\mathrm{new}}$','$|W_3^{-1}|_{\mathrm{new}}$'}, ...
       'Location','best');

hold off;

% savefig('S14.2.fig');
% 
% filename = 'S14.2.pdf';
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position');
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]);
% 
% print(gcf, filename, '-dpdf', '-painters');


[magW1S_new,~,wout] = bode(W1S_new,w);
magW1S_new = squeeze(magW1S_new);


[magW3T_new,~,~] = bode(W3T_new,w);
magW3T_new = squeeze(magW3T_new);


[magW2KS_new,~,~] = bode(W2KS_new,w);
magW2KS_new = squeeze(magW2KS_new);

figure;
h8 = semilogx(wout,20*log10(magW1S_new),'LineWidth',1.2);
hold on;
h9 = semilogx(wout,20*log10(magW2KS_new),'LineWidth',1.2);
h10 = semilogx(wout,20*log10(magW3T_new),'LineWidth',1.2);
h11 = yline(0,'--','LineWidth',1.2);
hx = xline(5,'r:','LineWidth',1.2);

set(gca,'FontSize',15);
grid on;
ylim([-95 5]);

xlabel('Frequency (rad/s)');
ylabel('Magnitude (dB)');

legend([h8 h9 h10 h11 hx], ...
       {'$|W_1S|$','$|W_2KS|$','$|W_3T|$','Bound','Frequency range'}, ...
       'Location','best');

hold off;

% savefig('S14.3.fig');
% 
% filename = 'S14.3.pdf';
% set(gcf, 'Units', 'inches');
% figPos = get(gcf, 'Position');
% 
% set(gcf, 'PaperPositionMode', 'auto');
% set(gcf, 'PaperUnits', 'inches');
% set(gcf, 'PaperSize', [figPos(3), figPos(4)]);
% 
% print(gcf, filename, '-dpdf', '-painters');



%% Simulink Model Boot Code
%
%
% This part of the code would connect to Simulink.
% Run this part only after running all previous parts.
%

if exist('G','var') ~= 1
    if exist('g','var') == 1
        G = g;
    else
        error('Neither G nor g exists in the workspace.');
    end
end

if exist('K_old','var') ~= 1
    error('K_old does not exist. Run Step 13-14 first.');
end

if exist('K_new','var') ~= 1
    error('K_new does not exist. Run Step 13-14 first.');
end


L_old = minreal(G*K_old);
T_old = minreal(feedback(L_old,1));

L_new = minreal(G*K_new);
T_new = minreal(feedback(L_new,1));

T_old_ss = ss(T_old);
[AT_old,BT_old,CT_old,DT_old] = ssdata(T_old_ss);

T_new_ss = ss(T_new);
[AT_new,BT_new,CT_new,DT_new] = ssdata(T_new_ss);


[T_old_norm,T_old_fpeak] = norm(T_old,inf);
[T_new_norm,T_new_fpeak] = norm(T_new,inf);


mdl = 's15';
load_system(mdl);

tEnd = 30;
dt = 1e-3;
t = (0:dt:tEnd)';

set_param(mdl, ...
    'Solver','ode15s', ...
    'MaxStep','1e-3', ...
    'RelTol','1e-6', ...
    'ReturnWorkspaceOutputs','on');


r_step = double(t >= 1);
r_ts = timeseries(r_step,t);


[t_old_step,r_old_step,y_old_step,e_old_step] = ...
    run_tracking_model(mdl,AT_old,BT_old,CT_old,DT_old,r_ts,tEnd);


[t_new_step,r_new_step,y_new_step,e_new_step] = ...
    run_tracking_model(mdl,AT_new,BT_new,CT_new,DT_new,r_ts,tEnd);


figure;
h1 = plot(t_old_step,r_old_step,'k--','LineWidth',1.2);
hold on;
h2 = plot(t_old_step,y_old_step,'Color','#D95319','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output');

legend([h2 h1], ...
       {'$y_{\mathrm{old}}$','Step reference'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_old_step_output');


figure;
h3 = plot(t_old_step,e_old_step,'Color','#EDB120','LineWidth',1.2);
hold on;
h4 = yline(0,'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Tracking error');

legend([h3 h4], ...
       {'$e_{\mathrm{old}}$','Zero error'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_old_step_error');


figure;
h5 = plot(t_new_step,r_new_step,'k--','LineWidth',1.2);
hold on;
h6 = plot(t_new_step,y_new_step,'Color','#0072BD','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output');

legend([h6 h5], ...
       {'$y_{\mathrm{new}}$','Step reference'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_new_step_output');

figure;
h7 = plot(t_new_step,e_new_step,'Color','#7E2F8E','LineWidth',1.2);
hold on;
h8 = yline(0,'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Tracking error');

legend([h7 h8], ...
       {'$e_{\mathrm{new}}$','Zero error'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_new_step_error');

ess_old_step = abs(r_old_step(end) - y_old_step(end));
ess_new_step = abs(r_new_step(end) - y_new_step(end));

maxerr_old_step = max(abs(e_old_step));
maxerr_new_step = max(abs(e_new_step));

ise_old_step = trapz(t_old_step,e_old_step.^2);
ise_new_step = trapz(t_new_step,e_new_step.^2);


r_pulse = double(t >= 2 & t <= 8);
r_ts = timeseries(r_pulse,t);


[t_old_pulse,r_old_pulse,y_old_pulse,e_old_pulse] = ...
    run_tracking_model(mdl,AT_old,BT_old,CT_old,DT_old,r_ts,tEnd);


[t_new_pulse,r_new_pulse,y_new_pulse,e_new_pulse] = ...
    run_tracking_model(mdl,AT_new,BT_new,CT_new,DT_new,r_ts,tEnd);


figure;
h9 = plot(t_old_pulse,r_old_pulse,'k--','LineWidth',1.2);
hold on;
h10 = plot(t_old_pulse,y_old_pulse,'Color','#D95319','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output');

legend([h10 h9], ...
       {'$y_{\mathrm{old}}$','Pulse reference'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_old_pulse_output');

figure;
h11 = plot(t_old_pulse,e_old_pulse,'Color','#EDB120','LineWidth',1.2);
hold on;
h12 = yline(0,'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Tracking error');

legend([h11 h12], ...
       {'$e_{\mathrm{old}}$','Zero error'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_old_pulse_error');

figure;
h13 = plot(t_new_pulse,r_new_pulse,'k--','LineWidth',1.2);
hold on;
h14 = plot(t_new_pulse,y_new_pulse,'Color','#0072BD','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output');

legend([h14 h13], ...
       {'$y_{\mathrm{new}}$','Pulse reference'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_new_pulse_output');

figure;
h15 = plot(t_new_pulse,e_new_pulse,'Color','#7E2F8E','LineWidth',1.2);
hold on;
h16 = yline(0,'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Tracking error');

legend([h15 h16], ...
       {'$e_{\mathrm{new}}$','Zero error'}, ...
       'Location','best');

xlim([0 15]);
ylim([-8 8]);

hold off;

% save_current_fig_pdf('S15_new_pulse_error');

maxerr_old_pulse = max(abs(e_old_pulse));
maxerr_new_pulse = max(abs(e_new_pulse));

ise_old_pulse = trapz(t_old_pulse,e_old_pulse.^2);
ise_new_pulse = trapz(t_new_pulse,e_new_pulse.^2);



% Local helper functions

function [t,r_data,y_data,e_data] = run_tracking_model(mdl,AT,BT,CT,DT,r_ts,tEnd)

    assignin('base','AT',AT);
    assignin('base','BT',BT);
    assignin('base','CT',CT);
    assignin('base','DT',DT);
    assignin('base','r_ts',r_ts);

    simOut = sim(mdl,'StopTime',num2str(tEnd));

    [t,r_data] = local_get_timeseries(simOut,'r_sim');
    [~,y_data] = local_get_timeseries(simOut,'y_sim');
    [~,e_data] = local_get_timeseries(simOut,'e_sim');

end

function [t,data] = local_get_timeseries(simOut,varName)

    try
        sig = simOut.get(varName);
    catch
        sig = evalin('base',varName);
    end

    if isa(sig,'timeseries')
        t = sig.Time;
        data = sig.Data;
    else
        error('Variable %s is not saved as a timeseries. Check the To Workspace block settings.',varName);
    end

    data = squeeze(data);

end

function save_current_fig_pdf(name)

    savefig([name '.fig']);

    filename = [name '.pdf'];
    set(gcf,'Units','inches');
    figPos = get(gcf,'Position');

    set(gcf,'PaperPositionMode','auto');
    set(gcf,'PaperUnits','inches');
    set(gcf,'PaperSize',[figPos(3),figPos(4)]);

    print(gcf,filename,'-dpdf','-painters');

end

