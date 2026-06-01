%%
clc;
clear;
close all;

set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');




%% 

A = [ -2.2567e-02  -3.6617e+01  -1.8897e+01  -3.2090e+01   3.2509e+00  -7.6257e-01;
       9.2572e-05  -1.8997e+00   9.8312e-01  -7.2562e-04  -1.7080e-01  -4.9652e-03;
       1.2338e-02   1.1720e+01  -2.6316e+00   8.7582e-04  -3.1604e+01   2.2396e+01;
       0            0             1.0000e+00   0            0             0;
       0            0             0             0           -3.0000e+01   0;
       0            0             0             0            0           -3.0000e+01 ];

B = [ 0   0;
      0   0;
      0   0;
      0   0;
      30  0;
      0   30 ];

C = [ 0  1  0  0  0  0;
      0  0  0  1  0  0 ];

D = zeros(2,2);

G = ss(A,B,C,D);

G



poles_G = eig(A);
zeros_G = tzero(G);

disp(poles_G);

disp(zeros_G);

unstable_poles = poles_G(real(poles_G) > 0);
stable_poles = poles_G(real(poles_G) < 0);

rhp_zeros = zeros_G(real(zeros_G) > 0);
lhp_zeros = zeros_G(real(zeros_G) < 0);
imag_axis_zeros = zeros_G(abs(real(zeros_G)) < 1e-8);

disp(stable_poles);

disp(unstable_poles);

disp(lhp_zeros);

disp(rhp_zeros);

disp(imag_axis_zeros);


w = logspace(-3,4,800);

figure;
sigma(G,w);
grid on;

h = gcr;
opt = getoptions(h);
opt.Title.FontSize = 15;
opt.XLabel.FontSize = 15;
opt.YLabel.FontSize = 15;
opt.TickLabel.FontSize = 15;
setoptions(h,opt);

% savefig('2.p.2.fig');
% 
% filename = '2.p.2.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');



[sv,wout] = sigma(G,w);

sv_max = squeeze(sv(1,:));
sv_min = squeeze(sv(2,:));

[svmax_peak,idx_max] = max(sv_max);
w_svmax_peak = wout(idx_max);

[svmin_peak,idx_min] = max(sv_min);
w_svmin_peak = wout(idx_min);


condition_number = sv_max ./ sv_min;

figure;
bodemag(G,w);
grid on;

h = gcr;
opt = getoptions(h);
opt.Title.FontSize = 15;
opt.XLabel.FontSize = 15;
opt.YLabel.FontSize = 15;
opt.TickLabel.FontSize = 15;
setoptions(h,opt);

% savefig('2.p.1.fig');
% 
% filename = '2.p.1.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');


G0 = dcgain(G);

disp(G0);

rank_G0 = rank(G0);




%% 


if exist('G','var') ~= 1

    A = [ -2.2567e-02  -3.6617e+01  -1.8897e+01  -3.2090e+01   3.2509e+00  -7.6257e-01;
           9.2572e-05  -1.8997e+00   9.8312e-01  -7.2562e-04  -1.7080e-01  -4.9652e-03;
           1.2338e-02   1.1720e+01  -2.6316e+00   8.7582e-04  -3.1604e+01   2.2396e+01;
           0            0             1.0000e+00   0            0             0;
           0            0             0             0           -3.0000e+01   0;
           0            0             0             0            0           -3.0000e+01 ];

    B = [ 0   0;
          0   0;
          0   0;
          0   0;
          30  0;
          0   30 ];

    C = [ 0  1  0  0  0  0;
          0  0  0  1  0  0 ];

    D = zeros(2,2);

    G = ss(A,B,C,D);

end


s = tf('s');
I2 = eye(2);



rho = 1e-3;
W2 = rho*I2;

disp(W2);


omegaH_T = 1e5;

w3 = 10*((s/100)/(1+s/omegaH_T))^2;
W3 = w3*I2;

W3


omegaB = 1;       
M = 2;          

alpha_list = 0.05:0.005:0.80;

objective_margin = 0.98;

scan_results = [];


for alpha = alpha_list

    omegaH_S = (M/alpha)*omegaB;

    w1 = (1/alpha)*(1+s/omegaH_S)/(1+s/omegaB);
    W1 = w1*I2;

    P = augw(G,W1,W2,W3);

    try
        [Ktmp,CLtmp,gamma_tmp] = local_hinfsyn(P,2,2);
        Ktmp = minreal(Ktmp);

        Ltmp  = minreal(G*Ktmp);
        Stmp  = minreal(feedback(I2,Ltmp));
        Ttmp  = minreal(feedback(Ltmp,I2));
        KStmp = minreal(Ktmp*Stmp);

        W1Stmp  = minreal(W1*Stmp);
        W2KStmp = minreal(W2*KStmp);
        W3Ttmp  = minreal(W3*Ttmp);

        Objtmp = [W1Stmp;
                  W2KStmp;
                  W3Ttmp];

        gObj_tmp = norm(Objtmp,inf);
        stable_tmp = isstable(Objtmp) && isstable(CLtmp);

        fprintf('alpha = %.3f, gamma = %.4f, ||Obj|| = %.4f, stable = %d\n', ...
                alpha,gamma_tmp,gObj_tmp,stable_tmp);

        scan_results = [scan_results;
                        alpha gamma_tmp gObj_tmp stable_tmp];

    catch ME

        fprintf('alpha = %.3f failed: %s\n',alpha,ME.message);

        scan_results = [scan_results;
                        alpha NaN NaN 0];

    end

end


valid_idx = find(scan_results(:,4) == 1 & ...
                 ~isnan(scan_results(:,3)) & ...
                 scan_results(:,3) <= objective_margin);

if isempty(valid_idx)

    warning(objective_margin);

    valid_obj_idx = find(~isnan(scan_results(:,3)));

    if isempty(valid_obj_idx)
        error('increase W2');
    end

    [~,local_idx] = min(scan_results(valid_obj_idx,3));
    best_idx = valid_obj_idx(local_idx);

else

   
    best_idx = valid_idx(1);

end

alpha_best = scan_results(best_idx,1);
gObj_best_scan = scan_results(best_idx,3);


omegaH_S = (M/alpha_best)*omegaB;

w1 = (1/alpha_best)*(1+s/omegaH_S)/(1+s/omegaB);
W1 = w1*I2;

P = augw(G,W1,W2,W3);


W1

disp(W2);

W3


Pss = ss(P);
[AP,BP,CP,DP] = ssdata(Pss);


fprintf('\nSize of AP = %d x %d\n',size(AP,1),size(AP,2));
disp('AP = ');
disp(AP);

fprintf('\nSize of BP = %d x %d\n',size(BP,1),size(BP,2));
disp('BP = ');
disp(BP);

fprintf('\nSize of CP = %d x %d\n',size(CP,1),size(CP,2));
disp('CP = ');
disp(CP);

fprintf('\nSize of DP = %d x %d\n',size(DP,1),size(DP,2));
disp('DP = ');
disp(DP);





%% 

format short e

if exist('G','var') ~= 1
    error('G does not exist. Run Preliminary analysis or Step 1 first.');
end

if exist('W1','var') ~= 1 || exist('W2','var') ~= 1 || exist('W3','var') ~= 1
    error('W1, W2 or W3 does not exist. Run Step 1 first.');
end

if exist('P','var') ~= 1
    error('P does not exist. Run Step 1 first to form P using augw.');
end

nmeas = 2;
ncont = 2;

try
    opts = hinfsynOptions('Display','on');
    [K,CL,gopt] = hinfsyn(P,nmeas,ncont,opts);
catch
    [K,CL,gopt] = hinfsyn(P,nmeas,ncont);
end

K = minreal(K);

fprintf('\nH-infinity synthesis completed.\n');
fprintf('Achieved gamma = %.6f\n',gopt);

fprintf('\nController size:\n');
fprintf('K has %d outputs and %d inputs.\n',size(K,1),size(K,2));

disp('Controller K(s) = ');
K

Kss = ss(K);
[AK,BK,CK,DK] = ssdata(Kss);


fprintf('\nSize of AK = %d x %d\n',size(AK,1),size(AK,2));
disp('AK = ');
disp(AK);

fprintf('\nSize of BK = %d x %d\n',size(BK,1),size(BK,2));
disp('BK = ');
disp(BK);

fprintf('\nSize of CK = %d x %d\n',size(CK,1),size(CK,2));
disp('CK = ');
disp(CK);

fprintf('\nSize of DK = %d x %d\n',size(DK,1),size(DK,2));
disp('DK = ');
disp(DK);


L = G*K;

S = feedback(eye(size(G,1)),L);

T = feedback(L,eye(size(G,1)));

L = minreal(L);
S = minreal(S);
T = minreal(T);

KS = minreal(K*S);

W1S  = minreal(W1*S);
W2KS = minreal(W2*KS);
W3T  = minreal(W3*T);

Obj = [W1S;
       W2KS;
       W3T];


[gObj,wObj] = norm(Obj,inf);
[gCL,wCL]   = norm(CL,inf);

[gS,wS_peak]       = norm(S,inf);
[gT,wT_peak]       = norm(T,inf);
[gKS,wKS_peak]     = norm(KS,inf);
[gW1S,wW1S_peak]   = norm(W1S,inf);
[gW2KS,wW2KS_peak] = norm(W2KS,inf);
[gW3T,wW3T_peak]   = norm(W3T,inf);

fprintf('gamma from hinfsyn        = %.6f\n',gopt);
fprintf('||CL||_inf               = %.6f at %.6f rad/s\n',gCL,wCL);
fprintf('||[W1S;W2KS;W3T]||_inf   = %.6f at %.6f rad/s\n',gObj,wObj);

fprintf('\nWeighted channels:\n');
fprintf('||W1S||_inf              = %.6e at %.6f rad/s\n',gW1S,wW1S_peak);
fprintf('||W2KS||_inf             = %.6e at %.6f rad/s\n',gW2KS,wW2KS_peak);
fprintf('||W3T||_inf              = %.6e at %.6f rad/s\n',gW3T,wW3T_peak);

fprintf('\nUnweighted functions:\n');
fprintf('||S||_inf                = %.6e at %.6f rad/s\n',gS,wS_peak);
fprintf('||T||_inf                = %.6e at %.6f rad/s\n',gT,wT_peak);
fprintf('||KS||_inf               = %.6e at %.6f rad/s\n',gKS,wKS_peak);

if gObj <= 1
    fprintf('\nThe mixed-sensitivity objective is satisfied because ||Obj||_inf <= 1.\n');
else
    fprintf('\nThe mixed-sensitivity objective is not fully satisfied because ||Obj||_inf > 1.\n');
end


w = logspace(-2,3,400);

W1_inv = inv(W1);
W3_inv = inv(W3);


figure;
sigma(W1_inv,S,w);
grid on;

try
    h = gcr;
    opt = getoptions(h);
    opt.Title.FontSize = 15;
    opt.XLabel.FontSize = 15;
    opt.YLabel.FontSize = 15;
    opt.TickLabel.FontSize = 15;
    setoptions(h,opt);
catch
end

% savefig('2.2.sen.fig');
% 
% filename = '2.2.sen.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');


figure;
sigma(W3_inv,T,w);
grid on;


try
    h = gcr;
    opt = getoptions(h);
    opt.Title.FontSize = 15;
    opt.XLabel.FontSize = 15;
    opt.YLabel.FontSize = 15;
    opt.TickLabel.FontSize = 15;
    setoptions(h,opt);
catch
end

% savefig('2.2.rob.fig');
% 
% filename = '2.2.rob.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');






%%

if exist('G','var') ~= 1
    error('G does not exist. Run Preliminary analysis first.');
end

if exist('W1','var') ~= 1 || exist('W2','var') ~= 1 || exist('W3','var') ~= 1
    error('W1, W2 or W3 does not exist. Run Step 1 first.');
end

if exist('P','var') ~= 1
    error('P does not exist. Run Step 1 first.');
end

if exist('K','var') ~= 1
    fprintf('K does not exist. Running hinfsyn(P,2,2) first.\n');

    [K,CL,gopt] = hinfsyn(P,2,2);
    K = minreal(K);

else
    fprintf('K already exists from Step 2.\n');

    if exist('CL','var') ~= 1 || exist('gopt','var') ~= 1
        [~,CL,gopt] = hinfsyn(P,2,2);
    end
end

if exist('alpha_best','var') == 1
    gamma_tune = alpha_best;

    fprintf('\nTuned performance parameter:\n');
    fprintf('gamma_tune = alpha_best = %.6f\n',gamma_tune);
else
    warning('alpha_best does not exist. The selected tuning value cannot be displayed.');
end

fprintf('\nController synthesis result:\n');
fprintf('Achieved H-infinity gamma from hinfsyn = %.6f\n',gopt);

w = logspace(-2,3,400);

L = G*K;

S = feedback(eye(size(G,1)),L);

T = feedback(L,eye(size(G,1)));

L = minreal(L);
S = minreal(S);
T = minreal(T);

KS = minreal(K*S);

W1S  = minreal(W1*S);
W2KS = minreal(W2*KS);
W3T  = minreal(W3*T);

Obj = [W1S;
       W2KS;
       W3T];



[gObj,wObj] = norm(Obj,inf);
[gW1S,wW1S] = norm(W1S,inf);
[gW2KS,wW2KS] = norm(W2KS,inf);
[gW3T,wW3T] = norm(W3T,inf);

fprintf('||W1*S||_inf              = %.6e at %.6f rad/s\n',gW1S,wW1S);
fprintf('||W2*K*S||_inf            = %.6e at %.6f rad/s\n',gW2KS,wW2KS);
fprintf('||W3*T||_inf              = %.6e at %.6f rad/s\n',gW3T,wW3T);
fprintf('||[W1S;W2KS;W3T]||_inf    = %.6e at %.6f rad/s\n',gObj,wObj);

if gObj <= 1
    fprintf('The mixed-sensitivity specification is satisfied.\n');
else
    fprintf('The mixed-sensitivity specification is not fully satisfied.\n');
end


figure;

try
    sigma(1/W1,1/W3,S,T,w);
catch
    sigma(inv(W1),inv(W3),S,T,w);
end

grid on;


try
    h = gcr;
    opt = getoptions(h);
    opt.Title.FontSize = 15;
    opt.XLabel.FontSize = 15;
    opt.YLabel.FontSize = 15;
    opt.TickLabel.FontSize = 15;
    setoptions(h,opt);
catch
end

% savefig('2.3.fig');
% 
% filename = '2.3.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');





%% Searching
%
% Estimated running time for this part: 5 minutes
%


if exist('G','var') ~= 1
    error('G does not exist. Run Preliminary analysis first.');
end

if exist('W1','var') ~= 1 || exist('W2','var') ~= 1 || exist('W3','var') ~= 1
    error('W1, W2 or W3 does not exist. Run Step 1 first.');
end

if exist('K','var') ~= 1
    error('K does not exist. Run Step 2 or Step 3 first.');
end

s = tf('s');
I2 = eye(size(G,1));

w = logspace(-2,3,400);


K_step3 = K;
W1_step3 = W1;
W2_step3 = W2;
W3_step3 = W3;

L_step3 = G*K_step3;

S_step3 = feedback(eye(size(G,1)),L_step3);

T_step3 = feedback(L_step3,eye(size(G,1)));

L_step3 = minreal(L_step3);
S_step3 = minreal(S_step3);
T_step3 = minreal(T_step3);

KS_step3 = minreal(K_step3*S_step3);

W1S_step3  = minreal(W1_step3*S_step3);
W2KS_step3 = minreal(W2_step3*KS_step3);
W3T_step3  = minreal(W3_step3*T_step3);

Obj_step3 = [W1S_step3;
             W2KS_step3;
             W3T_step3];

[gKS_step3,wKS_step3] = norm(KS_step3,inf);
[gObj_step3,wObj_step3] = norm(Obj_step3,inf);

fprintf('||KS||_inf                 = %.6e at %.6f rad/s\n',gKS_step3,wKS_step3);
fprintf('20log10(||KS||_inf)        = %.4f dB\n',20*log10(gKS_step3));
fprintf('||[W1S;W2KS;W3T]||_inf     = %.6e at %.6f rad/s\n',gObj_step3,wObj_step3);


figure;
sigma(KS_step3,w);
grid on;


format_sigma_plot();

% save_sigma_fig_pdf('2.4.1');


omegaB = 1;
M = 2;

alpha_list = 0.05:0.005:1.50;
objective_margin = 0.98;


rho_old = W2_step3(1,1);

if ~isnumeric(rho_old)
    rho_old = evalfr(rho_old,0);
end
rho_old = real(double(rho_old));

rho_candidates = [3*rho_old 1e-2 3e-2 1e-1 3e-1 1];

fprintf('Original rho = %.6e\n',rho_old);

D_candidates = cell(length(rho_candidates),1);
summary = [];

for k = 1:length(rho_candidates)

    rho_try = rho_candidates(k);

    fprintf('\nTrying rho = %.6e\n',rho_try);

    try
        Dtmp = local_design_with_rho(G,W3_step3,rho_try,alpha_list,omegaB,M,objective_margin);

        KS_dB = 20*log10(Dtmp.gKS);

        fprintf('rho = %.6e, alpha = %.6f, ||Obj|| = %.6f, ||KS|| = %.4f dB\n', ...
                rho_try,Dtmp.alpha,Dtmp.gObj,KS_dB);

        D_candidates{k} = Dtmp;

        summary = [summary;
                   rho_try Dtmp.alpha Dtmp.gObj Dtmp.gKS KS_dB Dtmp.gopt];

    catch ME

        fprintf('rho = %.6e failed: %s\n',rho_try,ME.message);

        summary = [summary;
                   rho_try NaN NaN NaN NaN NaN];

    end

end


valid_idx = find(~isnan(summary(:,4)) & summary(:,3) <= 1.0);

if isempty(valid_idx)

    warning('No redesign candidate satisfies ||Obj|| <= 1.');

    available_idx = find(~isnan(summary(:,4)));

    if isempty(available_idx)
        error('All redesign attempts failed.');
    end

    [~,local_idx] = min(summary(available_idx,4));
    chosen_idx = available_idx(local_idx);

else

    [~,local_idx] = min(summary(valid_idx,4));
    chosen_idx = valid_idx(local_idx);

end

D4 = D_candidates{chosen_idx};

K_step4  = D4.K;
W1_step4 = D4.W1;
W2_step4 = D4.W2;
W3_step4 = D4.W3;

S_step4  = D4.S;
T_step4  = D4.T;
KS_step4 = D4.KS;

fprintf('Selected rho                 = %.6e\n',D4.rho);
fprintf('Selected alpha               = %.6f\n',D4.alpha);
fprintf('Achieved gamma from hinfsyn  = %.6f\n',D4.gopt);
fprintf('||Obj||_inf                  = %.6e\n',D4.gObj);
fprintf('||KS||_inf                   = %.6e\n',D4.gKS);
fprintf('20log10(||KS||_inf)          = %.4f dB\n',20*log10(D4.gKS));

fprintf('\nReduction in ||KS||:\n');
fprintf('Original ||KS|| = %.6e = %.4f dB\n',gKS_step3,20*log10(gKS_step3));
fprintf('New      ||KS|| = %.6e = %.4f dB\n',D4.gKS,20*log10(D4.gKS));
fprintf('Reduction        = %.4f dB\n',20*log10(gKS_step3)-20*log10(D4.gKS));


figure;
sigma(KS_step3,KS_step4,w);
grid on;

format_sigma_plot();

% save_sigma_fig_pdf('2.4.2');


figure;
sigma(inv(W1_step4),inv(W3_step4),S_step4,T_step4,w);
grid on;


format_sigma_plot();

% save_sigma_fig_pdf('2.4.3');


function D = local_design_with_rho(G,W3,rho,alpha_list,omegaB,M,objective_margin)

    s = tf('s');
    I2 = eye(size(G,1));

    W2 = rho*I2;

    scan_results = [];

    for alpha = alpha_list

        omegaH_S = (M/alpha)*omegaB;

        w1 = (1/alpha)*(1+s/omegaH_S)/(1+s/omegaB);
        W1 = w1*I2;

        P = augw(G,W1,W2,W3);

        try
            [Ktmp,CLtmp,gopt_tmp] = local_hinfsyn(P,2,2);
            Ktmp = minreal(Ktmp);

            Ltmp = G*Ktmp;

            Stmp = feedback(eye(size(G,1)),Ltmp);
            Ttmp = feedback(Ltmp,eye(size(G,1)));

            Ltmp = minreal(Ltmp);
            Stmp = minreal(Stmp);
            Ttmp = minreal(Ttmp);

            KStmp = minreal(Ktmp*Stmp);

            W1Stmp  = minreal(W1*Stmp);
            W2KStmp = minreal(W2*KStmp);
            W3Ttmp  = minreal(W3*Ttmp);

            Objtmp = [W1Stmp;
                      W2KStmp;
                      W3Ttmp];

            gObj_tmp = norm(Objtmp,inf);

            stable_tmp = isstable(Objtmp) && isstable(CLtmp);

            scan_results = [scan_results;
                            alpha gopt_tmp gObj_tmp stable_tmp];

        catch

            scan_results = [scan_results;
                            alpha NaN NaN 0];

        end

    end

    valid_idx = find(scan_results(:,4) == 1 & ...
                     ~isnan(scan_results(:,3)) & ...
                     scan_results(:,3) <= objective_margin);

    if isempty(valid_idx)

        valid_obj_idx = find(~isnan(scan_results(:,3)));

        if isempty(valid_obj_idx)
            error('All hinfsyn trials failed for this rho.');
        end

        [~,local_idx] = min(scan_results(valid_obj_idx,3));
        best_idx = valid_obj_idx(local_idx);

    else

        best_idx = valid_idx(1);

    end

    alpha_best = scan_results(best_idx,1);

    omegaH_S = (M/alpha_best)*omegaB;

    w1 = (1/alpha_best)*(1+s/omegaH_S)/(1+s/omegaB);
    W1 = w1*I2;

    P = augw(G,W1,W2,W3);

    [K,CL,gopt] = local_hinfsyn(P,2,2);
    K = minreal(K);

    L = G*K;

    S = feedback(eye(size(G,1)),L);
    T = feedback(L,eye(size(G,1)));

    L = minreal(L);
    S = minreal(S);
    T = minreal(T);

    KS = minreal(K*S);

    W1S  = minreal(W1*S);
    W2KS = minreal(W2*KS);
    W3T  = minreal(W3*T);

    Obj = [W1S;
           W2KS;
           W3T];

    [gObj,wObj] = norm(Obj,inf);
    [gKS,wKS] = norm(KS,inf);

    D.rho = rho;
    D.alpha = alpha_best;
    D.W1 = W1;
    D.W2 = W2;
    D.W3 = W3;
    D.P = P;
    D.K = K;
    D.CL = CL;
    D.gopt = gopt;
    D.L = L;
    D.S = S;
    D.T = T;
    D.KS = KS;
    D.W1S = W1S;
    D.W2KS = W2KS;
    D.W3T = W3T;
    D.Obj = Obj;
    D.gObj = gObj;
    D.wObj = wObj;
    D.gKS = gKS;
    D.wKS = wKS;
    D.scan_results = scan_results;

end

function [K,CL,gamma] = local_hinfsyn(P,nmeas,ncont)

    try
        opts = hinfsynOptions('Display','off');
        [K,CL,gamma] = hinfsyn(P,nmeas,ncont,opts);
    catch
        [K,CL,gamma] = hinfsyn(P,nmeas,ncont);
    end

end

function format_sigma_plot()

    try
        h = gcr;
        opt = getoptions(h);
        opt.Title.FontSize = 15;
        opt.XLabel.FontSize = 15;
        opt.YLabel.FontSize = 15;
        opt.TickLabel.FontSize = 15;
        setoptions(h,opt);
    catch
    end

end

function save_sigma_fig_pdf(name)

    savefig([name '.fig']);

    filename = [name '.pdf'];

    set(gcf,'Units','inches');
    figPos = get(gcf,'Position');

    set(gcf,'PaperPositionMode','auto');
    set(gcf,'PaperUnits','inches');
    set(gcf,'PaperSize',[figPos(3),figPos(4)]);

    print(gcf,filename,'-dpdf','-painters');

end








%% 


if exist('KS_step3','var') ~= 1 || exist('KS_step4','var') ~= 1

    if exist('Aircraft_step4_implementability_and_remedy.mat','file') == 2

        fprintf('Loading Step 4 results from Aircraft_step4_implementability_and_remedy.mat\n');
        load('Aircraft_step4_implementability_and_remedy.mat');

    else

        error('KS_step3 and KS_step4 do not exist. Run Step 4 first.');

    end

end


w = logspace(-2,3,400);


[gKS_step3,wKS_step3] = norm(KS_step3,inf);
[gKS_step4,wKS_step4] = norm(KS_step4,inf);

delta_step3 = 1/gKS_step3;
delta_step4 = 1/gKS_step4;

improvement_factor = delta_step4/delta_step3;


fprintf('\nStep 3 design:\n');
fprintf('||KS||_inf = %.6e\n',gKS_step3);
fprintf('20log10(||KS||_inf) = %.4f dB\n',20*log10(gKS_step3));
fprintf('Worst-case frequency = %.6f rad/s\n',wKS_step3);
fprintf('Approx. allowable additive perturbation = 1/||KS|| = %.6e\n',delta_step3);
fprintf('In dB = %.4f dB\n',20*log10(delta_step3));

fprintf('\nStep 4 redesigned controller:\n');
fprintf('||KS||_inf = %.6e\n',gKS_step4);
fprintf('20log10(||KS||_inf) = %.4f dB\n',20*log10(gKS_step4));
fprintf('Worst-case frequency = %.6f rad/s\n',wKS_step4);
fprintf('Approx. allowable additive perturbation = 1/||KS|| = %.6e\n',delta_step4);
fprintf('In dB = %.4f dB\n',20*log10(delta_step4));

fprintf('\nImprovement factor in perturbation size:\n');
fprintf('delta_step4 / delta_step3 = %.6f\n',improvement_factor);
fprintf('Improvement in dB = %.4f dB\n',20*log10(improvement_factor));


KS3_db = max_sv_db(KS_step3,w);
KS4_db = max_sv_db(KS_step4,w);

Delta3_bound_db = -KS3_db;
Delta4_bound_db = -KS4_db;

figure;
semilogx(w,Delta3_bound_db,'LineWidth',1.2);
hold on;
semilogx(w,Delta4_bound_db,'LineWidth',1.2);

grid on;
set(gca,'FontSize',15);

xlabel('Frequency (rad/s)');
ylabel('Size of the perturbations (dB)');

legend('$1/\bar{\sigma}[K(I+GK)^{-1}]$ of step (3)', ...
       '$1/\bar{\sigma}[K(I+GK)^{-1}]$ of step (4)', ...
       'Location','best');

hold off;

% savefig('2.5.1.fig');
% 
% filename = '2.5.1.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');


if exist('S_step3','var') == 1 && exist('S_step4','var') == 1

    [gS_step3,wS_step3] = norm(S_step3,inf);
    [gS_step4,wS_step4] = norm(S_step4,inf);

    fprintf('Step 3 ||S||_inf = %.6e at %.6f rad/s\n',gS_step3,wS_step3);
    fprintf('Step 4 ||S||_inf = %.6e at %.6f rad/s\n',gS_step4,wS_step4);


end


function sv_db = max_sv_db(sys,w)

    [sv,~] = sigma(sys,w);
    sv = squeeze(sv);

    if isvector(sv)
        sv_max = sv(:).';
    else
        sv_max = sv(1,:);
    end

    sv_db = 20*log10(sv_max);

end



%% 

if exist('T_step3','var') ~= 1 || exist('T_step4','var') ~= 1

    if exist('Aircraft_step4_implementability_and_remedy.mat','file') == 2

        fprintf('Loading Step 4 results from Aircraft_step4_implementability_and_remedy.mat\n');
        load('Aircraft_step4_implementability_and_remedy.mat');

    else

        error('T_step3 and T_step4 do not exist. Run Step 4 first.');

    end

end

if exist('T_step3','var') ~= 1
    if exist('G','var') == 1 && exist('K_step3','var') == 1
        L_step3 = G*K_step3;
        T_step3 = feedback(L_step3,eye(size(G,1)));
        T_step3 = minreal(T_step3);
    else
        error('Cannot reconstruct T_step3. Need G and K_step3.');
    end
end

if exist('T_step4','var') ~= 1
    if exist('G','var') == 1 && exist('K_step4','var') == 1
        L_step4 = G*K_step4;
        T_step4 = feedback(L_step4,eye(size(G,1)));
        T_step4 = minreal(T_step4);
    else
        error('Cannot reconstruct T_step4. Need G and K_step4.');
    end
end

fprintf('\nClosed-loop transfer matrices ready.\n');
fprintf('T_step3 has %d outputs and %d inputs.\n',size(T_step3,1),size(T_step3,2));
fprintf('T_step4 has %d outputs and %d inputs.\n',size(T_step4,1),size(T_step4,2));



tEnd = 30;
dt = 0.01;
t = (0:dt:tEnd)';

t_on = 2;
t_off = 12;

pulse = double(t >= t_on & t <= t_off);


r_case1 = [pulse zeros(size(t))];

y3_case1 = lsim(T_step3,r_case1,t);
y4_case1 = lsim(T_step4,r_case1,t);

e3_case1 = r_case1 - y3_case1;
e4_case1 = r_case1 - y4_case1;


figure;

plot(t,y3_case1(:,1),'LineWidth',1.2);
hold on;
plot(t,y4_case1(:,1),'LineWidth',1.2);
plot(t,r_case1(:,1),'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output $y_1(t)$');

ylim([-1.5 1.5]);

legend('Design of step (3)', ...
       'Design of step (4)', ...
       'Reference', ...
       'Location','best');


hold off;

% savefig('2.6.1.fig');
%
% filename = '2.6.1.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');


figure;
plot(t,y3_case1(:,2),'LineWidth',1.2);
hold on;
plot(t,y4_case1(:,2),'LineWidth',1.2);
yline(0,'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output $y_2(t)$');

ylim([-1.5 1.5]);

legend('Design of step (3)', ...
       'Design of step (4)', ...
       'Reference', ...
       'Location','best');


hold off;

% savefig('2.6.2.fig');
% 
% filename = '2.6.2.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');



r_case2 = [zeros(size(t)) pulse];

y3_case2 = lsim(T_step3,r_case2,t);
y4_case2 = lsim(T_step4,r_case2,t);

e3_case2 = r_case2 - y3_case2;
e4_case2 = r_case2 - y4_case2;


figure;
plot(t,y3_case2(:,2),'LineWidth',1.2);
hold on;

plot(t,y4_case2(:,2),'LineWidth',1.2);
plot(t,r_case2(:,2),'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output $y_2(t)$');

ylim([-1.5 1.5]);

legend('Design of step (3)', ...
       'Design of step (4)', ...
       'Reference', ...
       'Location','best');


hold off;

% savefig('2.6.3.fig');
% 
% filename = '2.6.3.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');


figure;
plot(t,y3_case2(:,1),'LineWidth',1.2);
hold on;
plot(t,y4_case2(:,1),'LineWidth',1.2);
yline(0,'k--','LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('Output $y_1(t)$');

ylim([-1.5 1.5]);

legend('Design of step (3)', ...
       'Design of step (4)', ...
       'Reference', ...
       'Location','best');


hold off;

% savefig('2.6.4.fig');
% 
% filename = '2.6.4.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');


errnorm3_case1 = sqrt(sum(e3_case1.^2,2));
errnorm4_case1 = sqrt(sum(e4_case1.^2,2));

errnorm3_case2 = sqrt(sum(e3_case2.^2,2));
errnorm4_case2 = sqrt(sum(e4_case2.^2,2));

ISE3_case1 = trapz(t,errnorm3_case1.^2);
ISE4_case1 = trapz(t,errnorm4_case1.^2);

ISE3_case2 = trapz(t,errnorm3_case2.^2);
ISE4_case2 = trapz(t,errnorm4_case2.^2);

maxErr3_case1 = max(errnorm3_case1);
maxErr4_case1 = max(errnorm4_case1);

maxErr3_case2 = max(errnorm3_case2);
maxErr4_case2 = max(errnorm4_case2);


fprintf('Step 3: max ||e||_2 = %.6e, ISE = %.6e\n',maxErr3_case1,ISE3_case1);
fprintf('Step 4: max ||e||_2 = %.6e, ISE = %.6e\n',maxErr4_case1,ISE4_case1);

fprintf('Step 3: max ||e||_2 = %.6e, ISE = %.6e\n',maxErr3_case2,ISE3_case2);
fprintf('Step 4: max ||e||_2 = %.6e, ISE = %.6e\n',maxErr4_case2,ISE4_case2);


figure;
plot(t,errnorm3_case1,'LineWidth',1.2);
hold on;
plot(t,errnorm4_case1,'LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('$\|e(t)\|_2$');

ylim([-1.5 1.5]);

legend('Design of step (3)', ...
       'Design of step (4)', ...
       'Location','best');


hold off;

% savefig('2.6.5.fig');
% 
% filename = '2.6.5.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');

figure;
plot(t,errnorm3_case2,'LineWidth',1.2);
hold on;
plot(t,errnorm4_case2,'LineWidth',1.2);

grid on;
set(gca,'FontSize',30);

xlabel('$t$ (sec)');
ylabel('$\|e(t)\|_2$');

ylim([-1.5 1.5]);

legend('Design of step (3)', ...
       'Design of step (4)', ...
       'Location','best');


hold off;

% savefig('2.6.6.fig');
% 
% filename = '2.6.6.pdf';
% set(gcf,'Units','inches');
% figPos = get(gcf,'Position');
% set(gcf,'PaperPositionMode','auto');
% set(gcf,'PaperUnits','inches');
% set(gcf,'PaperSize',[figPos(3),figPos(4)]);
% print(gcf,filename,'-dpdf','-painters');




