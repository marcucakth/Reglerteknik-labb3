clc; clear all; close all;
% Exempel för applikation C (Helikopter) och födelsedatum 2004-07-28:
problem = controlLab3('create', 'C', [2004 7 28]);

% Skriv ut alla parametrar och specifikationer med enheter i kommandofönstret:
controlLab3('show', problem);

K_u = problem.parameters.Ku;
m = problem.parameters.m;
b = problem.parameters.b;
tau = problem.parameters.tau_T;
K_v = problem.parameters.Kv;

% 1.1

s = tf('s');

namnare = (m*s^2+b*s)*(tau*s + 1)+K_v * s;
G = K_u / namnare;
Gd = -(tau * s + 1) / namnare;

studentModel.G = G;
studentModel.Gd = Gd;
% 1.2
[ok, report] = controlLab3('checkModel', problem, studentModel);
disp('1.2: Check of model: '+report.message)

% 1.3
umax = problem.specifications.maxControl;
d0 = problem.specifications.stepDisturbance;
trmax = problem.specifications.riseTime;
s = tf('s');
tEnd = 5*trmax; % final time, 5 times the rise-time spec
figure('Name', '1.3: Response with u=u_{max}', 'NumberTitle', 'off'), step(G*umax, s*G*umax, tEnd);title('Response with u=u_{max}'); legend("höjd h(t)", "vertikal hastighet v(t)") % output and rate, step of size umax in u
figure('Name', '1.3: Response with Fd = d0', 'NumberTitle', 'off'), step(Gd*d0, s*Gd*d0, tEnd); title('Response with Fd = d0');legend("höjd h(t)", "vertikal hastighet v(t)") % % output and rate, step of size d0 in d

disp(pole(G))

%% 2.1

% Definiera din modell-struct från Steg 1
model = struct('G', G, 'Gd', Gd);

% Testa några olika värden på P-förstärkningen K samtidigt
designs = {struct('name', 'P (K=0.5)', 'F', 0.5), ...
    struct('name', 'P (K=1.0)', 'F', 1.0), ...
    struct('name', 'P (K=2.0)', 'F', 2.0)};

% Plotta stegsvar för referens (r_0) och störning (d_0)
controlLab3('plot', problem, model, designs)
set(gcf, 'Name', '2.1: P-control comparison', 'NumberTitle', 'off');

%% 2.2 Kontroll av system
r0 = problem.specifications.reference;
K_test = umax / r0; % Givet i lydelsen
Fr_test = tf(1, [trmax 1]);

Gry = minreal((Fr_test * K_test * G) / (1 + K_test * G));
Gru = minreal((Fr_test * K_test) / (1 + K_test * G));
Gdy = minreal(Gd / (1 + K_test * G));
Gdu = minreal((-K_test * Gd) / (1 + K_test * G));

model = struct('G', G, 'Gd', Gd);
design1 = struct('name', 'Check', 'F', K_test, 'Fr', Fr_test);
design2 = struct('name', 'Check, my closed loops', 'Gry', Gry, 'Gru', Gru, 'Gdy', Gdy, 'Gdu', Gdu);
controlLab3('plot', problem, model, {design1, design2})
set(gcf, 'Name', '2.2: Closed-loop verification', 'NumberTitle', 'off');


%% 2.3
Fr_test = 1;
K_test = 0.519; % Ändra tills kriterierna är uppfyllda. 0.519
Gry = minreal((Fr_test * K_test * G) / (1 + K_test * G));
info = stepinfo(Gry); % Testa bara ett steg tills uppfyllt.
fprintf('\n2.3: K = %.3f -> RiseTime = %.3f s, Overshoot = %.2f %%, SettlingTime = %.3f s\n', ...
    K_test, info.RiseTime, info.Overshoot, info.SettlingTime);

%% 2.4  Analys av P kontroll
K = 0.519;
L_p = minreal(G * K);
Gry_p = minreal((K * G) / (1 + K * G));
Gru_p = minreal(K / (1 + K * G));
Gdy_p = minreal(Gd / (1 + K * G));
Gdu_p = minreal((-K * Gd) / (1 + K * G));

% Q3: Crossover frequency, phase margin, gain margin
figure('Name', '2.4 Q3: Margin (P)', 'NumberTitle', 'off'), margin(L_p); grid on;
[Gm, Pm, Wcg, Wcp] = margin(L_p);
fprintf('\nQ3: wc = %.3f rad/s, Pm = %.2f deg, Am = %.2f (instability at K = %.2f)\n', ...
    Wcp, Pm, Gm, K * Gm);

% Q4: Closed-loop bandwidth
fprintf('\nQ4: From bodediagram bandwidth wB = %.3f rad/s\n', 0.524);

% Q5 & Q6: Plot time responses and check max control & disturbance error
designP = struct('name', 'P (K=0.52)', 'F', K);
controlLab3('plot', problem, model, {designP});
set(gcf, 'Name', '2.4 Q5-Q6: P-control', 'NumberTitle', 'off');

[u_ref, ~] = step(Gru_p * r0, 20);
[y_dist, ~] = step(Gdy_p * d0, 20);
fprintf('\nQ5: Max |u| on ref step = %.3f deg (limit umax = %.2f deg)\n', max(abs(u_ref)), umax);
fprintf('\nQ6: Max disturbance deviation = %.3f m (limit ed_max = %.2f m), stationary error = %.3f m\n', ...
    max(abs(y_dist)), problem.specifications.maxPeakError, abs(y_dist(end)));

%% 3.1 Lead delen - Repeat until criteria is met
wc = Wcp * 1.5; % Adjust the factor to tune the lead part
G_wc = freqresp(G, wc); % Gives the amplitude and the phase at a given frequency
pmax = 63.8 - (180 + rad2deg(angle(G_wc))); % desired phase taken from 5% overshoot from step 2
beta = (1 - sin(deg2rad(pmax))) / (1 + sin(deg2rad(pmax)));
tau_d = 1 / (wc * sqrt(beta));
K = sqrt(beta) / abs(G_wc); 

F_lead = K * tf([tau_d 1], [beta*tau_d 1]);
Gry = minreal((F_lead * G) / (1 + F_lead * G));
Gru = minreal(F_lead / (1 + F_lead * G));

info = stepinfo(Gry);
[u_step, ~] = step(Gru * r0, 20);
fprintf('\n3.1: Lead controller wc=%.2f: RiseTime = %.3f s, Overshoot = %.2f %%, SettlingTime = %.3f s, Max |u| = %.3f deg\n', ...
    wc,info.RiseTime, info.Overshoot, info.SettlingTime, max(abs(u_step)));

%% 3.2 Lag delen
wc = Wcp * 1.8; % Again, tune the system to meet criteria
G_wc = freqresp(G, wc);
pmax = 63.8+5.7 - (180 + rad2deg(angle(G_wc))); % adjust p desired, add 5.7 for loss of phase from the integrator part
beta = (1 - sin(deg2rad(pmax))) / (1 + sin(deg2rad(pmax)));
tau_d = 1 / (wc * sqrt(beta));
K = sqrt(beta) / abs(G_wc);
tau_i = 10/wc;
gamma = 0;

Fs = K * tf([tau_d 1], [beta*tau_d 1])*tf([tau_i 1],[tau_i gamma]);
Gry = minreal((Fs * G) / (1 + Fs * G));
Gru = minreal(Fs / (1 + Fs * G));

info = stepinfo(Gry);
[u_step, ~] = step(Gru * r0, 20);
fprintf('\n3.2: Lead-lag controller wc=%.2f: RiseTime = %.3f s, Overshoot = %.2f %%, SettlingTime = %.3f s, Max |u| = %.3f deg\n', ...
    wc,info.RiseTime, info.Overshoot, info.SettlingTime, max(abs(u_step)));

%% 3.3 Snabbare Lag del
wc = Wcp * 1.75; % Again, tune the system
A = [10, 5, 3, 2]; % Different sizes of tau_i to try.
gamma = 0;
G_wc = freqresp(G, wc);

fprintf('\n----------3.3 Faster Lag part----------\n\n')
for i = 1:length(A)
tau_i = A(i)/wc;
lag_phase_loss = rad2deg(atan(1/ (wc* tau_i)));
pmax = 63.8+lag_phase_loss - (180 + rad2deg(angle(G_wc))); % adjust p desired
beta = (1 - sin(deg2rad(pmax))) / (1 + sin(deg2rad(pmax)));
tau_d = 1 / (wc * sqrt(beta));
K = sqrt(beta) / abs(G_wc);

Fs = K * tf([tau_d 1], [beta*tau_d 1])*tf([tau_i 1],[tau_i gamma]);
Gry = minreal((Fs * G) / (1 + Fs * G));
Gru = minreal(Fs / (1 + Fs * G));

info = stepinfo(Gry);
[u_step, ~] = step(Gru * r0, 20);
fprintf('Lead-lag controller tau_i*wc=%1.f wc=%.2f: RiseTime = %.3f s, Overshoot = %.2f %%, SettlingTime = %.3f s, Max |u| = %.3f deg\n', ...
    tau_i*wc, wc,info.RiseTime, info.Overshoot, info.SettlingTime, max(abs(u_step)));
end

designFs = struct('name', 'Lead-lag', 'F', Fs);
controlLab3('plot', problem, model, {designFs});
set(gcf, 'Name', '3.3: Lead-lag', 'NumberTitle', 'off');

%% 4.2 Tune system to meet disturbance criteria

wc = 2.55; % gör systemet snabbare
A = [5, 4, 3, 2,1.5];
gamma = 0;
fprintf('\n----------4.2 Tune for disturbance----------\nwc = %.3f\n',wc);
for i = 1:length(A)

    tau_i = A(i)/wc;
    lag_phase_loss = rad2deg(atan(1/ (wc* tau_i)));
    G_wc = freqresp(G, wc);
    pmax = 63.8+lag_phase_loss - (180 + rad2deg(angle(G_wc))); % adjust p desired
    beta = (1 - sin(deg2rad(pmax))) / (1 + sin(deg2rad(pmax)));
    tau_d = 1 / (wc * sqrt(beta));
    Flag = tf([tau_i 1], [tau_i gamma]);
    K = sqrt(beta) / (abs(G_wc) * abs(freqresp(Flag, wc)));
    Fs = K * tf([tau_d 1], [beta*tau_d 1]) * Flag;

    Gdy = minreal(Gd / (1 + Fs * G));
    Gdu = minreal((-Fs * Gd) / (1 + Fs * G));
    [y_dist, t_dist] = step(Gdy * d0, 20);
    [u_dist, ~] = step(Gdu * d0, 20);


    idx_unsettled = find(abs(y_dist) > 0.02 * r0, 1, 'last');
    if isempty(idx_unsettled) % checks the time until its settled, 2% or 5%
        ts_dist = 0;
    else
        ts_dist = t_dist(idx_unsettled);
    end

    fprintf('A=%.1f (tau_i=%.2fs) | Dist: max|y|=%.3fm, ts_d=%.2fs, max|u|=%.2fdeg\n', ...
        A(i), tau_i, max(abs(y_dist)), ts_dist, max(abs(u_dist)));

end

designFs = struct('name', 'Lead-lag', 'F', Fs);
controlLab3('plot', problem, model, {designFs});
set(gcf, 'Name', '4.2: Tune for disturbance', 'NumberTitle', 'off');


%% 4.3, Adding a prefilter

wc = 2.55;
gamma = 0;
tau_i = 1.5/wc;
lag_phase_loss = rad2deg(atan(1/ (wc* tau_i)));
G_wc = freqresp(G, wc);
pmax = 63.8+lag_phase_loss - (180 + rad2deg(angle(G_wc))); % adjust p desired
beta = (1 - sin(deg2rad(pmax))) / (1 + sin(deg2rad(pmax)));
tau_d = 1 / (wc * sqrt(beta));
Flag = tf([tau_i 1], [tau_i gamma]);
K = sqrt(beta) / (abs(G_wc) * abs(freqresp(Flag, wc)));
Fs = K * tf([tau_d 1], [beta*tau_d 1]) * Flag;

tau_f = 0.75; % Change until criteria is met. start at tau_i, look at bode diagram

Fr = tf(1,[tau_f 1])^2;
Gry = minreal((Fr * Fs * G) / (1 + Fs * G));
Gru = minreal((Fr * Fs) / (1 + Fs * G));

Gdy = minreal(Gd / (1 + Fs * G));
Gdu = minreal((-Fs * Gd) / (1 + Fs * G));
Gry_no_Fr = minreal((Fs * G) / (1 + Fs * G));
figure('Name', '4.3: Bode Gry_no_Fr', 'NumberTitle', 'off');
bode(Gry_no_Fr); grid on;


designFr = struct('name', 'With prefilter', 'F', Fs, 'Fr', Fr);
controlLab3('plot', problem, model, {designFr})
set(gcf, 'Name', '4.3: With prefilter', 'NumberTitle', 'off');

% Reference step metrics 
info_r = stepinfo(Gry, 'SettlingTimeThreshold', 0.02);
[u_r, ~] = step(Gru * r0, 20);

% Disturbance step metrics (using 2% of r0 settling band)
[y_d, t_d] = step(Gdy * d0, 20);
[u_d, ~] = step(Gdu * d0, 20);
ts_d = t_d(find(abs(y_d) > 0.02 * r0, 1, 'last'));

fprintf('\n---------- Step 4.3 Results (tau_f = %.2f s) ----------\n', tau_f);
fprintf('Ref : tr = %.2f s (<=2.5), Mp = %.2f%% (<=5), ts = %.2f s (<=9), max|u| = %.2f deg (<=2.2)\n', ...
    info_r.RiseTime, info_r.Overshoot, info_r.SettlingTime, max(abs(u_r)));
fprintf('Dist: max|y| = %.3f m (<=0.12), ts_d = %.2f s (<=7), max|u| = %.2f deg (<=2.2)\n', ...
    max(abs(y_d)), ts_d, max(abs(u_d)));
% designFs = struct('name', 'Lead-lag', 'F', Fs);
% controlLab3('plot', problem, model, {designFs});


%% 5 State space model


A = [-1 / tau,    -K_v / tau,   0;
    1/m,            -b/m,           0;
    0,              1,              0];

B = [K_u / tau; 0; 0];

Bd = [0; -1/ m; 0];

C= [0,0,1];


studentModel.A = A; studentModel.B = B;
studentModel.Bd = Bd; studentModel.C = C;
[ok, report] = controlLab3('checkModel', problem, studentModel);

%% 5.2 State feedback by pole placement
rank(ctrb(A, B)); % Måste bli 3

% Välj 3 slutna poler och beräkna L (justera dessa tills plotten blir godkänd!)

poles = [-1.5 + 2i, -1.5 - 2i, -0.85];
L = place(A, B, poles);
l0 = 1 / (-C * ((A - B*L) \ B));
sys_ry = ss(A - B*L, B*l0, C, 0);
sys_ru = ss(A - B*L, B*l0, -L, l0);
info   = stepinfo(sys_ry);
[u_ref, ~] = step(sys_ru * problem.specifications.reference, 15);

fprintf('5.2: RiseTime = %.2f s (max %.2f), Overshoot = %.2f %% (max %.1f), Settling = %.2f s (max %.1f), Max |u| = %.2f deg (max %.2f)\n', ...
    info.RiseTime, problem.specifications.riseTime, ...
    info.Overshoot, problem.specifications.maxOvershoot/100, ...
    info.SettlingTime, problem.specifications.settlingTime, ...
    max(abs(u_ref)), umax);

modelSS  = struct('A', A, 'B', B, 'C', C, 'Bd', Bd);
designSF = struct('name', 'State feedback', 'L', L, 'l0', l0);
% controlLab3('plot', problem, modelSS, {designSF})

%% 5.3 State feedback with integral action
% 1. Utvidgade systemmatriser (4 tillstånd: [x; x_I])
Abar  = [A, zeros(3, 1); -C, 0];
Bbar  = [B; 0];
Brbar = [zeros(3, 1); 1];
Bdbar = [Bd; 0];
Cbar  = [C, 0];

studentModel.Abar  = Abar;
studentModel.Bbar  = Bbar;
studentModel.Brbar = Brbar;
studentModel.Bdbar = Bdbar;
studentModel.Cbar  = Cbar;
[ok_int, report_int] = controlLab3('checkModel', problem, studentModel)

% 2. Kontrollera styrbarhet (ska bli 4)
rank(ctrb(Abar, Bbar))

% 3. Välj 4 poler (dina 3 från 5.2 + 1 integratorpol) och beräkna Lbar
p4        = -1.8;
poles_bar = [poles, p4];
Lbar      = place(Abar, Bbar, poles_bar);

% Plotta båda regulatorerna (Steg 5.4) för att se att alla 4 grafer klarar kraven:
designSFI = struct('name', 'State feedback + I', 'Lbar', Lbar);
controlLab3('plot', problem, modelSS, {designSF, designSFI})
%% 5.4

model = struct('A',A, 'B',B, 'C',C, 'Bd',Bd);
design1 = struct('name','State feedback', 'L',L, 'l0',l0);
design2 = struct('name','State feedback + I', 'Lbar',Lbar);
controlLab3('plot', problem, model, {design1, design2})
