clc; clear all; close all;
% Exempel för applikation C (Helikopter) och födelsedatum 2001-05-17:
problem = controlLab3('create', 'C', [2004 7 28]);

% Skriv ut alla parametrar och specifikationer med enheter i kommandofönstret:
controlLab3('show', problem);

K_u = problem.parameters.Ku;
m = problem.parameters.m;
b = problem.parameters.b;
tau = problem.parameters.tau_T;
K_v = problem.parameters.Kv;

%1.1

s = tf('s');

namnare = (m*s^2+b*s)*(tau*s + 1)+K_v * s;
G = K_u / namnare;
Gd = -(tau * s + 1) / namnare;

studentModel.G = G;
studentModel.Gd = Gd;
[ok, report] = controlLab3('checkModel', problem, studentModel)

%1.2
%gjort

%1.3
umax = problem.specifications.maxControl;
d0 = problem.specifications.stepDisturbance;
trmax = problem.specifications.riseTime;
s = tf('s');
tEnd = 5*trmax; % final time, 5 times the rise-time spec
% figure, step(G*umax, s*G*umax, tEnd) % output and rate, step of size umax in u
% figure, step(Gd*d0, s*Gd*d0, tEnd) % output and rate, step of size d0 in d

pole(G)
% 