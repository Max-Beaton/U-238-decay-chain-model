%% Uranium-238 bateman equation decay chain model
% Models the complete U-238 → Pb-206 decay chain using
% the Bateman equations solved via ode15s (stiff ODE solver)
%
% Features:
%   - 17 nuclides from U-238 to stable Pb-206
%   - Branching decay at Po-218 and Bi-214
%   - 4 timescale plots showing behavior from minutes to billions of years
%   - Activity calculation for each timescale isotopes
%
% Data source: NNDC Nuclear Wallet Cards
%   https://www.nndc.bnl.gov/walletcards/search.html
%
% Author: Max Beaton
% Date: May 2026
% University of Utah - Mechanical/Nuclear Engineering
clc
clear
close all
%% Define decay constants(lambda, t, Inital Amount, Branching Ratios)
%every decay constant will be in terms of years
% define half life for each nuclide
HL(1)= 4.47*10^9; %U-238
HL(2)= 24.11/365; %Th-234 24.11 days → converted to years
HL(3)= 6.67/24/365; %Pa-234 6.67 hours → converted to years
HL(4)= 2.46*10^5; %U-234
HL(5)= 7.54*10^4; %Th-230
HL(6)= 1600; %Ra-226
HL(7)= 3.82/365; %Rn-222 3.82 days → converted to years
HL(8) = 3.05/60/24/365; %Po-218 3.05 minutes → converted to years
HL(9) = 26.8/60/24/365; %Pb-214 26.8 minutes → converted to years
HL(10)= 1.5/60/60/24/365; %At-218 1.5 seconds → converted to years
HL(11) = 19.71/60/24/365; %Bi-214 19.71 minutes → converted to years
HL(12)= 163.5/1000000/60/60/24/365; %Po-214 163.5 mu seconds → converted to years
HL(13) = 1.3/60/24/365; %Tl-210 1.3 seconds → converted to years
HL(14)= 22.2; %Pb-210
HL(15)= 5.01/365; %Bi-210 5.01 days → converted to years
HL(16)= 138.4/365; %Po-210 138.4 days → converted to years
% Dont need HL(17) becuase Pb-206=STABLE
lambda=log(2)./HL; %creates the lambda vector
lambda(17)=0; % Pb-206 stable, no decay
Ni=zeros(1,17); % 0 percent intital amount for nuclide exect u238
Ni(1)=100; % starts with 100% of U-238 could change to any amount
% branching ratios
% Po-218 (N8): alpha → Pb-214, beta → At-218
N8alpha=0.99978; 
N8beta=0.00022;
% Bi-214 (N11): beta → Po-214, alpha → Tl-210
N11beta=0.99979;
N11alpha=0.00021;
%% Timescale
% Since the half lives of the nuclides vary so drasticlly
%(163.5 microseconds to 4.47e9 years) We have to change the time scales to 
%see diffrent things
% - shows days/minutes scale isotopes
tspan_short = [0 0.1]; %about 5 weeks

% Medium timescale - captures fast isotopes reaching equilibrium
tspan_medium = [0 50]; % 50 years

% Long timescale - captures U-234, Th-230, Ra-226
tspan_long = [0 1e6]; % 1 million years

% Full timescale - only useful for U-238 vs Pb-206
tspan_full = [0 4.47e10]; % 10 half lives of u-238
%% Systems of ODEs
% Define the system of ODEs for the decay chain (dy/dt = f(t,y))
% t is time and y is amount of a nuclide
odes = @(t, y)  [-lambda(1)*y(1); %inital decay of U-238
                lambda(1)*y(1)-lambda(2)*y(2); %B-decays into Th-234
                lambda(2)*y(2)-lambda(3)*y(3); %decays into Pa-234
                lambda(3)*y(3)-lambda(4)*y(4); %decays into U-234
                lambda(4)*y(4)-lambda(5)*y(5); %decays into Th-230
                lambda(5)*y(5)-lambda(6)*y(6); %decays into Ra-226
                lambda(6)*y(6)-lambda(7)*y(7); %decays into Rn-222
                lambda(7)*y(7)-lambda(8)*y(8); %decays into Po-218
                N8alpha*lambda(8)*y(8)-lambda(9)*y(9);%some decays into Pb-214
                N8beta*lambda(8)*y(8)-lambda(10)*y(10);%some decays into At-218
                %y(9) and y(10) both decay intoBi-214 
                lambda(9)*y(9)+lambda(10)*y(10)-lambda(11)*y(11);
                N11beta*lambda(11)*y(11)-lambda(12)*y(12);%some decays into Po-214
                N11alpha*lambda(11)*y(11)-lambda(13)*y(13);%some decays into Tl-210
                %y(12) and y(13) both decay into Pb-210
                lambda(12)*y(12)+lambda(13)*y(13)-lambda(14)*y(14);
                lambda(14)*y(14)-lambda(15)*y(15); %decays into Bi-210
                lambda(15)*y(15)-lambda(16)*y(16); %decays into Po-210
                lambda(16)*y(16)]; %accumulates into STABLE pb-206
%% solves the system of ODEs
%solves the system with ODE45, usestspan as the time interval, 
% and Ni vector as the intial conditions
%started with ODE 45 but took to long so swtiched to ode 15s becuase it 
%is a stiff system
% will solve the ODEs 4 times, one for each timescale
[t, Y] = ode15s(odes, tspan_short, Ni); 

%% Plot the results for each nuclide over time
%Creates 8 plots to show diffrent things
% Has 2 plots per timescale: the fraction of the intial amount and the 
% activity over time

% Plot 1: tspan=0 to 0.1
% Po-218, Pb-214, At-218, Bi-214, Po-214, Tl-210
% These are the ones with half-lives in minutes/seconds
[t1, Y1] = ode15s(odes, tspan_short, Ni); %ODE
% Decay chain plot
figure
plot(t1, Y1(:,8), t1, Y1(:,9), t1, Y1(:,10), t1, Y1(:,11), t1, Y1(:,12), t1, Y1(:,13))
xlabel('Time (years)')
ylabel('Fraction of Initial U-238 (%)')
title('U-238 Decay Chain - Short-lived Isotopes (Population)')
legend('Po-218', 'Pb-214', 'At-218', 'Bi-214', 'Po-214', 'Tl-210')
grid on
% Activity plot
A1 = lambda .* Y1;
figure
plot(t1, A1(:,8), t1, A1(:,9), t1, A1(:,10), t1, A1(:,11), t1, A1(:,12), t1, A1(:,13))
xlabel('Time (years)')
ylabel('Activity (decays/year per 100 atoms U-238)')
title('U-238 Decay Chain - Short-lived Isotopes (Activity)')
legend('Po-218', 'Pb-214', 'At-218', 'Bi-214', 'Po-214', 'Tl-210')
grid on


% Plot2 : tspan= 0 to 50
% Th-234, Pa-234, Rn-222, Pb-210, Bi-210, Po-210
% Half-lives in days to years - secular equilibrium 
[t2, Y2] = ode15s(odes, tspan_medium, Ni);
figure
plot(t2, Y2(:,2), t2, Y2(:,3), t2, Y2(:,7), t2, Y2(:,14), t2, Y2(:,15), t2, Y2(:,16))
xlabel('Time (years)')
ylabel('Fraction of Initial U-238 (%)')
title('U-238 Decay Chain - Medium-lived Isotopes (Population)')
legend('Th-234', 'Pa-234', 'Rn-222', 'Pb-210', 'Bi-210', 'Po-210')
grid on
% activity plot
A2 = lambda .* Y2;
figure
plot(t2, A2(:,2), t2, A2(:,3), t2, A2(:,7), t2, A2(:,14), t2, A2(:,15), t2, A2(:,16))
xlabel('Time (years)')
ylabel('Activity (decays/year per 100 atoms U-238)')
title('U-238 Decay Chain - Medium-lived Isotopes (Activity)')
legend('Th-234', 'Pa-234', 'Rn-222', 'Pb-210', 'Bi-210', 'Po-210')
grid on



% Plot 3: tspan= 0 to 1e6
% U-234, Th-230, Ra-226 only
% The medium-lived isotopes that need geological timescales
[t3, Y3] = ode15s(odes, tspan_long, Ni);
figure
plot(t3, Y3(:,4), t3, Y3(:,5), t3, Y3(:,6))
xlabel('Time (years)')
ylabel('Fraction of Initial U-238 (%)')
title('U-238 Decay Chain - Long-lived Isotopes (Population)')
legend('U-234', 'Th-230', 'Ra-226')
grid on
% activity plot
A3 = lambda .* Y3;
figure
plot(t3, A3(:,4), t3, A3(:,5), t3, A3(:,6))
xlabel('Time (years)')
ylabel('Activity (decays/year per 100 atoms U-238)')
title('U-238 Decay Chain - Long-lived Isotopes (Activity)')
legend('U-234', 'Th-230', 'Ra-226')
grid on


% Plot 4: tspan= 0 to 4.47e10
% U-238 and Pb-206 only
% The fundamental parent-to-stable-daughter 
[t4, Y4] = ode15s(odes, tspan_full, Ni);
figure
plot(t4, Y4(:,1), t4, Y4(:,17))
xlabel('Time (years)')
ylabel('Fraction of Initial U-238 (%)')
title('U-238 Decay Chain - Parent to Daughter (Population)')
legend('U-238', 'Pb-206')
grid on
% activity plot
A4 = lambda .* Y4;
figure
plot(t4, A4(:,1))
xlabel('Time (years)')
ylabel('Activity (decays/year per 100 atoms U-238)')
title('U-238 Activity Over Full Lifetime')
legend('U-238')
grid on