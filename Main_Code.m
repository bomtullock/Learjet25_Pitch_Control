clear
clc
close all
StartupPlotting();
runfirst()

%% Aerodynamic Properties
a1 = 0.0389; % trimmed alpha for steady level in rads
e1 = 0.0341; % trimmed elevator for steady level in rads

Cd = 0.0295;
Cl = 0.299;
Cm = 0.0811 + (a1*-1.09) + (e1*-1.13);
Cw = 0.299; % same as Cl ??
gamma = 0;

%% Aircraft Properties
S = 21.6; %m^2
c_bar = 2.13; %MAC
m = 4991;
U = 182; %m/s
rho = 0.4582;
I_yy = 244005; % kgm^2

%% Constants
mu = (rho*S*c_bar) / (4*m);

sigma = 1 / (1 + (mu*Cl));

omega = (2*U) / c_bar;

eta = mu*sigma*Cm;

I_yy = I_yy/(m*S^2);

%% Formula

syms S a a_dot q q_dot theta d_e k1 k2 k3 ki m z wn

%equation in latex
a_dot = (mu*omega*sigma) * ( (-(Cl + Cd)*a) + ((1/(mu-Cl))*q) - ( (((Cw*sin(gamma))*theta) + Cl)*d_e) );
a_dot_vpa = vpa(a_dot, 5)

% new d_e outside
% a_dot = (mu*omega*sigma) * ( (-(Cl + Cd)*a) + ((1/(mu-Cl))*q) -  (((Cw*sin(gamma))*theta)) + (Cl*d_e) );
% a_dot_vpa = vpa(a_dot, 5)

% version 1 WITH sin(gamma) = 0
q_dot = ((mu*omega)/(2*I_yy)) * ( ((Cm - (eta*(Cl+Cd)))*a)  + ((Cm + (sigma*Cm*(1 - mu*Cl)))*q) +  ((eta*Cw*sin(gamma))*d_e) );
q_dot_vpa = vpa(q_dot, 5)
% version 2 sin(gamma) = 1
% q_dot = ((mu*omega)/(2*I_yy)) * ((Cm - (eta*(Cl+Cd)))*a)  + ((Cm + (sigma*Cm*(1 - mu*Cl)))*q) +  ((eta*Cw*d_e) );
% q_dot_vpa = vpa(q_dot, 5)

theta = omega*q;
theta_vpa = vpa(theta, 5)
%% Extraction

% Example derivative expression and coefficient extraction
% Replace 'your_expression_here' with your actual expression variable
[a_dot_coeff, a_dot_terms] = coeffs(a_dot_vpa, [a, q, d_e]);
[q_dot_coeff, q_dot_terms] = coeffs(q_dot_vpa, [a, q, d_e]);

% Loop through each term to extract specific coefficients
for i = 1:3
    term = a_dot_terms(i);
    if isequal(term, a)  % Check for 'a'
        a_dot_a = double(a_dot_coeff(i));
        q_dot_a = double(q_dot_coeff(i));
    elseif isequal(term, q)  % Check for 'q'
        a_dot_q = double(a_dot_coeff(i));
        q_dot_q = double(q_dot_coeff(i));
    elseif isequal(term, d_e)  % Check for 'd_e'
        a_dot_d_e = double(a_dot_coeff(i));
        try
            q_dot_d_e = double(q_dot_coeff(i));
        catch
            q_dot_d_e = 0;
        end
    end
end

theta_dot_q = double(coeffs(theta_vpa));

%% State Space Assembly with integrator

% X_dot = Ax + Bu + r
% y = Cx

ref = 0.2;

A = [a_dot_a    a_dot_q     0       0;
    q_dot_a     q_dot_q     0       0;
    0       theta_dot_q     0       0;
    0           0           1       0];

B = [a_dot_d_e;
    q_dot_d_e;
    0;
    0];

C = [0      0       1       0];

R = [0;
    0;
    0;
    -ref];

I = eye(4);

%% Reachability

W = ctrb(A, B);
rank(W);

%% Canonical Form

% characteristic polynomial
CP = vpa(expand(det(S*eye(4) - A)),4)

[coeffs_CP, test1] = coeffs(CP, S);

a1 = double(coeffs_CP(2));
a2 = double(coeffs_CP(3));
try
    a3 = double(coeffs_CP(4));
catch
    a3 = 0;
end
try
    a4 = double(coeffs_CP(4));
catch
    a4 = 0;
end

At = [-a1 -a2 -a3 -a4;
    1    0   0   0;
    0    1   0   0;
    0    0   1   0];
Bt = [1;
    0;
    0;
    0];

Wt = ctrb(At, Bt);

D = 0;

rank(Wt);


%% Pole Placement

tt = partfrac(   (S + (a))^2 * (S^2 + 2*z*wn*S + wn^2),S     )

% Desired Characteristics
z = 0.85; % overshoot of 5%
ts = 20; % settling time
wn = 3.92/(z*ts);
N = 0.75; % here we put it 5 times further left
a = N*z*wn;

p1 = ((2*a) + (2*wn*z));
p2 = ((a^2) + (4*z*a*wn) + (wn^2));
p3 = ((2*z*a^2*wn) + (2*a*wn^2));
p4 = (a^2)*(wn^2);

p = [p1 p2 p3 p4];

Kt = p + At(1,:);

%% Transformation Matrix

T = Wt/W;

Ttest = Wt * inv(W)

%% Transforms

K = Kt*T

eig(A-(B*K))

[num_cl,den_cl] = ss2tf((A-(B*K)),B,C,D);
sys_cl = tf(num_cl,den_cl);

[num_op,den_op] = ss2tf(A,B,C,D);
sys_op = tf(num_op,den_op)

figure(8)
nyquist(sys_op)
% Plot Bode plot with gain and phase margins
% Create figure
bode = figure(1);
margin(sys_cl);
grid on;

% Access the axes children
ax = findall(bode, 'Type', 'axes');

% Set the LaTeX interpreter for the labels without changing the text
set(ax(2).YLabel, 'Interpreter', 'latex'); % Top plot y-label
set(ax(1).YLabel, 'Interpreter', 'latex');
set(ax(3).YLabel, 'Interpreter', 'latex'); % Bottom plot y-label
set(ax(1).XLabel, 'Interpreter', 'latex'); % Bottom plot x-label#
set(ax(1).Title, 'Interpreter', 'latex')
FormatNice()




%% Running Simulink

t = 50;

modelName = 'DP2_MODEL';
load_system(modelName);
set_param(modelName,'StopTime','t','MaxStep','0.01')

set_param('DP2_MODEL/To Workspace', 'VariableName', 'pitch', 'SaveFormat', 'Timeseries');
set_param('DP2_MODEL/To Workspace1', 'VariableName', 'elevator', 'SaveFormat', 'Timeseries');
set_param('DP2_MODEL/To Workspace2', 'VariableName', 'pitch_error', 'SaveFormat', 'Timeseries');
set_param('DP2_MODEL/To Workspace3', 'VariableName', 'sin', 'SaveFormat', 'Timeseries');

references = [1 5 10 15 20]*(pi/180);
references = [1 5 10 ]*(pi/180);

references = 10*(pi/180);

references = 0;
for i = 1:length(references)

    set_param('DP2_MODEL/Constant', 'Value', 'references(i)');


    R = [0;
        0;
        0;
        -references(i)];


    simOut = sim('DP2_MODEL');

    figure(3)
    hold on
    plot(simOut.pitch.Time,(simOut.pitch.Data),'DisplayName',sprintf('$\\theta_{ref} = %d$', round(references(i)*180/pi)))

    figure(4)
    hold on
    plot(simOut.elevator.Time,simOut.elevator.Data,'DisplayName',sprintf('$\\theta = %d$', round(references(i)*180/pi)))

    figure(5)
    hold on
    plot(simOut.pitch_error.Time,(simOut.pitch_error.Data),'DisplayName',sprintf('$\\theta = %d$', round(references(i)*180/pi)))
end

figure(3)
lgn = legend('Visible','on','Location','best');
xlabel('Time (t) [s]')
ylabel('Pitch Angle ($\theta$) [$^\circ$]')
FormatNice()


try
    plot([0 t], [round(references(1)*180/pi) round(references(1)*180/pi)], 'k', 'LineWidth', 0.5,'LineStyle','--', 'HandleVisibility', 'off');
    plot([0 t], [round(references(2)*180/pi) round(references(2)*180/pi)], 'k', 'LineWidth', 0.5,'LineStyle','--', 'HandleVisibility', 'off');
    plot([0 t], [round(references(3)*180/pi) round(references(3)*180/pi)], 'k', 'LineWidth', 0.5,'LineStyle','--', 'HandleVisibility', 'off');
    plot([0 t], [round(references(4)*180/pi) round(references(4)*180/pi)], 'k', 'LineWidth', 0.5,'LineStyle','--', 'HandleVisibility', 'off');
    plot([0 t], [round(references(5)*180/pi) round(references(5)*180/pi)], 'k', 'LineWidth', 0.5,'LineStyle','--', 'HandleVisibility', 'off');
end
figure(4)
lgn = legend('Visible','on','Location','best');
xlabel('Time (t) [s]')
ylabel('Elevator Angle ($\delta_e$) [$^\circ$]')
ylim([-25 25])
FormatNice()

figure(5)
lgn = legend('Visible','on','Location','best');
xlabel('Time (t) [s]')
ylabel('Pitch Error ($\hat{\theta}$) [$^\circ$]')
FormatNice()

figure(6)
hold on
lgn = legend('Visible','on','Location','northeast');
ylabel('Angle [$^\circ$]')
xlabel('Time (t) [s]')
plot(simOut.elevator.Time,simOut.elevator.Data,'DisplayName','Elevator')
plot(simOut.pitch.Time,simOut.pitch.Data,'DisplayName','Pitch')
plot(simOut.sin.Time,(simOut.sin.Data),'DisplayName','Disturbance','LineStyle','-')

FormatNice()
lgn.FontSize=10