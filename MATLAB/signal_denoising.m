clc;
clear;
close all;

%% PARAMETERS
N = 2000;          % number of samples
L = 16;            % filter length
mu = 0.5;          % NLMS step size
mu0 = 0.5;         % initial step size for OZVSS
beta = 150;        % zero attractiona range
rho = 1e-6;        % zero attraction factor

%% CLEAN SIGNAL (SINE WAVE)
t = (1:N)';
clean = sin(2*pi*0.01*t);   % amplitude = 1, peak-to-peak = 2

%% ADD GAUSSIAN NOISE
noise = 0.5*randn(N,1);
noisy = clean + noise;

%% INITIALIZATION
w_nlms = zeros(L,1);
w_ozvss = zeros(L,1);

y_nlms = zeros(N,1);
y_ozvss = zeros(N,1);

e_nlms = zeros(N,1);
e_ozvss = zeros(N,1);

%% ADAPTIVE FILTERING LOOP
for n = L:N
    
    x = noisy(n:-1:n-L+1);
    Px = x'*x + 1e-6;
    
    %% NLMS
    y_nlms(n) = w_nlms' * x;
    e_nlms(n) = clean(n) - y_nlms(n);
    
    w_nlms = w_nlms + (mu/Px)*x*e_nlms(n);
    
    %% OZVSS-NLMS
    
    y_ozvss(n) = w_ozvss' * x;
    e_ozvss(n) = clean(n) - y_ozvss(n);
    
    mu_var = mu0*(e_ozvss(n)^2)/(Px + e_ozvss(n)^2);
    
    % zero-attraction mechanism
    f = zeros(L,1);
    for i = 1:L
        if abs(w_ozvss(i)) < 1/beta
            f(i) = -rho*sign(w_ozvss(i));
        end
    end
    
    w_ozvss = w_ozvss + (mu_var/Px)*x*e_ozvss(n) + f;
    
end

%% MAIN GRAPH (ALL SIGNALS TOGETHER)

figure

plot(clean,'b','LineWidth',2)
hold on
plot(noisy,'r')
plot(y_nlms,'g','LineWidth',1.5)
plot(y_ozvss,'k','LineWidth',1.5)

legend('Clean Signal','Noisy Signal','NLMS Output','OZVSS-NLMS Output')

xlabel('Samples')
ylabel('Amplitude')

title('Noise Removal Comparison using NLMS and OZVSS-NLMS')

grid on


%% ZOOMED GRAPH (FIRST 200 SAMPLES)

figure

plot(clean(1:200),'b','LineWidth',2)
hold on
plot(noisy(1:200),'r')
plot(y_nlms(1:200),'g','LineWidth',1.5)
plot(y_ozvss(1:200),'k','LineWidth',1.5)

legend('Clean Signal','Noisy Signal','NLMS Output','OZVSS-NLMS Output')

xlabel('Samples')
ylabel('Amplitude')

title('Zoomed View (First 200 Samples)')

grid on
