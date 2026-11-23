%% Codice avanzato per il gioco duopolistico di advertising

clc;
clear all;
close all;

%% 1. Parametri economici e di mercato
p1 = 1.2;     % Profitto per azienda inseguitrice
p2 = 1;       % Profitto per azienda evasore
c1 = 1;       % Costo quadratico per azienda inseguitrice
c2 = 1.5;     % Costo quadratico per azienda evasore
s1 = 0.02;    % Tasso di sconto per azienda 1
s2 = 0.05;    % Tasso di sconto per azienda 2

alpha = 5;    % Coefficiente di regolazione (forza di richiamo)
x0 = 0.5;     % Quota di mercato "desiderata" (x0)

%% 2. Orizzonte temporale e discretizzazione
T = 2;            % Tempo finale
dt = 0.001;       % Passo temporale
Nt = floor(T/dt) + 1;
time = linspace(0, T, Nt);

%% 3. Griglia di stato: quota di mercato x in [0,1]
dx = 0.001;
X = 0:dx:1;
Nx = length(X);

%% 4. Inizializzazione delle funzioni valore e dei controlli
% Condizioni terminali: v1(T,x)=0, v2(T,x)=0 per ogni x
v1 = zeros(Nx, Nt);
v2 = zeros(Nx, Nt);

% Matrici per memorizzare i controlli ottimali in ogni punto (x,t)
U1 = zeros(Nx, Nt);
U2 = zeros(Nx, Nt);

%% 5. Risoluzione delle equazioni HJB all’indietro nel tempo
for n = Nt-1:-1:1
    % Calcolo delle derivate spaziali (v_x) con differenze finite
    v1x = zeros(Nx,1);
    v2x = zeros(Nx,1);
    for i = 2:Nx-1
        v1x(i) = (v1(i+1,n+1) - v1(i-1,n+1))/(2*dx);
        v2x(i) = (v2(i+1,n+1) - v2(i-1,n+1))/(2*dx);
    end
    % Bordi: differenze unilaterali
    v1x(1) = (v1(2,n+1) - v1(1,n+1))/dx;
    v1x(Nx) = (v1(Nx,n+1) - v1(Nx-1,n+1))/dx;
    v2x(1) = (v2(2,n+1) - v2(1,n+1))/dx;
    v2x(Nx) = (v2(Nx,n+1) - v2(Nx-1,n+1))/dx;
    
    % Calcolo dei controlli ottimali derivati dalle condizioni del primo ordine:
    % u1 = (v1x * sqrt(1-x))/c1,  u2 = - (v2x * sqrt(x))/c2
    u1 = (v1x .* sqrt(max(0, 1 - X')))/c1;  
    u2 = -(v2x .* sqrt(max(0, X')))/c2;
    
    % Salvataggio dei controlli ottimali nella matrice (feedback law)
    U1(:,n) = u1;
    U2(:,n) = u2;
    
    % Calcolo della dinamica dello stato:
    f = u1 .* sqrt(max(0, 1 - X')) - u2 .* sqrt(max(0, X')) + alpha*(x0 - X');
    
    % Aggiornamento della funzione valore tramite schema semi-Lagrangiano:
    v1_new = zeros(Nx,1);
    v2_new = zeros(Nx,1);
    for i = 1:Nx
        % Calcolo del punto a valle x_next
        x_next = X(i) + dt * f(i);
        % Forzo x_next a restare in [0,1]
        x_next = min(max(x_next, 0), 1);
        % Interpolazione lineare della funzione valore al tempo n+1 in x_next
        v1_interp = interp1(X, v1(:,n+1), x_next, 'linear', 'extrap');
        v2_interp = interp1(X, v2(:,n+1), x_next, 'linear', 'extrap');
        
        % Calcolo del costo istantaneo (profitto - costo quadratico)
        L1 = p1 * X(i) - 0.5 * c1 * (u1(i))^2;
        L2 = p2 * (1 - X(i)) - 0.5 * c2 * (u2(i))^2;
        
        % Aggiornamento secondo il principio di optimalità dinamica
        v1_new(i) = dt * L1 + exp(-s1*dt) * v1_interp;
        v2_new(i) = dt * L2 + exp(-s2*dt) * v2_interp;
    end
    % Aggiorno la funzione valore al tempo corrente
    v1(:,n) = v1_new;
    v2(:,n) = v2_new;
end

%% 6. Visualizzazione delle funzioni valore a t = 0 e dei controlli ottimali
figure;
subplot(2,1,1);
plot(X, v1(:,1), 'b-', 'LineWidth', 1.5);
xlabel('Quota di mercato x');
ylabel('v^1(x,0)');
title('Funzione valore per azienda inseguitrice');
grid on;

subplot(2,1,2);
plot(X, v2(:,1), 'r-', 'LineWidth', 1.5);
xlabel('Quota di mercato x');
ylabel('v^2(x,0)');
title('Funzione valore per azienda evasore');
grid on;

figure;
subplot(2,1,1);
plot(X, U1(:,1), 'b-', 'LineWidth', 1.5);
xlabel('Quota di mercato x');
ylabel('u^1(x)');
title('Controllo ottimale per azienda inseguitrice');
grid on;

subplot(2,1,2);
plot(X, U2(:,1), 'r-', 'LineWidth', 1.5);
xlabel('Quota di mercato x');
ylabel('u^2(x)');
title('Controllo ottimale per azienda evasore');
grid on;

% %% 7. Simulazione in avanti della dinamica con il controllo feedback
% % Scelta di uno stato iniziale per la simulazione
% x_init = 0.0; % Può essere variato
% x_sim = zeros(Nt,1);
% x_sim(1) = x_init;
% 
% % Per la simulazione, usiamo il controllo ottimo al tempo corrente interpolato
% for n = 1:Nt-1
%     % Interpolazione dei controlli ottimali a tempo t(n) per lo stato attuale x_sim(n)
%     u1_current = interp1(X, U1(:,n), x_sim(n), 'linear', 'extrap');
%     u2_current = interp1(X, U2(:,n), x_sim(n), 'linear', 'extrap');
% 
%     % Calcolo della dinamica (stessa forma del modello)
%     f_current = u1_current * sqrt(max(0, 1 - x_sim(n))) - u2_current * sqrt(max(0, x_sim(n))) ...
%                 + alpha*(x0 - x_sim(n));
%     % Integrazione in avanti (metodo di Eulero)
%     x_sim(n+1) = x_sim(n) + dt * f_current;
%     % Forzo la simulazione a rimanere in [0,1]
%     x_sim(n+1) = min(max(x_sim(n+1), 0), 1);
% end
% 
% %% 8. Visualizzazione della simulazione della quota di mercato nel tempo
% figure;
% plot(time, x_sim, 'k-', 'LineWidth', 2);
% xlabel('Tempo');
% ylabel('Quota di mercato x(t)');
% title('Simulazione della dinamica ottimale con controllo feedback');
% grid on;

x_init = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0];  % Diversi stati iniziali
num_x0 = length(x_init);  % Numero di x0
x_sim_all = zeros(Nt, num_x0);         % Salvataggio delle traiettorie

% Parametro aggiuntivo per fluttuazioni
for j = 1:num_x0
    x_sim = zeros(Nt,1);
    x_sim(1) = x_init(j);
    
    for n = 1:Nt-1
        % Controllo ottimo in feedback (dipende dallo stato attuale)
        u1_current = interp1(X, U1(:,n), x_sim(n), 'linear', 'extrap');
        u2_current = interp1(X, U2(:,n), x_sim(n), 'linear', 'extrap');

        % Dinamica dello stato con il controllo ottimo
        f_current = u1_current * sqrt(max(0, 1 - x_sim(n))) ...
                  - u2_current * sqrt(max(0, x_sim(n))) ...
                  + alpha*(x0 - x_sim(n))

        % Integrazione (Eulero in avanti)
        x_sim(n+1) = x_sim(n) + dt * f_current;

        % Resta nei limiti [0,1]
        x_sim(n+1) = min(max(x_sim(n+1), 0), 1);
    end
    
    % Salva la traiettoria
    x_sim_all(:,j) = x_sim;
end

%% 8. Visualizzazione della simulazione
figure('Position', [100 100 800 500]);
hold on;
colors = lines(num_x0);
for j = 1:num_x0
    plot(time, x_sim_all(:,j), '-', 'LineWidth', 2, 'Color', colors(j,:));
end
xlabel('Tempo');
ylabel('Quota di mercato x(t)');
title('Simulazione della dinamica ottimale con controllo feedback');
legend(arrayfun(@(x) sprintf('x_0 = %.2f', x), x_init, 'UniformOutput', false));
grid on;


%% 7. Distanza da x0 nel tempo
dist = abs(x_sim_all - x0);
figure('Position',[150 150 900 500]); hold on;
for j = 1:num_x0
    plot(time, dist(:,j), 'LineWidth', 1.5);
end
xlabel('Tempo'); ylabel('|x(t) - x_0|');
title('Distanza dalla quota target x_0');
legend(arrayfun(@(x) sprintf('x_0=%.2f',x), x_init, 'UniformOutput', false), 'Location','eastoutside');
grid on;

%% 8. Velocità 
vel = diff(x_sim_all)/dt;
time_vel = time(1:end-1);
figure('Position',[200 200 900 500]); hold on;
for j = 1:num_x0
    plot(time_vel, vel(:,j), 'LineWidth', 1.5);
end
xlabel('Tempo'); ylabel('Velocità');
title('Velocità di variazione della quota di mercato');
legend(arrayfun(@(x) sprintf('x_0=%.2f',x), x_init, 'UniformOutput', false), 'Location','eastoutside');
grid on;
