clear all ; close all ; clc ;

%% Read the .xyz file and save data into arrays
filename = ('simulation_FJC_b=3.0_N=100_K=100000.xyz');
fileID = fopen(filename);

k = 100000;
for k=1:k
    % Line 1
    line = fgetl(fileID);
    Nm = str2num(line);
    % Line 2
    line = fgetl(fileID);
    % Line 3 to NM + 2
    for i=1:Nm
        line = fgetl(fileID);
        data = strsplit(line);
        X(i,k) = str2double(data{2});
        Y(i,k) = str2double(data{3});
        Z(i,k) = str2double(data{4});
    end
end

fclose(fileID);

N   = 100;                      % number of bonds
b   = 3.0;                      % bond length (set to 1.0 for strict reduced units)
kBT = 1;
K   = 100000;                   % MC steps per force
F   = [0 0.1 0.2 0.35 0.5 0.65 1 1.5 2:0.5:10];   % forces to scan
Nequi = 20000;                  % steps discarded as equilibration

Qx_mean = zeros(size(F));
Qx_F10  = [];                   % time series kept for F = 10

for iF = 1:numel(F)
    Fx = F(iF);

    % --- initial conformation: N random bonds (Algorithm 1) ---
    B = zeros(3,N);
    for i = 1:N
        B(:,i) = b*random_unit_vector();
    end
    Q = sum(B,2);               % end-to-end vector
    Vold = -Fx*Q(1);            % V = -F.Q, force along x only

    Qx = zeros(1,K);
    for k = 1:K
        l    = randi(N);                    % pick a bond
        bnew = b*random_unit_vector();      % new random orientation
        Qnew = Q - B(:,l) + bnew;           % only one bond changes
        Vnew = -Fx*Qnew(1);
        dV   = Vnew - Vold;

        if dV <= 0 || rand < exp(-dV/kBT)   % Metropolis criterion
            B(:,l) = bnew;                  % accept
            Q      = Qnew;
            Vold   = Vnew;
        end                                  % else: reject, keep old state
        Qx(k) = Q(1);                        % record (old state counted again if rejected)
    end

    Qx_mean(iF) = mean(Qx(Nequi+1:end));     % average only the equilibrated part
    if abs(Fx-10) < 1e-12, Qx_F10 = Qx; end
end

%% Theory: <Qx>/(N b) = coth(alpha) - 1/alpha, alpha = F b/kBT
alpha  = F*b/kBT;
Ltheo  = coth(alpha) - 1./alpha;
Ltheo(alpha==0) = 0;                         % limit at F = 0

%% Figure 1: force-extension curve
figure
plot(Qx_mean/(N*b), F, 'bo', 'MarkerSize',7);
hold on;
plot(Ltheo, F, 'r--', 'LineWidth',1.8);

xlabel('$\langle Q_x \rangle/(Nb)$', ...
       Interpreter="latex",FontSize=14);
ylabel('$F$', ...
       Interpreter="latex",FontSize=14);
legend({'Monte Carlo simulation','Theoretical prediction'}, ...
       Interpreter="latex",Location="northwest",FontSize=12);
title('Force-Extension Relationship of a Freely Jointed Chain', ...
      Interpreter="latex",FontSize=16);
set(gca,'FontSize',13,'TickLabelInterpreter','latex','Box','on');
grid on;

%% Figure 2: Qx(t) for F = 10 (shows equilibration)
figure;
plot(1:1000, Qx_F10(1:1000), ...
     'b','LineWidth',1.2);
hold on;

yline(N*b,'r--','LineWidth',1.5);
xlabel('Monte Carlo step $t$', ...
       Interpreter="latex",FontSize=14);
ylabel('$Q_x$', ...
       Interpreter="latex",FontSize=14);
legend('Simulation','$Q_{\mathrm{max}}=Nb$', ...
       Interpreter="latex",FontSize=12);
title('End-to-End Distance at $F=10$', ...
      Interpreter="latex",FontSize=16);
set(gca,'FontSize',13,'TickLabelInterpreter','latex','Box','on');
grid on;

%% Local function: uniform unit vector on the sphere (rejection method, Sec. 4.1)
function u = random_unit_vector()
    r = 2;
    while r > 1 || r == 0
        v = 2*rand(3,1) - 1;      % point in cube [-1,1]^3
        r = norm(v);              % reject if outside the unit sphere
    end
    u = v/r;                      % project onto the sphere
end