clear all ; close all ; clc ;

%% Read the .xyz file and save data into arrays

filename = ('simulation_FJC_b=3.0_N=100_K=1000.xyz');
fileID1 = fopen(filename);

K = 1000;
for k=1:K
    % Line 1
    line = fgetl(fileID1);
    Nm = str2num(line);

    % Line 2
    line = fgetl(fileID1);

    % Line 3 to NM + 2
    for i=1:Nm
        line = fgetl(fileID1);
        data = strsplit(line);
        X(i,k) = str2double(data{2});
        Y(i,k) = str2double(data{3});
        Z(i,k) = str2double(data{4});
    end
end

fclose(fileID1);

%% Structure factor

N = 100;
b = 3.0;

Rg_theory = sqrt(N*(N+2)/(6*(N+1)))*b;
kValues = linspace(0,3/Rg_theory,100);
I = zeros(size(kValues));

for k=1:K

    % Coordinates of the conformation
    R = [X(:,k), Y(:,k), Z(:,k)];

    % Distance between monomers
    dx = R(:,1)-R(:,1)';
    dy = R(:,2)-R(:,2)';
    dz = R(:,3)-R(:,3)';

    D = sqrt(dx.^2+dy.^2+dz.^2);

    % Upper triangular distances (excluding diagonal)
    ind = triu(true(Nm),1);
    d = D(ind);

    for ik=1:length(kValues)

        q = kValues(ik)*d;

        S = ones(size(q));
        mask = q~=0;
        S(mask) = sin(q(mask))./q(mask);

        % Include diagonal terms and symmetric pairs
        I(ik) = I(ik) + Nm + 2*sum(S);

    end
end

% Average over conformations
I = I/K;

%% Guinier approximation

I_G = (N+1)^2*(1-(kValues*Rg_theory).^2/3);

%% Structure factor plot

indG = kValues*Rg_theory <= 1;

figure;
plot(kValues,I,'b','LineWidth',1.5);
hold on;
plot(kValues(indG),I_G(indG),'r--','LineWidth',1.5);

xlabel('$k$',Interpreter="latex",FontSize=13);
ylabel('$I(k)$',Interpreter="latex",FontSize=13);
legend('Simulation','Guinier approximation', ...
       Interpreter="latex",FontSize=11);
title('Structure Factor and Guinier Approximation', ...
      Interpreter="latex",FontSize=16);
grid on;

%% Estimation of Rg from the structure factor

ind = kValues*Rg_theory <= 0.8;

p = polyfit(kValues(ind).^2,log(I(ind)),1);

Rg_estimated = sqrt(-3*p(1));

fprintf('Theoretical Rg = %.4f\n',Rg_theory);
fprintf('Estimated Rg from structure factor = %.4f\n',Rg_estimated);

%% Guinier plot

figure;
plot(kValues.^2,log(I),'bo');
hold on;
plot(kValues(ind).^2,polyval(p,kValues(ind).^2),'r');

xlabel('$k^2$',Interpreter="latex",FontSize=13);
ylabel('$\ln I(k)$',Interpreter="latex",FontSize=13);
legend('Simulation','Linear fit', ...
       Interpreter="latex",FontSize=11);
title('Guinier Analysis', ...
      Interpreter="latex",FontSize=16);
grid on;

%% Direct calculation of Rg

Rg2 = zeros(1,K);
bond = zeros(1,K);

for k=1:K

    R = [X(:,k),Y(:,k),Z(:,k)];

    % Centre of mass
    Rcm = mean(R,1);

    % Radius of gyration
    Rg2(k) = mean(sum((R-Rcm).^2,2));

    % Mean bond length
    dR = diff(R);
    bond(k) = mean(sqrt(sum(dR.^2,2)));

end

% Average direct radius of gyration
Rg_direct = sqrt(mean(Rg2));
b_direct = mean(bond);

fprintf('Direct Rg = %.4f\n',Rg_direct);
fprintf('Average bond length = %.4f\n',b_direct);

%% Normalized structure factor

x     = (kValues*Rg_direct).^2;
Debye = 2*(exp(-x)-1+x)./x.^2;  Debye(x==0) = 1;

figure;

plot(kValues*Rg_direct, I/(N+1)^2, ...
     'b','LineWidth',1.5);
hold on;
plot(kValues*Rg_direct, Debye, ...
     'k:','LineWidth',1.5);
plot(kValues(indG)*Rg_direct, ...
     1-(kValues(indG)*Rg_direct).^2/3, ...
     'r--','LineWidth',1.5);

xlabel('$kR_g$',Interpreter="latex",FontSize=13);
ylabel('$I(k)/(N+1)^2$',Interpreter="latex",FontSize=13);
legend('Simulation','Debye function','Guinier approximation', ...
       Interpreter="latex",FontSize=11);
title('Normalized Structure Factor', ...
      Interpreter="latex",FontSize=16);
grid on;
