clear all; close all; clc; 

%% Read the .xyz file and save data into arrays
filename = ('simulation_FJC_b=3.0_N=100_K=100.xyz');
fileID = fopen(filename);

k = 100;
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

%% Mean square end-to-end distance
Q = (X(end,:) - X(1,:)).^2 + ...
    (Y(end,:) - Y(1,:)).^2 + ...
    (Z(end,:) - Z(1,:)).^2;
meanSq_Q = mean(Q);

%% Radius of gyration
Xmean = mean(X,1);
Ymean = mean(Y,1);
Zmean = mean(Z,1);
Rg2 = mean((X - Xmean).^2 + (Y - Ymean).^2 + (Z - Zmean).^2, 1);
meanRg2 = mean(Rg2);

%% Plot Q and R for each structure
% Plot radius of gyration squared
figure;
plot(1:numel(Rg2), Rg2, 'LineWidth', 1.2);
xlabel('Configuration');
ylabel('Radius of gyration squared');
title('Radius of Gyration');
grid on;

% Plot Q end-to-end distance
figure;
plot(1:numel(Q), Q, 'LineWidth', 1.2);
xlabel('Configuration');
ylabel('End-to-end distance squared');
title('Mean Square End-to-End Distance');
grid on;

%% Theoretical values
b = 3.0;
N = Nm - 1;
TMeanSqQ = N * b^2;
TMeanRg2 = N * b^2 / 6;

%% Relative error
relativeErrorQ = abs(meanSq_Q - TMeanSqQ) / TMeanSqQ;
relativeErrorRg2 = abs(meanRg2 - TMeanRg2) / TMeanRg2;
fprintf('Relative error in <Q^2>: %.4f\n', relativeErrorQ);
fprintf('Relative error in <Rg^2>: %.4f\n', relativeErrorRg2);