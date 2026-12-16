clear all; close all; clc;

%% Read the .xyz file and save data into arrays
filename = ('simulation_FJC_b=3.0_N=2_K=100000.xyz');
fileID1 = fopen(filename);
N = 2;
b = 3.0;

k = 100000;
for k=1:k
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

%% Mean square end-to-end distance
Q = (X(end,:) - X(1,:)).^2 + ...
    (Y(end,:) - Y(1,:)).^2 + ...
    (Z(end,:) - Z(1,:)).^2;
meanSq_Q = mean(Q);

figure;
[H, edges]=histcounts(sqrt(Q), 20);
centers = 0.5*(edges(1:end-1)+edges(2:end))
bar(centers, H/length(Q)/(centers(2)-centers(1)));
hold on;
qValues = linspace(0, N*b, 10);
PQ = qValues/2/b/b;
plot(qValues, PQ, 'LineWidth', 2);
xlabel('$Q$', Interpreter="latex");
ylabel('$P(Q)$', Interpreter="latex");
legend('Simulation', 'Theoretical distribution');
title('End-to-End Distance Distribution ($N=2$)', ...
    Interpreter="latex", FontSize=16);
grid on;

fprintf('<Q^2> = %.3f +/- %.3f, theory N b^2 = %.3f\n', ...
    mean(Q), std(Q)/sqrt(k), N*b^2);