clear all;
close all;
clc;

nValuesLocal = [10 20 50 100];% 250 500 750 1000];

%% <Q>
y = [];
for i = 1:length(nValuesLocal)
    filename = sprintf('Script_Analysis_Practical_N%d', nValuesLocal(i));
    run(filename);
    y = [y meanSq_Q]
end
x = nValuesLocal;

%% Regression
%<Q>
a = polyfit(x,y,1);
yFit = polyval(a,x);

figure;
plot(x,y,'o','MarkerSize',8);
hold on;
plot(x,yFit,'-','LineWidth',1.5);

xlabel('$N$',Interpreter="latex");
ylabel('$\langle Q^2 \rangle$',Interpreter="latex");
legend('Data','Linear fit');
title('Linear Fit of $\langle Q^2 \rangle$ vs. $N$', ...
      Interpreter="latex", ...
      FontSize=16);
grid on;
