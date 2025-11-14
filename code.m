% Probabilistic Simulation practical assignment
close all
clc
clearvars

k1 = 0.0013;
k2 = 0.01;
ABC = [100; 100; 0; 0]; % state matrix, [A, B, C, D]
%ABC = [10000; 10000; 10; 10]; % state matrix, [A, B, C, D]
%tend = 20000;
tend = 200;
t = [0]; % time vector

for i = 1:tend
    react = [k1*ABC(1,end)*ABC(2,end) k2*ABC(2,end)*ABC(3,end)]; % reaction rates
    delta = exprnd(1/sum(react)); % Time to next reaction
    t(end+1) = t(end) + delta;
    cdf = cumsum(react) / sum(react); % cdf of reactions
    react_ind = find(rand() < cdf, 1); % which reaction happens
    ABC_t = ABC(:, end); % state values at the moment
    if react_ind == 1 % if reaction 1 gets seleceted
        ABC_t(3) = ABC_t(3) + 1;
        ABC_t(1) = ABC_t(1) - 1;
        ABC_t(2) = ABC_t(2) - 1;
    else
        ABC_t(4) = ABC_t(4) + 1;
        ABC_t(3) = ABC_t(3) - 1;
        ABC_t(2) = ABC_t(2) - 1;
    end
    ABC(:,end+1) = ABC_t; % updating state values
end

figure()
plot(t, ABC)
legend("A", "B", "C", "D")
title("Gillespie")


% deterministic
tspan = [0 35];
y0 = ABC(:,1);

[t1,y] = ode45(@func1, tspan, y0);

figure()
plot(t1, y)
legend("A", "B", "C", "D")
title("deterministic")

function dydt = func1(t,y)
    k1 = 0.0013;
    k2 = 0.01;

    dydt = [-k1*y(1)*y(2); -k1*y(1)*y(2)-k2*y(2)*y(3);
        k1*y(1)*y(2)-k2*y(2)*y(3); k2*y(2)*y(3)];
end

% simulating more with Gillespie
k1 = 0.0013;
k2 = 0.01;
Nsim = 100;
tend = 100;
%sum_ABC = zeros(4,tend+1);

figure()
hold on

for j = 1:Nsim
    ABC = [100; 100; 0; 0]; % state matrix, [A, B, C, D]
    %ABC = [10000; 10000; 10; 10]; % state matrix, [A, B, C, D]
    %tend = 20000;
    t = [0]; % time vector
    
    for i = 1:tend
        react = [k1*ABC(1,end)*ABC(2,end) k2*ABC(2,end)*ABC(3,end)]; % reaction rates
        delta = exprnd(1/sum(react)); % Time to next reaction
        t(end+1) = t(end) + delta;
        cdf = cumsum(react) / sum(react); % cdf of reactions
        react_ind = find(rand() < cdf, 1); % which reaction happens
        ABC_t = ABC(:, end); % state values at the moment
        if react_ind == 1 
            ABC_t(3) = ABC_t(3) + 1;
            ABC_t(1) = ABC_t(1) - 1;
            ABC_t(2) = ABC_t(2) - 1;
        else
            ABC_t(4) = ABC_t(4) + 1;
            ABC_t(3) = ABC_t(3) - 1;
            ABC_t(2) = ABC_t(2) - 1;
        end
        ABC(:,end+1) = ABC_t; % updating state values
    end

    plot(t, ABC)
    %sum_ABC = sum_ABC + ABC;

end

%mean_ABC = sum_ABC / Nsim;
%plot(t, mean_ABC, "k")
title("Gillespie")



