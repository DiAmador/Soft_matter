clear all ; close all ; clc ;
% SIMULATION OF 3-D FJC MODEL OF POLYMERS

% PARAMETERS
b = 3.0 ;    % BOND LENGTH
N = 100 ;    % NUMBER OF BONDS IN POLYMER
K = 100000 ;   % NUMBER OF CONFORMATIONS

% SAMPLING
X = zeros(K, N + 1) ; % INITIALIZATION
Y = zeros(K, N + 1) ; 
Z = zeros(K, N + 1) ;

M = max(10 * N, 100) ;              % at least 100 trial points
for k = 1 : K

    % RANDOM POINTS ON A CUBE [-1;+1]^3
    bufX = 2 * rand(1, M) - 1.0 ;
    bufY = 2 * rand(1, M) - 1.0 ;
    bufZ = 2 * rand(1, M) - 1.0 ;
    norm_test = sqrt(bufX.^2 + bufY.^2 + bufZ.^2) ;
    
    % SELECT POINTS INSIDE THE SPHERE OF RADIUS 1
    mask = norm_test <= 1.0 ; 
    norm_b = norm_test(mask) ;
    bX = bufX(mask) ; bX = bX(1:N) ./ norm_b(1:N) ;
    bY = bufY(mask) ; bY = bY(1:N) ./ norm_b(1:N) ;
    bZ = bufZ(mask) ; bZ = bZ(1:N) ./ norm_b(1:N) ;

    % COMPUTE BOND VECTORS & COORDINATES
    b_vec = b * [bX; bY; bZ] ;
    X(k,2:end) = cumsum(b_vec(1,:)) ;
    Y(k,2:end) = cumsum(b_vec(2,:)) ;
    Z(k,2:end) = cumsum(b_vec(3,:)) ;

end

% OUTPUT
filename = sprintf('simulation_FJC_b=%.1f_N=%d_K=%d.xyz', b, N, K) ;
fiD = fopen(filename, 'w') ;
for k = 1:K
    fprintf(fiD, '%d\n', N + 1) ;
    fprintf(fiD, 'conf. %d\n', k) ;

    for i = 1:N+1
        fprintf(fiD, '%s %8.3f %8.3f %8.3f\n', 'C', X(k, i), Y(k, i), Z(k, i)) ;
    end

end
fclose(fiD) ;
