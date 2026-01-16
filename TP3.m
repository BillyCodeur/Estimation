%méthode des moments
teta_th = 2;
k_th = 3;
x = gamrnd(k_th, teta_th, [1, 100]);
m1 = mean(x); %moment empirique d'ordre 1
m2=mean(x.^2); % moment empirique d'ordre 2 
k_mm = 1 / ((m2/m1^2)-1)
tetta_mm = m1 / k_mm
%méthode de vraisemblance
s = sum(log(x));
K = 0.01:0.001:10;
Jk = ((K - 1).*s) - (100 .* K) .* (1+log((1./(100 .* K)) .* sum(x))) - (100 .* gammaln(K));
[Klv,index] = max(Jk);
Kmv = K(index)
tetamv = m1/Kmv
plot(K,Jk)
ylabel('Jk')
xlabel('K')
title('Tracer du critére JK')
grid on
%caractérisation des estimateurs (MM)
m = 200;
n=100;
k_mm1 = zeros(1,m);
theta_mm1 = zeros(1,m);
for i=1:m
    x1 = gamrnd(k_th, teta_th, [1, n]);
    m1 = mean(x1); 
    m2=mean(x1.^2); 
    k_mm1(i) = 1 ./ ((m2./m1^2)-1);
    theta_mm1(i) = m1 ./ k_mm1(i);
end
% Moyenne
mean_k = mean(k_mm1)
mean_theta = mean(theta_mm1)
% Variance
var_k = var(k_mm1)
var_theta = var(theta_mm1)
%biais
biais_kMM = mean_k - k_th
biais_tetaMM = mean_theta - teta_th
% Erreur quadratique moyenne (EQM)
EQM_k = var_k + biais_kMM^2
EQM_theta = var_theta + biais_tetaMM^2
%caractérisation des estimateurs (MV)
m = 200;
n=100;
k_mv1 = zeros(1,m);
theta_mv1 = zeros(1,m);
for i=1:m
    x2 = gamrnd(k_th, teta_th, [1, n]);
    m_1 = mean(x2); 
    m_2=mean(x2.^2);
    s = sum(log(x2));
    Jk = ((K - 1).*s) - (n .* K) .* (1+log((1./(n .* K)) .* sum(x2))) - (n .* gammaln(K));
    [Klv,index] = max(Jk);
    Kmv(i) = K(index);
    tetamv(i) = m1/Kmv(i);
end
% Moyenne
mean_kmv = mean(Kmv)
mean_thetamv = mean(tetamv)
% Variance
var_kmv = var(Kmv)
var_thetamv = var(tetamv)
%biais
biais_kMV = mean_kmv - k_th
biais_tetaMV = mean_thetamv - teta_th
% Erreur quadratique moyenne (EQM)
EQM_kMV = var_kmv + biais_kMV^2
EQM_thetaMV = var_thetamv + biais_tetaMV^2