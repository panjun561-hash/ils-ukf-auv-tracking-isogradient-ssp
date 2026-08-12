function UKF2026_4_2bijiao_quxian
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
mea = 1e-6;          % 時間測量方差
a   = 0.017;         % 聲速梯度
b   = 1473;          % 水面聲速
c   = 2*b/a;
t   = 0.2;           % 採樣時間
Q   = diag([0.1^2, 0.1^2, 0.1^2, (pi/40)^2, 0.01^2, 0.01^2, 0.01^2, (pi/400)^2]); % 過程噪聲
R   = diag(2*mea * ones(10,1));
R_yan  = diag(2*mea * ones(5,1));   % Yan 論文雙向 TOA 噪聲 (公式7)
N   = 40;            % 總仿真時間步數
MC  = 1000;            % 蒙特卡洛次數（建議先設為50觀察效果）
nn  = 8;
ar=1;
br=0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 傳感器位置
A = [600 300 600 100 200]; B = [100 300 400 200 550]; C = [-650 -600 -500 -850 -300];

AllM   = zeros(nn, N, MC);   % ILS-UKF 狀態 (論文提議方法)
AllM1  = zeros(nn, N, MC);   % 真實狀態
AllM11 = zeros(nn, N, MC);   % 普通 UKF 狀態 (對比組)
AEE1   = zeros(N, MC); TAEE1  = zeros(N, MC); G1     = zeros(N, MC);
VAEE1  = zeros(N, MC); VTAEE1 = zeros(N, MC); VG1    = zeros(N, MC);

for kk = 1:MC
    % ------------------------------ AUV 運動模型 ------------------------------
    mu = 39.15; ku = 1.6; ku_u = 22.94; mv = 39.96; kv = 13.18; kv_v = 32.83;
    mw = 63.96; kw = 6.56; kw_w = 29.68; Ir = 3.53; kr = 4.54; kr_r = 22.16; W = -5;
    Tol1 = 100; Tol2 = 150; Tol3 = -250; Tol4 = 15;
    s = [500; 250; -700; 0; 2; 4; 6; 0]; % 初始真實狀態
    X = zeros(8, N);
    for tz = 1:N
        f_dyn = @(x)[ x(1) + t*( x(5)*cos(x(4)) - x(6)*sin(x(4)) );
            x(2) + t*( x(5)*sin(x(4)) + x(6)*cos(x(4)) );
            x(3) + t*x(7);
            x(4) + t*x(8);
            x(5) + t/mu*( Tol1 + mv*x(6)*x(8) - ku*x(5) - ku_u*x(5)*abs(x(5)) );
            x(6) + t/mv*( Tol2 + mu*x(5)*x(8) - kv*x(6) - kv_v*x(6)*abs(x(6)) );
            x(7) + t/mw*( Tol3 + W - kw*x(7) - kw_w*x(7)*abs(x(7)) );
            x(8) + t/Ir*( Tol4 - (mv-mu)*x(5)*x(6) - kr*x(8) - kr_r*x(8)*abs(x(8)) ); ];
        X(:,tz) = f_dyn(s) + sqrtm(Q)*randn(8,1);
        s = X(:,tz);
    end
    
    % ============================ 階段 1: 初始定位 (ILS) ============================
    % 使用第一個時刻 (k=1) 的測量值進行 ILS 初始化
    Ob11 = X(1,1); Ob21 = X(2,1); Ob31 = X(3,1);
    tss = 2; ttsn = zeros(1,5);
    for n = 1:5
        a0 = atan( sqrt((Ob11-A(n))^2+(Ob21-B(n))^2) / (c+(Ob31+C(n))) );
        b0 = atan( (Ob31-C(n)) / sqrt((Ob11-A(n))^2+(Ob21-B(n))^2) );
        ttsn(n) = tss + (-1/a)*log((cos(b0)-sin(a0))/(cos(b0)+sin(a0)));
    end
    % ILS 迭代
    ob_ils = [Ob11-70; Ob21-70; Ob31-70]; % 初始偏置
    WW = diag(2*mea * ones(6,1));
    for xc = 1:15
        [da, db, dc_all] = calculate_derivatives_fast(A, B, C, ob_ils(1), ob_ils(2), ob_ils(3), a, c);
        L1l1 = []; JJ1 = []; JJ2 = []; JJ3 = [];
        for n = 2:4
            for K = 1:n-1
                [~,~,~,t_est] = calculate_derivatives_fast(A, B, C, ob_ils(1), ob_ils(2), ob_ils(3), a, c);
                L1l1(end+1,1) = (ttsn(n) - ttsn(K)) - (t_est(n) - t_est(K));
                JJ1(end+1,1) = da(n) - da(K); JJ2(end+1,1) = db(n) - db(K); JJ3(end+1,1) = dc_all(n) - dc_all(K);
            end
        end
        Jj1 = [JJ1, JJ2, JJ3];
        Js = pinv(Jj1' / WW * Jj1) * Jj1' / WW * L1l1;
        ob_ils = ob_ils + Js;
        if norm(Js) < 0.05, break; end
    end
    % 提取 ILS 協方差
    P_pos_ils = pinv(Jj1' / WW * Jj1);

    % ============================ 階段 2: UKF 初始化 (關鍵修正) ============================
    % 1. ILS-UKF 初始化：位置來自 ILS，速度與角度設為帶誤差的預設值（對齊論文 Algorithm 1）
    v_init_error = [0.5; 0.5; 0.5]; % 速度初始不確定性
    angle_init_error = [pi/20; pi/200]; % 角度與角速度不確定性
    
    % ILS-UKF 初始狀態：[ILS位置; 初始角度(0); 初始速度(2;4;6); 初始角速度(0)] + 噪聲
    uuux = [ob_ils; X(4:8,1)] + sqrtm(blkdiag(P_pos_ils, 5*diag([(pi/10)^2, 0.2^2, 0.2^2, 0.2^2, (pi/100)^2])))*randn(8,1);
    % ILS-UKF 初始協方差：位置部分精確使用 ILS 的 P_pos_ils
    P00 = blkdiag(P_pos_ils, diag([(pi/10)^2, 0.5^2, 0.5^2, 0.5^2, (pi/100)^2]));
    
    % 2. 普通 UKF 初始化 (對比組)：較大的隨機位置誤差，模擬無 ILS 的情況
    ux1 = X(:,1) + sqrtm(diag([30^2, 30^2, 30^2, (pi/4)^2, 1^2, 1^2, 1^2, (pi/40)^2]))*randn(8,1);
    P01 = diag([30^2, 30^2, 30^2, (pi/4)^2, 1^2, 1^2, 1^2, (pi/40)^2]);

    J1 = inv(P00); % 用於 PCRLB 遞推


    % ============================ 追蹤循環 ============================
    for k = 1:N
        % 獲取真實觀測 Z1
        [~, ~, ~, t_true] = calculate_derivatives_fast(A, B, C, X(1,k), X(2,k), X(3,k), a, c);
        Z1_k = [];
        for i = 2:5
            for j = 1:i-1
                Z1_k(end+1,1) = (t_true(i) - t_true(j)) + sqrt(2*mea)*randn;
            end
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%yan%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        tss1=2;
        for n=1:5
            ytsn=tss1+t_true(n);
            yttsn(n)=ytsn;
            if n==1
                ytnn=ytsn+0.2;
                yttnn(n)=ytnn;
            else
                for K=1:n-1
                    o=n-1;
                    a001=atan(sqrt((A(K)-A(n))^2+(B(K)-B(n))^2)/(c+(C(K)+C(n))));
                    b001=atan((C(K)-C(n))/sqrt((A(K)-A(n))^2+(B(K)-B(n))^2));
                    ytkn=yttnn(K)+(-1/a)*log((cos(b001)-sin(a001))/(cos(b001)+sin(a001)));
                    yttkn(o,K)=ytkn;
                    if K==n-1
                        ytnn=ytkn+0.2;
                        yttnn(n)=ytnn;
                    else
                        continue
                    end
                end
            end
            ytns=ytnn+t_true(n);
            yttns(n)=ar*ytns+br;
        end
       for n=1:5
            Ytsn(n)=(yttns(n)-(ar*tss1+br))-(yttnn(n)-yttsn(n))+ sqrt(2*mea)*randn;
        end
        Z_yan_data(:,k) = [Ytsn(1); Ytsn(2); Ytsn(3); Ytsn(4); Ytsn(5)];
        
% --- 關鍵修正：k=1 時不跑 UKF 更新，因為 ILS 已經完成了 k=1 的定位 ---
        if k == 1
            AllM(:,k,kk) = uuux;
            AllM11(:,k,kk) = ux1;
        else
            % 從 k=2 開始進行預測-更新
            [AllM(:,k,kk), P00] = ukf_r(f_dyn, uuux, P00, Z1_k, Q, R, A, B, C);
            uuux = AllM(:,k,kk);
            
            [AllM11(:,k,kk), P01] = ukf_ryan(f_dyn, ux1, P01, Z_yan_data(:,k), Q, R_yan, A, B, C);
            ux1 = AllM11(:,k,kk);
        end
        
        AllM1(:,k,kk) = X(:,k);

        % PCRLB 計算
        H = numerical_jacobian(f_dyn, X(:,k));
        [d1, d2, d3] = calculate_derivatives_fast(A, B, C, X(1,k), X(2,k), X(3,k), a, c);
        F = zeros(10,8); idx = 1;
        for i = 2:5
            for j = 1:i-1
                F(idx,1:3) = [d1(i)-d1(j), d2(i)-d2(j), d3(i)-d3(j)]; idx = idx + 1;
            end
        end
        d11 = H'/Q*H; d12 = -H'/Q; d22 = inv(Q) + F'/R*F;
        J1 = d22 - d12'/(d11+J1)*d12; J1 = (J1+J1')/2;
        BCRLB = inv(J1);
        
        % 誤差記錄
        AEE1(k,kk) = norm(X(1:3,k)-AllM(1:3,k,kk));
        TAEE1(k,kk) = norm(X(1:3,k)-AllM11(1:3,k,kk));
        G1(k,kk) = sqrt(trace(BCRLB(1:3,1:3)));
        VAEE1(k,kk) = norm(X(5:7,k)-AllM(5:7,k,kk));
        VTAEE1(k,kk) = norm(X(5:7,k)-AllM11(5:7,k,kk));
        VG1(k,kk) = sqrt(trace(BCRLB(5:7,5:7)));
    end
end

% ------------------------------ 結果繪圖 ------------------------------
XXXukf = mean(AllM, 3); X1 = mean(AllM1, 3); UXXukf = mean(AllM11, 3);
AEE = sqrt(mean(AEE1.^2, 2));   % 這裡改為 RMSE
TAEE = sqrt(mean(TAEE1.^2, 2)); % 這裡改為 RMSE
% AEE = mean(AEE1, 2); TAEE = mean(TAEE1, 2); 
G = mean(G1, 2);

VAEE = sqrt(mean(VAEE1.^2, 2));   % 這裡改為 RMSE
VTAEE = sqrt(mean(VTAEE1.^2, 2)); % 這裡改為 RMSE
% VAEE = mean(VAEE1, 2); VTAEE = mean(VTAEE1, 2); 
VG = mean(VG1, 2);

% figure; t_vec = 1:N;
% plot3( X1(1,t_vec), X1(2,t_vec), X1(3,t_vec), 'r-', 'LineWidth', 1.5); hold on;
% plot3( UXXukf(1,t_vec), UXXukf(2,t_vec), UXXukf(3,t_vec), 'b--');
% plot3( XXXukf(1,t_vec), XXXukf(2,t_vec), XXXukf(3,t_vec), 'g-.', 'LineWidth', 1.2);
% grid on; legend('Actual Trajectory','Conventional UKF in [20]','Proposed ILS-UKF');
% xlabel('X position (m)'); ylabel('Y position (m)'); zlabel('Z position (m)'); 

figure;
plot(AEE, 'g-s'); hold on; plot(G, 'r-'); plot(TAEE, 'b-d');
grid on; legend('In this paper','PCRLB','The method in [31]');
xlabel('Time step'); ylabel('Position RMSE (m)');

figure;
plot(VAEE, 'g-s'); hold on; plot(VG, 'r-'); plot(VTAEE, 'b-d');
grid on; legend('In this paper','PCRLB','The method in [31]');
xlabel('Time step'); ylabel('Velocity RMSE (m/s)');

% figure; t_vec = 1:N;
% subplot(3,1,1);
% plot( t_vec,X1(5,t_vec), 'r-', 'LineWidth', 1.5); hold on;
% plot( t_vec, UXXukf(5,t_vec), 'b--', 'LineWidth', 1.5);hold on;
% plot( t_vec, XXXukf(5,t_vec), 'g-.', 'LineWidth', 1.5);
% grid on; legend('Actual surge velocity','Conventional UKF in [20]','Proposed ILS-UKF');
% xlabel('Time step'); ylabel('Surge velocity (m/s)'); 
% subplot(3,1,2);
% plot( t_vec,X1(6,t_vec), 'r-', 'LineWidth', 1.5); hold on;
% plot( t_vec, UXXukf(6,t_vec), 'b--', 'LineWidth', 1.5);hold on;
% plot( t_vec, XXXukf(6,t_vec), 'g-.', 'LineWidth', 1.5);
% grid on; legend('Actual sway velocity','Conventional UKF in [20]','Proposed ILS-UKF');
% xlabel('Time step'); ylabel('Sway velocity (m/s)'); 
% subplot(3,1,3);
% plot( t_vec,X1(7,t_vec), 'r-', 'LineWidth', 1.5); hold on;
% plot( t_vec, UXXukf(7,t_vec), 'b--', 'LineWidth', 1.5);hold on;
% plot( t_vec, XXXukf(7,t_vec), 'g-.', 'LineWidth', 1.5);
% grid on; legend('Actual heave velocity','Conventional UKF in [20]','Proposed ILS-UKF');
% xlabel('Time step'); ylabel('Heave velocity (m/s)'); 
end

% ============================ 子函數部分 ============================
function [dx, dy, dz, t_all] = calculate_derivatives_fast(A, B, C, x, y, z, a, c)
    dx = zeros(1,5); dy = zeros(1,5); dz = zeros(1,5); t_all = zeros(1,5);
    for n = 1:5
        R = sqrt((x-A(n))^2+(y-B(n))^2); rn = R/(c+z+C(n)); pn = (z-C(n))/R;
        alf = atan(rn); bet = atan(pn);
        t_all(n) = (-1/a)*log((cos(bet)-sin(alf))/(cos(bet)+sin(alf)));
        factor = (2/a) / (cos(bet)^2 - sin(alf)^2 + 1e-10);
        dalf_dx = (c+z+C(n))/(R^2+(c+z+C(n))^2+1e-10)*(x-A(n))/R;
        dalf_dy = (c+z+C(n))/(R^2+(c+z+C(n))^2+1e-10)*(y-B(n))/R;
        dalf_dz = -R / (R^2+(c+z+C(n))^2+1e-10);
        dbet_dx = -(z-C(n))/(R^2+(z-C(n))^2+1e-10)*(x-A(n))/R;
        dbet_dy = -(z-C(n))/(R^2+(z-C(n))^2+1e-10)*(y-B(n))/R;
        dbet_dz = R / (R^2+(z-C(n))^2+1e-10);
        dx(n) = factor*(cos(alf)*cos(bet)*dalf_dx + sin(alf)*sin(bet)*dbet_dx);
        dy(n) = factor*(cos(alf)*cos(bet)*dalf_dy + sin(alf)*sin(bet)*dbet_dy);
        dz(n) = factor*(cos(alf)*cos(bet)*dalf_dz + sin(alf)*sin(bet)*dbet_dz);
    end
end

function [X, P] = ukf_r(ffun, X, P, Z1, Q, R, A, B, C)
    L = numel(X); alpha = 1e-2; ki = 0; beta = 2;
    lambda = alpha^2*(L+ki)-L; c_v = L+lambda;
    Wm = [lambda/c_v, 0.5/c_v + zeros(1,2*L)]; Wc = Wm; Wc(1) = Wc(1)+(1-alpha^2+beta);
    P = (P+P')/2 + 1e-8*eye(L); 
    [V,D] = eig(P); d = max(diag(D),0); sP = V*diag(sqrt(c_v*d))*V';
    Xsig = [X, X+sP, X-sP];
    X1_pre = zeros(L,2*L+1); Xm = zeros(L,1);
    for i=1:2*L+1, X1_pre(:,i)=ffun(Xsig(:,i)); Xm=Xm+Wm(i)*X1_pre(:,i); end
    P1 = Q; for i=1:2*L+1, P1=P1+Wc(i)*(X1_pre(:,i)-Xm)*(X1_pre(:,i)-Xm)'; end
    Zpre_sig = zeros(10,2*L+1); Zm = zeros(10,1);
    for i=1:2*L+1, Zpre_sig(:,i)=h_obs(X1_pre(:,i),A,B,C); Zm=Zm+Wm(i)*Zpre_sig(:,i); end
    Pzz = R; Pxz = zeros(L,10);
    for i=1:2*L+1
        Pzz = Pzz + Wc(i)*(Zpre_sig(:,i)-Zm)*(Zpre_sig(:,i)-Zm)';
        Pxz = Pxz + Wc(i)*(X1_pre(:,i)-Xm)*(Zpre_sig(:,i)-Zm)';
    end
    K = Pxz/Pzz; X = Xm + K*(Z1-Zm); P = P1 - K*Pzz*K'; P = (P+P')/2;
end

function Z = h_obs(x, A, B, C)
    a=0.017; b=1473; c=2*b/a; t_tmp=zeros(5,1);
    for i=1:5
        R=sqrt((x(1)-A(i))^2+(x(2)-B(i))^2+1e-10);
        aa=atan(R/(c+x(3)+C(i))); bb=atan((x(3)-C(i))/R);
        t_tmp(i)=(-1/a)*log((cos(bb)-sin(aa))/(cos(bb)+sin(aa)));
    end
    idx=1; Z=zeros(10,1);
    for i=2:5, for j=1:i-1, Z(idx)=t_tmp(i)-t_tmp(j); idx=idx+1; end, end
end

function JQ = numerical_jacobian(func, x)
    n = length(x); xp0 = func(x); m = length(xp0);
    JQ = zeros(m, n); h = 1e-7;
    for i = 1:n
        xp = x; xp(i) = xp(i)+h; xm = x; xm(i) = xm(i)-h;
        JQ(:,i) = (func(xp)-func(xm))/(2*h);
    end
end

function [X, P] = ukf_ryan(ffun, X, P, Z1, Q, R, A, B, C)
% 检查 P 是否包含 NaN 或 Inf，若是则重置为对角阵
if any(isnan(P(:))) || any(isinf(P(:))) || min(eig(P)) < 0
    P = diag(diag(P));  % 保留对角线，其余清零
    P = P + 1e-6 * eye(size(P)); % 正则化
end
% 以下代码保持不变...
L = numel(X);
m = numel(Z1);
alpha = 1e-2;
ki = 0;
beta = 2;
lambda = alpha^2 * (L + ki) - L;
c_val = L + lambda;
Wm = [lambda/c_val, 0.5/c_val + zeros(1, 2*L)];
Wc = Wm;
Wc(1) = Wc(1) + (1 - alpha^2 + beta);
c = sqrt(c_val);

% 确保 P 正定对称
P = (P + P')/2;
[V, D] = eig(P);
d = diag(D);
if min(d) < 1e-8
    d = max(d, 1e-8);
    P = V * diag(d) * V';
end

Xsigmaset = sigmas(X, P, c);
[X1means, X1, P1, X2] = ut(ffun, Xsigmaset, Wm, Wc, L, Q);
Xsigmaset = sigmas(X1means, P1, c);
[Zpre, Z1_1, Pzz, Z2] = uttyan(Xsigmaset, Wm, Wc, m, R, A, B, C);
Pxz = X2 * diag(Wc) * Z2';
K = Pxz / Pzz;
X = X1means + K * (Z1 - Zpre);
P = P1 - K * Pxz';
P = (P + P')/2;
end

function Xset = sigmas(X, P, c)
% 强制对称
P = (P + P') / 2;
% 特征值分解
[V, D] = eig(P);
d = diag(D);
% 将负特征值置零，并添加微小正则化以保证正定性
d = max(d, 0);
d = d + 1e-8 * (max(d) + 1);
% 重构 P
P = V * diag(d) * V';
P = (P + P') / 2;   % 再次对称
% 计算平方根因子：A = c * sqrt(P)
A = c * V * diag(sqrt(d)) * V';
% 生成 sigma 点
Y = X(:, ones(1, numel(X)));
Xset = [X, Y + A, Y - A];
end

function [Xmeans, Xsigma_pre, P, Xdiv] = ut(fun, Xsigma, Wm, Wc, n, COV)
LL = size(Xsigma, 2);
Xmeans = zeros(n,1);
Xsigma_pre = zeros(n, LL);
for k = 1:LL
    Xsigma_pre(:,k) = fun(Xsigma(:,k));
    Xmeans = Xmeans + Wm(k) * Xsigma_pre(:,k);
end
Xdiv = Xsigma_pre - Xmeans(:, ones(1,LL));
P = Xdiv * diag(Wc) * Xdiv' + COV;
P = (P + P')/2;
if min(eig(P)) < 0
    P = P + 1e-8 * eye(size(P));
end
end

function [Xmeans, Xsigma_pre, P, Xdiv] = uttyan(X1, Wm, Wc, n, COV, A, B, C)
LL = size(X1,2);
hfun = zeros(n, LL);
c = 1500;

for k = 1:LL
    d1 = zeros(1,5);
    for i = 1:5
        d1(i) = sqrt((X1(1,k)-A(i))^2 + (X1(2,k)-B(i))^2+ (X1(3,k)-C(i))^2)/c;
    end
    hfun(:,k) = [ 2*d1(1); 2*d1(2);2*d1(3);2*d1(4);2*d1(5)];
end
Xmeans = zeros(n,1);
Xsigma_pre = zeros(n, LL);
for k = 1:LL
    Xsigma_pre(:,k) = hfun(:,k);
    Xmeans = Xmeans + Wm(k) * Xsigma_pre(:,k);
end
Xdiv = Xsigma_pre - Xmeans(:, ones(1,LL));
P = Xdiv * diag(Wc) * Xdiv' + COV;
P = (P + P')/2;
if min(eig(P)) < 0
    P = P + 1e-8 * eye(size(P));
end
end
