function UKF2026_3_31
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

mea = 1e-6;          % 时间测量方差
a   = 0.017;         % 声速梯度
b   = 1473;          % 水面声速
c   = 2*b/a;

ar  = 1.01;          % 时钟漂移
br  = 0.5;           % 时钟偏移

t   = 0.2;           % 采样时间

Q   = diag([0.1^2, 0.1^2, 0.1^2, (pi/40)^2, 0.01^2, 0.01^2, 0.01^2, (pi/400)^2]); % 过程噪声
R=diag([2*mea;2*mea;2*mea;2*mea;2*mea;2*mea;2*mea;2*mea;2*mea;2*mea]);

N   = 60;            % 总仿真时间步数
MC  = 10;             % 蒙特卡洛次数
nn  = 8;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 传感器位置
a1 = 600;  b1 = 100;  c1 = -650;
a2 = 300;  b2 = 300;  c2 = -600;
a3 = 600;  b3 = 400;  c3 = -500;
a4 = 100;  b4 = 200;  c4 = -850;
a5 = 200;  b5 = 550;  c5 = -300;

A = [a1 a2 a3 a4 a5];
B = [b1 b2 b3 b4 b5];
C = [c1 c2 c3 c4 c5];

AllM   = zeros(nn, N, MC);   % ILS-UKF 状态
AllM1  = zeros(nn, N, MC);   % 真实状态
AllM11 = zeros(nn, N, MC);   % 普通 UKF 状态

for kk = 1:MC
    % ------------------------------ AUV 参数与初始状态 ------------------------------
    mu = 39.15;   ku = 1.6;    ku_u = 22.94;
    mv = 39.96;   kv = 13.18;  kv_v = 32.83;
    mw = 63.96;   kw = 6.56;   kw_w = 29.68;
    Ir = 3.53;    kr = 4.54;   kr_r = 22.16;  W = -5;
    Tol1 = 100;   Tol2 = 150;  Tol3 = -250;   Tol4 = 15;

    s = [500; 250; -700; 0; 2; 4; 6; 0];   % 初始状态 [x y z phi u v w r]

    X = zeros(8, N);  % 存储真实轨迹

    for tz = 1:N
        f = @(x)[ x(1) + t*( x(5)*cos(x(4)) - x(6)*sin(x(4)) );
            x(2) + t*( x(5)*sin(x(4)) + x(6)*cos(x(4)) );
            x(3) + t*x(7);
            x(4) + t*x(8);
            x(5) + t/mu*( Tol1 + mv*x(6)*x(8) - ku*x(5) - ku_u*x(5)*abs(x(5)) );
            x(6) + t/mv*( Tol2 + mu*x(5)*x(8) - kv*x(6) - kv_v*x(6)*abs(x(6)) );
            x(7) + t/mw*( Tol3 + W - kw*x(7) - kw_w*x(7)*abs(x(7)) );
            x(8) + t/Ir*( Tol4 - (mv-mu)*x(5)*x(6) - kr*x(8) - kr_r*x(8)*abs(x(8)) ); ];
        X(:,tz) = f(s) + sqrtm(Q)*randn(8,1);
        s = X(:,tz);
    end

    % ============================ 初始定位 (ILS) ============================
    Ob11 = X(1,1);  Ob21 = X(2,1);  Ob31 = X(3,1);

    tss = 2;
    Tss = ar*tss + br;

    % ---- 计算第一个时刻的测量（生成真实 TDoA）----
    ttsn = zeros(1,5);
    ttnn = zeros(1,5);
    ttns = zeros(1,5);
    for n = 1:5
        a0 = atan( sqrt((Ob11-A(n))^2+(Ob21-B(n))^2) / (c+(Ob31+C(n))) );
        b0 = atan( (Ob31-C(n)) / sqrt((Ob11-A(n))^2+(Ob21-B(n))^2) );
        tsn2 = tss + (-1/a)*log((cos(b0)-sin(a0))/(cos(b0)+sin(a0)));
        ttsn(n) = tsn2;
        if n == 1
            tnn2 = tsn2 + 0.2;
            ttnn(n) = tnn2;
        else
            for K = 1:n-1
                a01 = atan( sqrt((A(K)-A(n))^2+(B(K)-B(n))^2) / (c+(C(K)+C(n))) );
                b01 = atan( (C(K)-C(n)) / sqrt((A(K)-A(n))^2+(B(K)-B(n))^2) );
                tkn2 = ttnn(K) + (-1/a)*log((cos(b01)-sin(a01))/(cos(b01)+sin(a01)));
                if K == n-1
                    tnn2 = tkn2 + 0.2;
                    ttnn(n) = tnn2;
                end
            end
        end
        a02 = atan( sqrt((Ob11-A(n))^2+(Ob21-B(n))^2) / (c+(Ob31+C(n))) );
        b02 = atan( (Ob31-C(n)) / sqrt((Ob11-A(n))^2+(Ob21-B(n))^2) );
        tns2 = ttnn(n) + (-1/a)*log((cos(b02)-sin(a02))/(cos(b02)+sin(a02)));
        ttns(n) = tns2;
    end

    % ---- ILS 迭代求解初始位置 ----
    ob11 = Ob11 - 70;   ob21 = Ob21 - 70;   ob31 = Ob31 - 70;
    WW = diag([2*mea, 2*mea, 2*mea, 2*mea, 2*mea, 2*mea]);
    Dev = [];
    xc = 1;
    Dev(xc) = sqrt((Ob11-ob11)^2 + (Ob21-ob21)^2 + (ob31-Ob31)^2);

    while sqrt((ob11-Ob11)^2 + (ob21-Ob21)^2 + (ob31-Ob31)^2) >= 1.5

        xc = xc + 1;

        % 计算当前估计下的 alf, beta 及导数
        for n = 1:4
            rn = sqrt((ob11-A(n))^2+(ob21-B(n))^2) / (c+(ob31+C(n)));
            pn = (ob31-C(n)) / sqrt((ob11-A(n))^2+(ob21-B(n))^2);
            alf(n) = atan(rn);
            beta(n)= atan(pn);

            dxalf(n) = 1/((1+rn^2)*(c+(ob31+C(n)))) * (ob11-A(n))/sqrt((ob11-A(n))^2+(ob21-B(n))^2);
            dyalf(n) = 1/((1+rn^2)*(c+(ob31+C(n)))) * (ob21-B(n))/sqrt((ob11-A(n))^2+(ob21-B(n))^2);
            dzalf(n) = -1/((1+rn^2)*sqrt((ob11-A(n))^2+(ob21-B(n))^2)) * 1/((c+(ob31+C(n)))^2);

            dxbeta(n) = -(1/(1+pn^2)) * (ob31-C(n))*(ob11-A(n))/((ob11-A(n))^2+(ob21-B(n))^2)^1.5;
            dybeta(n) = -(1/(1+pn^2)) * (ob31-C(n))*(ob21-B(n))/((ob11-A(n))^2+(ob21-B(n))^2)^1.5;
            dzbeta(n) =  1/(1+pn^2) / sqrt((ob11-A(n))^2+(ob21-B(n))^2);
        end

        % 构造残差向量和雅可比矩阵
        L1l1 = [];
        JJ1 = []; JJ2 = []; JJ3 = [];
        for n = 2:4
            for K = 1:n-1
                Tn = ttsn(n) - ttsn(K) + sqrt(2*mea)*randn;

                a05 = atan(sqrt((ob11-A(n))^2+(ob21-B(n))^2)/(c+(ob31+C(n))));
                b05 = atan((ob31-C(n))/sqrt((ob11-A(n))^2+(ob21-B(n))^2));
                to1 = -(1/a)*log((cos(b05)-sin(a05))/(cos(b05)+sin(a05)));

                a06 = atan(sqrt((ob11-A(K))^2+(ob21-B(K))^2)/(c+(ob31+C(K))));
                b06 = atan((ob31-C(K))/sqrt((ob11-A(K))^2+(ob21-B(K))^2));
                to2 = -(1/a)*log((cos(b06)-sin(a06))/(cos(b06)+sin(a06)));

                L1l1(end+1,1) = Tn - (to1 - to2);   % 残差

                % 雅可比行
                dxto1 = (-1/a)/((cos(beta(n))-sin(alf(n)))*(cos(beta(n))+sin(alf(n)))) * ...
                    (-2*cos(alf(n))*cos(beta(n))*dxalf(n) - 2*sin(alf(n))*sin(beta(n))*dxbeta(n));
                dyto1 = (-1/a)/((cos(beta(n))-sin(alf(n)))*(cos(beta(n))+sin(alf(n)))) * ...
                    (-2*cos(alf(n))*cos(beta(n))*dyalf(n) - 2*sin(alf(n))*sin(beta(n))*dybeta(n));
                dzto1 = (-1/a)/((cos(beta(n))-sin(alf(n)))*(cos(beta(n))+sin(alf(n)))) * ...
                    (-2*cos(alf(n))*cos(beta(n))*dzalf(n) - 2*sin(alf(n))*sin(beta(n))*dzbeta(n));

                dxto2 = (-1/a)/((cos(beta(K))-sin(alf(K)))*(cos(beta(K))+sin(alf(K)))) * ...
                    (-2*cos(alf(K))*cos(beta(K))*dxalf(K) - 2*sin(alf(K))*sin(beta(K))*dxbeta(K));
                dyto2 = (-1/a)/((cos(beta(K))-sin(alf(K)))*(cos(beta(K))+sin(alf(K)))) * ...
                    (-2*cos(alf(K))*cos(beta(K))*dyalf(K) - 2*sin(alf(K))*sin(beta(K))*dybeta(K));
                dzto2 = (-1/a)/((cos(beta(K))-sin(alf(K)))*(cos(beta(K))+sin(alf(K)))) * ...
                    (-2*cos(alf(K))*cos(beta(K))*dzalf(K) - 2*sin(alf(K))*sin(beta(K))*dzbeta(K));

                JJ1(end+1,1) = dxto1 - dxto2;
                JJ2(end+1,1) = dyto1 - dyto2;
                JJ3(end+1,1) = dzto1 - dzto2;
            end
        end

        % 组合雅可比矩阵（6行3列）
        Jj1 = [JJ1, JJ2, JJ3];

        % 增量计算
        Js = pinv(Jj1' * inv(WW) * Jj1) * Jj1' * inv(WW) * L1l1;

        ob11 = ob11 + Js(1);
        ob21 = ob21 + Js(2);
        ob31 = ob31 + Js(3);

        dev = sqrt((Ob11-ob11)^2+(Ob21-ob21)^2+(Ob31-ob31)^2);
        Dev(xc) = dev;

        if xc > 10 || norm(Js) < 0.1
            break
        end
    end

    Dev

    % figure;
    % plot( Dev, '-r*');
    % xlabel('ID number of iterations'); ylabel('Localization error (m)');
    % 
    % figure;
    % plot3( X(1,:), X(2,:), X(3,:), '-r*'); hold on;
    % plot3( ob11, ob21,ob31, '-bd');
    % grid on;
    % legend('Actual initail position','Estimated initail position');
    % xlabel('X position (m)'); ylabel('Y position (m)'); zlabel('Z position (m)');




    % 最终初始位置估计
    ob11_final = ob11;
    ob21_final = ob21;
    ob31_final = ob31;

    % ---- 计算初始协方差 P00 ----
    % 使用最后一次迭代的雅可比 Jj1
    % ---- 计算初始协方差 P00 ----
    P_pos = pinv(Jj1' * inv(WW) * Jj1);  % 位置协方差 3x3
    % 若 P_pos 可能奇异，加正则化
    P_pos = (P_pos + P_pos')/2;
    [Vp, Dp] = eig(P_pos);
    dp = diag(Dp);
    if min(dp) < 1e-6
        dp = max(dp, 1e-6);
        P_pos = Vp * diag(dp) * Vp';
    end
    P_vel_ang = diag([(pi/2)^2,0.5^2,0.5^2,0.5^2,(pi/80)^2]);  % [phi, u, v, w, r] 的初始方差
    P00 = blkdiag(P_pos, P_vel_ang);
    P00 = (P00 + P00') / 2;
    epsilon = 1e-6;
    P00 = P00 + epsilon * eye(8);

    % ============================ UKF 初始化 ============================
    % ILS-UKF 初始状态
    uuux = [ob11_final; ob21_final; ob31_final; X(4,1);X(5,1);X(6,1);X(7,1);X(8,1)] + sqrtm(2*diag([0,0,0,(pi/2)^2,0.5^2,0.5^2,0.5^2,(pi/80)^2]))*randn(8,1);

    % 普通 UKF 初始状态（随机初始化）
    ux1  = X(:,1) + sqrtm(10*diag([20^2,20^2,20^2,(pi/2)^2,0.5^2,0.5^2,0.5^2,(pi/80)^2]))*randn(8,1);
    P01  = diag([20^2,20^2,20^2,(pi/2)^2,0.5^2,0.5^2,0.5^2,(pi/80)^2]) + epsilon*eye(8);

    % 存储结果
    XXXukf1 = zeros(8, N);
    TXukf1  = zeros(8, N);
    AEE1    = zeros(N, MC);
    TAEE1   = zeros(N, MC);
    VAEE1   = zeros(N, MC);
    VTAEE1  = zeros(N, MC);
    G1      = zeros(N, MC);
    VG1     = zeros(N, MC);

    % 用于 PCRLB 递推的初始 Fisher 信息矩阵
    J1 = inv(P00);

    % ============================ 主循环 ============================
    for k = 1:N
        Ob1 = X(1,k); Ob2 = X(2,k); Ob3 = X(3,k);

        % ---- 生成真实 TDoA 测量（带噪声）----
        tss1 = 2;
        ttsn = zeros(1,5);
        ttnn = zeros(1,5);
        ttns = zeros(1,5);
        for n = 1:5
            a00 = atan(sqrt((Ob1-A(n))^2+(Ob2-B(n))^2)/(c+(Ob3+C(n))));
            b00 = atan((Ob3-C(n))/sqrt((Ob1-A(n))^2+(Ob2-B(n))^2));
            tsn = tss1 + (-1/a)*log((cos(b00)-sin(a00))/(cos(b00)+sin(a00)));
            ttsn(n) = tsn;
            if n == 1
                tnn = tsn + 0.2;
                ttnn(n) = tnn;
            else
                for K = 1:n-1
                    a001 = atan(sqrt((A(K)-A(n))^2+(B(K)-B(n))^2)/(c+(C(K)+C(n))));
                    b001 = atan((C(K)-C(n))/sqrt((A(K)-A(n))^2+(B(K)-B(n))^2));
                    tkn = ttnn(K) + (-1/a)*log((cos(b001)-sin(a001))/(cos(b001)+sin(a001)));
                    if K == n-1
                        tnn = tkn + 0.2;
                        ttnn(n) = tnn;
                    end
                end
            end
            a002 = atan(sqrt((Ob1-A(n))^2+(Ob2-B(n))^2)/(c+(Ob3+C(n))));
            b002 = atan((Ob3-C(n))/sqrt((Ob1-A(n))^2+(Ob2-B(n))^2));
            tns = ttnn(n) + (-1/a)*log((cos(b002)-sin(a002))/(cos(b002)+sin(a002)));
            ttns(n) = tns;
        end
        % 构造测量向量 Z1 (10维)
        Tns = zeros(5,5);
        for n = 2:5
            for K = 1:n-1
                Tns(n,K) = ttsn(n) - ttsn(K) + sqrt(2*mea)*randn(1);
            end
        end
        Z1(:,k) = [Tns(2,1); Tns(3,1); Tns(3,2); Tns(4,1); Tns(4,2); Tns(4,3); Tns(5,1); Tns(5,2); Tns(5,3); Tns(5,4)];

        % ---- ILS-UKF 一步递推 ----
        [XXXukf1(:,k), P00] = ukf_r(f, uuux, P00, Z1(:,k), Q, R, A, B, C);
        uuux = XXXukf1(:,k);

        % ---- 普通 UKF 一步递推 ----
        [TXukf1(:,k), P01] = ukf_r(f, ux1, P01, Z1(:,k), Q, R, A, B, C);
        ux1 = TXukf1(:,k);

        % 计算 RMSE
        AEE1(k,kk)   = sqrt((X(1,k)-XXXukf1(1,k))^2 + (X(2,k)-XXXukf1(2,k))^2 + (X(3,k)-XXXukf1(3,k))^2);
        TAEE1(k,kk)  = sqrt((X(1,k)-TXukf1(1,k))^2  + (X(2,k)-TXukf1(2,k))^2  + (X(3,k)-TXukf1(3,k))^2);
        VAEE1(k,kk)  = sqrt((X(5,k)-XXXukf1(5,k))^2 + (X(6,k)-XXXukf1(6,k))^2 + (X(7,k)-XXXukf1(7,k))^2);
        VTAEE1(k,kk) = sqrt((X(5,k)-TXukf1(5,k))^2  + (X(6,k)-TXukf1(6,k))^2  + (X(7,k)-TXukf1(7,k))^2);

        % ---- PCRLB 计算 ----
        H = numerical_jacobian(@(x) f(x), X(:,k));
        [dZ_dOb11, dZ_dOb21, dZ_dOb31] = calculate_derivatives(A, B, C, Ob1, Ob2, Ob3, a, c);

        F31 = [dZ_dOb11; dZ_dOb21; dZ_dOb31]';
        J1J = zeros(4,4); J2J = zeros(4,4); J3J = zeros(4,4);
        for k1 = 2:5
            for kk1 = 1:k1-1
                J1J(k1-1,kk1) = F31(k1,1) - F31(kk1,1);
                J2J(k1-1,kk1) = F31(k1,2) - F31(kk1,2);
                J3J(k1-1,kk1) = F31(k1,3) - F31(kk1,3);
            end
        end

        % 构建测量雅可比 F (10x8)
        F = zeros(10,8);
        idx = 1;
        for i = 2:5
            for j = 1:i-1
                F(idx,1) = J1J(i-1,j);
                F(idx,2) = J2J(i-1,j);
                F(idx,3) = J3J(i-1,j);
                idx = idx + 1;
            end
        end

        % Fisher 信息矩阵递推
        d11 = H' * inv(Q) * H;
        d12 = -H' * inv(Q);
        d22 = inv(Q) + F' * inv(R) * F;

        J1 = d22 - d12' * inv(d11 + J1) * d12;
        % 对称化与正则化 (FIX)
        J1 = (J1 + J1') / 2;
        [V, D] = eig(J1);
        D = max(D, 1e-8);   % 保证正定
        J1 = V * D * V';

        Bound_CRLB = inv(J1);
        G1(k,kk)  = sqrt(Bound_CRLB(1,1) + Bound_CRLB(2,2) + Bound_CRLB(3,3));
        VG1(k,kk) = sqrt(Bound_CRLB(5,5) + Bound_CRLB(6,6) + Bound_CRLB(7,7));
    end

    AllM(:,:,kk)   = XXXukf1;
    AllM1(:,:,kk)  = X;
    AllM11(:,:,kk) = TXukf1;
end

% 蒙特卡洛平均
XXXukf = mean(AllM, 3);
X1     = mean(AllM1, 3);
UXXukf = mean(AllM11, 3);

AEE   = mean(AEE1, 2);
TAEE  = mean(TAEE1, 2);
G     = mean(G1, 2);
VAEE  = mean(VAEE1, 2);
VTAEE = mean(VTAEE1, 2);
VG    = mean(VG1, 2);

% 绘图
figure;
t = 1:N;
plot3( X1(1,t), X1(2,t), X1(3,t), '-r*'); hold on;
plot3( UXXukf(1,t), UXXukf(2,t), UXXukf(3,t), '-bd');
plot3( XXXukf(1,t), XXXukf(2,t), XXXukf(3,t), '-gs');
grid on;
legend('Actual position','UKF','WLS-UKF in this paper');
xlabel('X position (m)'); ylabel('Y position (m)'); zlabel('Z position (m)');

figure;
plot(AEE, '-gs'); hold on;
plot(G, '-r+');
plot(TAEE, '-bd');
grid on;
legend('ISL-UKF','PCRLB','UKF');
xlabel('Rounds of tracking'); ylabel('Tracking error (m)');

figure;
plot(VAEE, '-gs'); hold on;
plot(VG, '-r+');
plot(VTAEE, '-bd');
grid on;
legend('ISL-UKF','PCRLB','UKF');
xlabel('Rounds of tracking'); ylabel('Velocity error (m)');

fprintf('Iter %d: pos error = %.2f m, Js norm = %.2e\n', xc, dev, norm(Js));

end

% ============================ 子函数 ============================

function [X, P] = ukf_r(ffun, X, P, Z1, Q, R, A, B, C)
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
[Zpre, Z1_1, Pzz, Z2] = utt(Xsigmaset, Wm, Wc, m, R, A, B, C);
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

function [Xmeans, Xsigma_pre, P, Xdiv] = utt(X1, Wm, Wc, n, COV, A, B, C)
LL = size(X1,2);
hfun = zeros(10, LL);
a = 0.017; b = 1473; c = 2*b/a;

for k = 1:LL
    d1 = zeros(1,5);
    for i = 1:5
        aa1 = atan( sqrt((X1(1,k)-A(i))^2 + (X1(2,k)-B(i))^2) / (c + (X1(3,k)+C(i))) );
        bb1 = atan( (X1(3,k)-C(i)) / sqrt((X1(1,k)-A(i))^2 + (X1(2,k)-B(i))^2) );
        d1(i) = -(1/a)*log((cos(bb1)-sin(aa1))/(cos(bb1)+sin(aa1)));
        % d1(i) = -(1/a)*( log((1+sin(bb1-aa1))/cos(bb1-aa1)) - log((1+sin(bb1+aa1))/cos(bb1+aa1)) );
    end
    hfun(:,k) = [ d1(2)-d1(1); d1(3)-d1(1); d1(3)-d1(2);
        d1(4)-d1(1); d1(4)-d1(2); d1(4)-d1(3);
        d1(5)-d1(1); d1(5)-d1(2); d1(5)-d1(3); d1(5)-d1(4) ];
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

function JQ = numerical_jacobian(func, x)
n = length(x);
JQ = zeros(n, n);
h = 1e-8;
for i = 1:n
    x_plus = x;  x_plus(i) = x_plus(i) + h;
    x_minus = x; x_minus(i) = x_minus(i) - h;
    JQ(:, i) = (func(x_plus) - func(x_minus)) / (2*h);
end
end

function [dZ_dOb11, dZ_dOb21, dZ_dOb31] = calculate_derivatives(A, B, C, Ob11, Ob21, Ob31, a, c)
syms x y z
dZ_dOb11 = zeros(1,5);
dZ_dOb21 = zeros(1,5);
dZ_dOb31 = zeros(1,5);
for n = 1:5
    a0 = atan( sqrt((x-A(n))^2+(y-B(n))^2) / (c+(z+C(n))) );
    b0 = atan( (z-C(n)) / sqrt((x-A(n))^2+(y-B(n))^2) );
    Z = (-1/a)*log((cos(b0)-sin(a0))/(cos(b0)+sin(a0)));
    dZ_dOb11(n) = double(subs(diff(Z,x), [x,y,z], [Ob11,Ob21,Ob31]));
    dZ_dOb21(n) = double(subs(diff(Z,y), [x,y,z], [Ob11,Ob21,Ob31]));
    dZ_dOb31(n) = double(subs(diff(Z,z), [x,y,z], [Ob11,Ob21,Ob31]));
end
end