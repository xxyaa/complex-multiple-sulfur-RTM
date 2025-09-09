% MAIN  Run diagenesis model with isotopes and metabolic micro fractionation
clearvars; close all; clc;

% 加入路径（确保当前目录下有所有 m 文件）
addpath(genpath(pwd));

% 初始化参数
p = parameters();

% 空间离散
Nz = p.domain.Nz;
z  = linspace(0, p.domain.zmax, Nz)';

% 物种名称
names = species_names();
nv = numel(names);

% 初始条件
Y0 = zeros(Nz*nv,1);
for i = 1:Nz
    s = struct();
    % 初始边界条件（硫酸盐设定为海水值，按同位素分拆）
    s.SO4_32 = p.boundary.SO4_sw * (1 - p.iso.S34_frac);
    s.SO4_34 = p.boundary.SO4_sw * p.iso.S34_frac;

    % 其他硫物种初始化为零
    s.HS_32 = 0; s.HS_34 = 0;
    s.S0_32 = 0; s.S0_34 = 0;

    % 固相初始化
    s.FeS  = 0; 
    s.FeS2 = 0;
    s.Sorg = p.default.Sorg0;
    s.FeOx = p.default.FeOx0;
    s.Corg = p.default.Corg0;
    s.Ac   = p.default.Ac0;

    % 打包到状态向量
    Y0((i-1)*nv + (1:nv)) = pack_state_vector(s, names);
end

% 时间积分
tspan = [0 p.time.t_end];
opts = odeset('RelTol',1e-6, 'AbsTol',1e-9);

fprintf('Start integration...\n');
[t, Y] = ode15s(@(t,y) mass_balance_rhs(t,y,p), tspan, Y0, opts);
fprintf('Integration done.\n');


% 提取最终结果
Yend = Y(end,:)'; 
S = reshape(Yend, nv, Nz)';

% 绘图 —— 硫酸盐和硫化氢的同位素剖面
figure;
subplot(1,2,1);
plot(S(:,strcmp(names,'SO4_32')), z, 'b', ...
     S(:,strcmp(names,'SO4_34')), z, 'r');
set(gca,'YDir','reverse');
xlabel('[SO_4] (mol m^{-3})'); ylabel('Depth (m)');
legend('^{32}SO_4','^{34}SO_4');

subplot(1,2,2);
plot(S(:,strcmp(names,'HS_32')), z, 'b', ...
     S(:,strcmp(names,'HS_34')), z, 'r');
set(gca,'YDir','reverse');
xlabel('[HS^-] (mol m^{-3})'); ylabel('Depth (m)');
legend('^{32}HS^-','^{34}HS^-');

sgtitle('Final isotope profiles');

% 保存结果
save('diagenesis_results.mat','t','Y','p','z','names');
