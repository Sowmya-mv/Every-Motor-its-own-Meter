function R = MotorSense_Pumps()
%MOTORSENSE_PUMPS  MotorSense on pumps, with real public data. Runs in plain MATLAB (no toolbox).
%
%  Part 1  Solar pump (PM-KUSUM type), IPMSM-2 motor (0.8 kW, 1 HP class), sensorless drive.
%          Conventional controller (Id* = 0) vs MotorSense (MTPA + minimum-loss Id*), same PV array,
%          same pump, same sun. Sun: seasonal PV yield for Coimbatore (NASA POWER based, profilesolar.com).
%          Motor loss model = the steady state of the Simulink plant in MotorSense_IPMSM_v2.m.
%  Part 2  Grid farm pump (5 HP induction motor): energy per hectare, before and after, from
%          BEE/EESL field data (AgDSM).
%  Part 3  Real SME audit data: Rama Agro Industries, Indore (BEE baseline energy audit, 2015) and
%          three measured transfer pumps in a Surat textile unit (ICAER 2013). What MotorSense reads
%          from V and I, and what it is worth.
%
%  Every input that comes from a published source is marked [S#]; sources are listed at the end.
%  MotorSense - "Every Motor, Its Own Meter" - Sowmya S, IIT Madras.

fprintf('\n=== MotorSense on pumps: real-data calculations ===\n');
R.solar = solar_pump();
R.farm  = farm_grid_pump();
R.sme   = sme_audits();
print_sources();
end

%% =============================================================================================
%% Part 1: solar pump with the IPMSM-2 motor
%% =============================================================================================
function S = solar_pump()
p = ipmsm2();
Tr = p.Tr; Wr = p.Wr;
% check: the steady-state model reproduces the dynamic Simulink result at full load, rated speed
[LA, ~] = motor_loss(Wr, Tr, 0, p); [LD, idD] = motor_loss(Wr, Tr, 1, p);
fprintf('\nPart 1. Solar pump, IPMSM-2 motor\n');
fprintf('  Check vs Simulink (full load, 1000 rpm): loss Id*=0 %.1f W (Simulink 233.4), MTPA-ME %.1f W (Simulink 194.9), Id = %.2f A\n', LA, LD, idD);

% PV array and pump, MNRE-style 1 HP submersible set [S5]
Wp = 1200;              % PV array, Wp [S5]
eta_drv = 0.97;         % pump controller (inverter + MPPT) efficiency, assumption
Hs = 12; H0 = 26;       % static head and shut-off head at rated speed (m), assumption
Hr = 20; eta_p = 0.50;  % duty head (m) and pump efficiency at the duty point, assumption
Qr = eta_p*Tr*Wr/(1000*9.81*Hr);          % rated flow (m3/s)
s0 = sqrt(Hs/H0);                         % speed below which the pump cannot lift water
% seasonal PV yield, Coimbatore (kWh per kWp per day) [S6]
seas = {'Dec-Feb (winter)', 'Mar-May (spring)', 'Jun-Aug (summer)', 'Sep-Nov (autumn)'};
Y = [5.61 6.32 4.76 4.37];
t = 6:1/60:18;                            % one-minute steps, 06:00-18:00
names = {'Conventional (Id* = 0)', 'MotorSense (MTPA + min loss)'};
fprintf('  PV %d Wp, pump duty %.0f m at %.1f m3/h, static head %.0f m\n', Wp, Hr, Qr*3600, Hs);
fprintf('  %-18s %12s %12s %8s %10s %10s\n', 'Season', 'Water A m3', 'Water B m3', 'Gain', 'Hours A', 'Hours B');
W = zeros(2, 4); Hh = zeros(2, 4); Lsum = zeros(2, 4);
for k = 1:4
    Ppk = Wp*Y(k)/1000*pi/24*1000;        % half-sine peak (W) so that the day integrates to Y
    Ppv = Ppk*sin(pi*(t - 6)/12);
    for m = 0:1
        q = zeros(size(t)); loss = zeros(size(t));
        for i = 1:numel(t)
            [s, loss(i)] = operating_speed(eta_drv*Ppv(i), m, p);
            if s > s0, q(i) = Qr*sqrt((s^2 - s0^2)/(1 - s0^2)); end
        end
        W(m+1, k) = trapz(t*3600, q);                  % m3 per day
        Hh(m+1, k) = sum(q > 0)/60;                    % pumping hours per day
        Lsum(m+1, k) = trapz(t, loss)/1000;            % motor loss kWh per day
    end
    fprintf('  %-18s %12.1f %12.1f %+7.1f%% %10.2f %10.2f\n', seas{k}, W(1,k), W(2,k), 100*(W(2,k)/W(1,k) - 1), Hh(1,k), Hh(2,k));
end
days = [90 92 92 91];
S.year_A = W(1,:)*days'; S.year_B = W(2,:)*days';
S.gain_pct = 100*(S.year_B/S.year_A - 1);
S.loss_kwh_A = Lsum(1,:)*days'; S.loss_kwh_B = Lsum(2,:)*days';
depth = 0.5;                               % vegetables, 500 mm irrigation per season [S7]
S.ha_A = S.year_A/(depth*1e4); S.ha_B = S.year_B/(depth*1e4);
fprintf('  Year: %.0f m3 -> %.0f m3 (+%.1f%%). Motor loss %.0f -> %.0f kWh/yr\n', S.year_A, S.year_B, S.gain_pct, S.loss_kwh_A, S.loss_kwh_B);
fprintf('  Irrigation at 500 mm per crop: %.2f -> %.2f hectare-crops per year (+%.0f m3 = water for %.2f ha more)\n', ...
    S.ha_A, S.ha_B, S.year_B - S.year_A, S.ha_B - S.ha_A);
% same water with a smaller array: find Wp for MotorSense that matches conventional water (spring day)
t5 = 6:5/60:18;                           % 5-minute steps are enough for this search
VA5 = water_day(Wp, Y, days, t5, eta_drv, 0, p, Qr, s0);
Wp_eq = fzero_bisect(@(w) water_day(w, Y, days, t5, eta_drv, 1, p, Qr, s0) - VA5, 0.8*Wp, Wp);
S.Wp_eq = Wp_eq;
fprintf('  Same yearly water with MotorSense needs %.0f Wp instead of %d Wp (%.0f Wp less PV per pump)\n', Wp_eq, Wp, Wp - Wp_eq);
S.W = W; S.Hh = Hh; S.Y = Y; S.Qr = Qr; S.Wp = Wp; S.seasons = seas;
% hourly curve for the spring day (for the plot)
k = 2; Ppk = Wp*Y(k)/1000*pi/24*1000; Ppv = Ppk*sin(pi*(t - 6)/12); S.t = t; S.Ppv = Ppv;
for m = 0:1
    for i = 1:numel(t)
        [s, ~] = operating_speed(eta_drv*Ppv(i), m, p); S.q(m+1, i) = 0;
        if s > s0, S.q(m+1, i) = 3600*Qr*sqrt((s^2 - s0^2)/(1 - s0^2)); end
    end
end
try
    f = figure('Color', 'w', 'Position', [60 60 1200 420]);
    subplot(1,2,1); plot(t, S.q(1,:), 'Color', [0.37 0.45 0.44], 'LineWidth', 2); hold on; plot(t, S.q(2,:), 'Color', [0.12 0.54 0.39], 'LineWidth', 2);
    grid on; xlabel('hour of day'); ylabel('water flow (m^3/h)'); title('Spring day, Coimbatore, 1.2 kWp solar pump');
    legend(names, 'Location', 'south');
    subplot(1,2,2); b = bar(W'); set(b(1), 'FaceColor', [0.37 0.45 0.44]); set(b(2), 'FaceColor', [0.12 0.54 0.39]);
    set(gca, 'XTickLabel', {'Dec-Feb', 'Mar-May', 'Jun-Aug', 'Sep-Nov'}); grid on; ylabel('water per day (m^3)');
    title('Water per day by season'); legend(names, 'Location', 'north');
    print(f, 'MotorSense_solar_pump.png', '-dpng', '-r150');
catch err, fprintf('  (figure skipped: %s)\n', err.message); end
end

function V = water_day(Wp, Y, days, t, eta_drv, m, p, Qr, s0)
V = 0;
for k = 1:4
    Ppv = Wp*Y(k)/1000*pi/24*1000*sin(pi*(t - 6)/12); q = zeros(size(t));
    for i = 1:numel(t)
        [s, ~] = operating_speed(eta_drv*Ppv(i), m, p);
        if s > s0, q(i) = Qr*sqrt((s^2 - s0^2)/(1 - s0^2)); end
    end
    V = V + days(k)*trapz(t*3600, q);
end
end

function x = fzero_bisect(fun, a, b)
fa = fun(a);
for it = 1:14
    x = 0.5*(a + b); fx = fun(x);
    if sign(fx) == sign(fa), a = x; fa = fx; else, b = x; end
end
end

function [s, loss] = operating_speed(Pav, mode, p)
% speed (per unit of rated) at which the motor input equals the available PV power;
% pump torque follows the affinity law T = Tr s^2; speed capped at rated (surplus PV unused)
Pin = @(s) s^3*p.Tr*p.Wr + motor_loss(s*p.Wr, p.Tr*s^2, mode, p);
if Pav <= Pin(0.05), s = 0; loss = 0; return; end
if Pav >= Pin(1), s = 1; loss = motor_loss(p.Wr, p.Tr, mode, p); return; end
a = 0.05; b = 1;
for it = 1:25
    s = 0.5*(a + b);
    if Pin(s) < Pav, a = s; else, b = s; end
end
loss = motor_loss(s*p.Wr, p.Tr*s^2, mode, p);
end

function [L, id] = motor_loss(wm, TL, mode, p)
% steady state of the Simulink plant: copper + iron (Rc) + stray + friction
Te = TL + p.B*wm; we = p.pp*wm;
if mode == 0
    id = 0;
else
    id = golden(@(x) eloss(x, Te, we, p), -2*p.Ir, 0);
end
iq = Te/(1.5*p.pp*(p.lm + (p.Ld - p.Lq)*id));
L = eloss(id, Te, we, p) + p.ks*p.Tr*p.Wr*(Te/p.Tr)^2 + p.B*wm^2;
end

function P = eloss(id, Te, we, p)
iq = Te/(1.5*p.pp*(p.lm + (p.Ld - p.Lq)*id));
P = 1.5*p.R*(id^2 + iq^2) + 1.5*we^2*((p.Ld*id + p.lm)^2 + (p.Lq*iq)^2)/p.Rc;
end

function x = golden(f, a, b)
g = (sqrt(5) - 1)/2; c = b - g*(b - a); d = a + g*(b - a);
for it = 1:30
    if f(c) < f(d), b = d; else, a = c; end
    c = b - g*(b - a); d = a + g*(b - a);
end
x = 0.5*(a + b);
end

function p = ipmsm2()
% IPMSM-2: same motor parameters as MotorSense_IPMSM_v2.m
p.R = 0.75; p.Ld = 3.5e-3; p.Lq = 9.8e-3; p.lm = 0.142; p.pp = 3; p.B = 0.002;
p.Tr = 7.7; p.Wr = 1000*2*pi/60; p.ks = 0.005;
p.Rc = 1.5*(p.lm*p.pp*p.Wr)^2/(0.025*p.Tr*p.Wr);
p.Ir = p.Tr/(1.5*p.pp*p.lm);
end

%% =============================================================================================
%% Part 2: grid-connected farm pump (5 HP induction motor), energy per hectare
%% =============================================================================================
function F = farm_grid_pump()
fprintf('\nPart 2. Grid farm pump, 5 HP induction motor, per hectare\n');
depth = 0.5;           % irrigation per crop, vegetables 500 mm [S7]
head = 30;             % total head for a bore-well pump (m), assumption
eta_old = 0.276;       % average measured wire-to-water efficiency, Kerala field study [S3]
saving = 0.37;         % energy saving achieved on 590 replaced pumps, HESCOM AgDSM [S1]
tariff = 6.0;          % Rs/kWh, cost of supply to the DISCOM (subsidised to the farmer), assumption
co2 = 0.71;            % kg CO2 per kWh, CEA [S8]
Vha = depth*1e4;                                   % m3 per hectare per crop
Ehyd = 1000*9.81*head*Vha/3.6e6;                   % hydraulic energy, kWh/ha
F.kwh_old = Ehyd/eta_old; F.kwh_new = F.kwh_old*(1 - saving);
F.eta_new = Ehyd/F.kwh_new;
F.kwh_saved = F.kwh_old - F.kwh_new; F.rs_saved = F.kwh_saved*tariff; F.co2_saved = F.kwh_saved*co2;
fprintf('  Water %.0f m3/ha at %d m head: hydraulic energy %.0f kWh/ha\n', Vha, head, Ehyd);
fprintf('  Today (efficiency %.1f%%): %.0f kWh/ha.  After fix found by MotorSense (-%.0f%%, efficiency %.1f%%): %.0f kWh/ha\n', ...
    100*eta_old, F.kwh_old, 100*saving, 100*F.eta_new, F.kwh_new);
fprintf('  Saved per hectare-crop: %.0f kWh, Rs %.0f of supply cost, %.0f kg CO2\n', F.kwh_saved, F.rs_saved, F.co2_saved);
% national frame [S2][S4]
F.pumps = 21e6; F.twh = 187;
fprintf('  India: %.0f million grid pumps use %.0f TWh/yr; finding the worst 10%% and fixing them at -37%%\n', F.pumps/1e6, F.twh);
fprintf('  (assuming they use 15%% of the energy) saves %.1f TWh/yr\n', F.twh*0.15*saving);
end

%% =============================================================================================
%% Part 3: real SME audit data
%% =============================================================================================
function A = sme_audits()
fprintf('\nPart 3a. Rama Agro Industries, Indore - BEE baseline energy audit [S9]\n');
nm = {'Raw-material counter motor', 'Finished-material counter motor', 'Roll motor', 'Polisher motor', 'FD fan (dryer)'};
hp = [20 20 15 20 7.5]; kw = [7.89 10.8 6.91 9.54 4.12];
load = kw./(hp*0.746*1/0.88);      % input-based load estimate, assuming 88 % motor efficiency
fprintf('  %-34s %6s %10s %12s %s\n', 'Motor', 'HP', 'kW in', 'Load (est.)', 'MotorSense flag');
for i = 1:numel(hp)
    fl = 'ok'; if load(i) < 0.6, fl = 'oversized: right-size or star connection'; elseif load(i) < 0.75, fl = 'part load: flux optimisation'; end
    fprintf('  %-34s %6.1f %10.2f %11.0f%%  %s\n', nm{i}, hp(i), kw(i), 100*load(i), fl);
end
A.rama_load = load;
A.rama_rated_kw = 82.06; A.rama_drawn_kw = 56.87;
fprintf('  Plant: %.2f kW of motors draw %.2f kW (%.0f%%). Audit fix (EE motors + VFD): 22,522 kWh/yr, Rs 1.41 lakh/yr, payback 2.96 yr\n', ...
    A.rama_rated_kw, A.rama_drawn_kw, 100*A.rama_drawn_kw/A.rama_rated_kw);
fprintf('  The audit measured this on one day. MotorSense reads the same loading continuously from V and I.\n');

fprintf('\nPart 3b. Three 10 HP transfer pumps, textile unit, Surat - measured [S10]\n');
Q = [48 38 25]; H = [24 24 24]; Pin = [9.8 7.2 7.1]; etam = 0.8;
Phyd = 1000*9.81*(Q/3600).*H/1000;
eta_all = Phyd./Pin; eta_pump = Phyd./(Pin*etam);
for i = 1:3
    fprintf('  Pump %d: %2d m3/h at %d m, input %.1f kW -> hydraulic %.2f kW, pump %.1f%%, wire-to-water %.1f%%\n', ...
        i, Q(i), H(i), Pin(i), Phyd(i), 100*eta_pump(i), 100*eta_all(i));
end
A.surat_eta = eta_all;
A.surat_kwh = 53152; A.surat_rs = 292332; A.surat_inv = 35000;
fprintf('  Audit fix (one right-sized pump): %d kWh/yr, Rs %.2f lakh/yr for Rs %d -> payback %.1f months\n', ...
    A.surat_kwh, A.surat_rs/1e5, A.surat_inv, 12*A.surat_inv/A.surat_rs);
fprintf('  MotorSense estimates shaft power from V and I and, with the pump''s catalogue curve, the flow:\n');
fprintf('  pump 3 delivers %.0f%% of pump 1''s water for %.0f%% of its power - flagged without a flow meter.\n', ...
    100*Q(3)/Q(1), 100*Pin(3)/Pin(1));
end

function print_sources()
fprintf('\nSources\n');
fprintf('  [S1] IEA policy database, "Agricultural Demand Side Management (AgDSM) Programme": 37%% saving on 590 replaced pumps (HESCOM).\n');
fprintf('  [S2] PeerJ 2023 (article 14815): about 21 million grid pumps in India use about 187 billion kWh a year.\n');
fprintf('  [S3] Energy Management Centre Kerala, agricultural pump-set study: average measured efficiency 27.6%%.\n');
fprintf('  [S4] BEE AgDSM presentation (2011): old pump sets 20-35%% efficient, average 5 HP.\n');
fprintf('  [S5] MNRE indicative specifications (Vikaspedia): solar pump models from 1,200 Wp.\n');
fprintf('  [S6] profilesolar.com, Coimbatore (NASA POWER based): 4.37-6.32 kWh per kWp per day by season.\n');
fprintf('  [S7] FAO indicative crop water needs (EEA): open-field vegetables about 500 mm per season.\n');
fprintf('  [S8] CEA CO2 Baseline Database: 0.71 kg CO2 per kWh.\n');
fprintf('  [S9] BEE, Baseline Energy Audit Report, Rama Agro Industries, Indore food cluster (DESL, 2015).\n');
fprintf('  [S10] Vyas & Bhale, ICAER 2013: measured transfer pumps in Surat textile industries.\n');
end
