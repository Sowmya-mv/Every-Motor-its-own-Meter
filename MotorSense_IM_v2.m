function R = MotorSense_IM_v2(mode)
%MOTORSENSE_IM_SIMULINK  Induction motor (V/f drive): WITHOUT vs WITH the MotorSense observer.
%
%   R = MotorSense_IM_v2            builds MotorSense_IM_model_v2.slx, simulates it, plots
%   R = MotorSense_IM_v2('script')  runs the identical block code as a MATLAB loop
%
%   Motor: 4-pole induction motor, 2,055 N m / 150 rad/s (parameters of MM_Assign_4_1),
%   winding rewound (stator resistance 20 % above nameplate), V/f drive, average inverter.
%
%   Two rows receive the same speed reference and load (20 % -> 50 % -> 100 %):
%     Row A  without observer : V/f at rated flux. The plant manager sees only kWh.
%     Row B  with MotorSense  : MotorSense observer (adaptive full-order observer + adaptive ESO)
%                               estimates speed, load torque and losses from V and I only, then
%                               lowers the flux ratio at light load and compensates the slip.
%   Each row is a subsystem of named MATLAB Function blocks:
%     Speed and load profile -> (Slip compensation) -> V/f modulator -> Inverter + IM + load
%     -> MotorSense observer -> (one-step delay) -> flux ratio and slip back to the drive.
%   Top-level scopes overlay rows A and B: loss, efficiency, input power, flux ratio, speed,
%   load torque true vs observer. A table and a comparison figure follow the run.
%
%   MotorSense - "Every Motor, Its Own Meter" - Sowmya S, IIT Madras.

if nargin < 1 || isempty(mode)
    if exist('new_system', 'file') || exist('new_system', 'builtin'), mode = 'simulink'; else, mode = 'script'; end
end
p = im_params();
Ts = p(17); Tend = 8.5; dec = round(1e-3/Ts);
rows = {'A', 'without observer (V-f, rated flux)', 0; 'B', 'with MotorSense observer', 1};
fprintf('MotorSense IM: %s mode\n', mode);
if strcmpi(mode, 'simulink')
    L = run_simulink(p, rows, Ts, Tend, dec);
else
    for r = 1:2, L{r} = run_script(p, rows{r, 3}, Ts, Tend, dec); end
end
R = compare(L, rows);
end

%% ============================================================================================
function p = im_params()
Rs = 1.8; Rr = 1.05; Lls = 20.69e-3; Llr = 20.69e-3; Lm = 1.04; J = 5.8; B = 0.06; pp = 2; Vdc = 5389*2;
T_rated = 2055; W_rated = 150; Ls = Lm + Lls;
Pfe_rated = 0.018*T_rated*W_rated;               % iron loss 1.8 % of rated power at rated flux
psim_rated = 0.9*Vdc/2/(2*pi*50)*Lm/Ls;
Rs_true = 1.20*Rs;                               % rewound winding (plant)
Rs_obs = 1.02*Rs_true;                           % observer: Rs from a commissioning DC test
p = zeros(57, 1);
p(1:18) = [Rs_true Rr Lls Llr Lm J B pp Vdc T_rated W_rated Pfe_rated psim_rated 0.009 Rs_obs 39 50e-6 1];
ld = 0:0.1:1.2;                                   % load fraction
p(19:31) = ld;
for i = 1:13                                     % loss-minimising flux ratio from the steady-state
    p(31+i) = im_ss_opt_flux(p, 100, ld(i)*T_rated);   % equivalent circuit, at 100 rad/s
    p(44+i) = im_ss_opt_flux(p, 150, ld(i)*T_rated);   % and at 150 rad/s
end
end

function k_best = im_ss_opt_flux(p, wm, TL)
best = inf; k_best = 1;
for k = 0.5:0.02:1.0
    [Pl, ok] = im_ss_loss(p, wm, TL, k);
    if ok && Pl < best, best = Pl; k_best = k; end
end
end

function [Ploss, ok, Pin] = im_ss_loss(p, wm, TL, k)
% steady-state equivalent circuit, same motor, slip-compensated to speed wm, V/f scale k
Rs = p(1); Rr = p(2); Lls = p(3); Llr = p(4); Lm = p(5); B = p(7); pp = p(8); Vdc = p(9);
Tneed = TL + B*wm; lo = 0; hi = 40; ok = false; Ploss = inf; Pin = NaN;
for it = 1:60
    wsl = 0.5*(lo + hi);
    Te = im_ss_point(p, wm, wsl, k);
    if Te < Tneed, lo = wsl; else, hi = wsl; end
end
[Te, Is, Ir, Im, we] = im_ss_point(p, wm, wsl, k);
if abs(Te - Tneed) > 0.01*max(Tneed, 1), return; end
ok = true;
Pfe = im_core_loss(p, we/(2*pi), Lm*abs(Im));
Ploss = 1.5*Rs*abs(Is)^2 + 1.5*Rr*abs(Ir)^2 + Pfe + B*wm^2 + p(14)*p(10)*p(11)*(TL/p(10))^2;
Pin = TL*wm + Ploss;
end

function [Te, Is, Ir, Im, we] = im_ss_point(p, wm, wsl, k)
Rs = p(1); Rr = p(2); Lls = p(3); Llr = p(4); Lm = p(5); pp = p(8); Vdc = p(9);
we = pp*wm + wsl; f = we/(2*pi);
V = min(max(0.9*f/50, 0.05), 0.9)*k*Vdc/2;
Zs = Rs + 1i*we*Lls; Zm = 1i*we*Lm; Zr = Rr*we/max(wsl, 1e-6) + 1i*we*Llr;
Is = V/(Zs + Zm*Zr/(Zm + Zr)); Ir = -Is*Zm/(Zm + Zr); Im = Is + Ir;
Te = 1.5*pp*abs(Ir)^2*Rr/max(wsl, 1e-6);
end

function P = im_core_loss(p, f, psim)
fr = max(f, 0)/50; br = psim/p(13);
P = p(12)*(0.6*fr + 0.4*fr^2)*br^2;
end

%% ============================================================================================
function L = run_script(p, on, Ts, Tend, dec)
N = round(Tend/Ts); L = zeros(floor(N/dec), 12); li = 0;
k_d = 1; slip_d = 0; o = zeros(1, 8);
for k = 1:N
    t = (k-1)*Ts;
    [w_ref, lvl] = speed_load_profile(t);
    if on, w_cmd = slip_compensation(t, w_ref, slip_d, p); else, w_cmd = w_ref; end
    [vab, we_cmd, kphi] = vf_modulator(t, w_cmd, k_d, on, p);
    [meas, wm, TL, Ploss, Pin, Pout] = im_plant(t, vab, we_cmd, lvl, p);
    if on
        [o(1), o(2), o(3), o(4), o(5), o(6), o(7), o(8)] = motorsense_im_observer(t, meas, we_cmd, p);
        k_d = o(6); slip_d = o(7);
    end
    if mod(k, dec) == 0
        li = li + 1; L(li, :) = [t, wm, TL, Ploss, Pin, Pout, kphi, o(1), o(2), o(3), o(8), o(4)];
    end
end
L = L(1:li, :);
end

%% ============================================================================================
function L = run_simulink(p, rows, Ts, Tend, dec)
mdl = 'MotorSense_IM_model_v2';
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
new_system(mdl);
set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', num2str(Ts), 'StopTime', num2str(Tend), ...
    'SaveOutput', 'off', 'SaveTime', 'off', 'SignalLogging', 'off', 'ReturnWorkspaceOutputs', 'on');
src = fileread([mfilename('fullpath') '.m']);
for r = 1:2
    sub = sprintf('%s/Row %s: %s', mdl, rows{r, 1}, rows{r, 2});
    y0 = 60 + (r - 1)*200;
    add_block('built-in/Subsystem', sub, 'Position', [100 y0 380 y0+140]);
    build_row(sub, src, p, Ts, rows{r, 3});
end
% row outports: 1 wm 2 TL 3 Ploss 4 Pin 5 Pout 6 flux ratio 7 wm_hat 8 Te_hat 9 TL_hat 10 TL_fixed_ESO 11 Ploss_hat
A = sprintf('Row A: %s', rows{1, 2}); B = sprintf('Row B: %s', rows{2, 2});
sc = {'Scope: motor loss (W) - A vs B', {[A '/3'], [B '/3']}; 'Scope: input power (W) - A vs B', {[A '/4'], [B '/4']}; ...
      'Scope: flux ratio - A vs B', {[A '/6'], [B '/6']}; 'Scope: speed (rad per s) - A, B, observer', {[A '/1'], [B '/1'], [B '/7']}; ...
      'Scope: load torque (N m) - true, adaptive ESO, fixed-gain ESO', {[B '/2'], [B '/9'], [B '/10']}; ...
      'Scope: loss (W) - true vs MotorSense estimate', {[B '/3'], [B '/11']}};
for s = 1:size(sc, 1)
    y0 = 40 + (s - 1)*100; n = numel(sc{s, 2}); mx = sprintf('Mux %d', s);
    add_block('simulink/Signal Routing/Mux', [mdl '/' mx], 'Inputs', num2str(n), 'Position', [540 y0 545 y0+70]);
    add_block('simulink/Sinks/Scope', [mdl '/' sc{s, 1}], 'Position', [600 y0+15 640 y0+55]);
    for j = 1:n, add_line(mdl, sc{s, 2}{j}, sprintf('%s/%d', mx, j), 'autorouting', 'on'); end
    add_line(mdl, [mx '/1'], [sc{s, 1} '/1'], 'autorouting', 'on');
end
for r = 1:2
    row = sprintf('Row %s: %s', rows{r, 1}, rows{r, 2}); mx = sprintf('Log mux %s', rows{r, 1});
    y0 = 700 + (r - 1)*90;
    add_block('simulink/Signal Routing/Mux', [mdl '/' mx], 'Inputs', '11', 'Position', [540 y0 545 y0+70]);
    add_block('simulink/Sinks/To Workspace', sprintf('%s/log_%s', mdl, rows{r, 1}), 'VariableName', ['log_' rows{r, 1}], ...
        'SaveFormat', 'Structure With Time', 'Decimation', num2str(dec), 'MaxDataPoints', 'inf', 'Position', [600 y0+20 700 y0+50]);
    for j = 1:11, add_line(mdl, sprintf('%s/%d', row, j), sprintf('%s/%d', mx, j), 'autorouting', 'on'); end
    add_line(mdl, [mx '/1'], sprintf('log_%s/1', rows{r, 1}), 'autorouting', 'on');
end
save_system(mdl); open_system(mdl);
so = sim(mdl);
for r = 1:2
    x = so.get(['log_' rows{r, 1}]); v = squeeze(x.signals.values);
    if size(v, 1) ~= numel(x.time), v = v.'; end
    % reorder to the script-mode columns: t wm TL Ploss Pin Pout kphi wm_hat Te_hat TL_hat TL_fixed Ploss_hat
    L{r} = [x.time, v(:, [1 2 3 4 5 6 7 8 9 10 11])];
end
end

function build_row(sub, src, p, Ts, on)
ts = num2str(Ts);
add_block('simulink/Sources/Digital Clock', [sub '/Clock'], 'SampleTime', ts, 'Position', [20 60 60 90]);
add_block('simulink/Sources/Constant', [sub '/Motor parameters'], 'VectorParams1D', 'off', 'Value', mat2str(p, 10), 'Position', [20 300 140 330]);
add_block('simulink/Sources/Constant', [sub '/MotorSense action (0 = off, 1 = on)'], 'Value', num2str(on), 'Position', [440 300 480 330]);
fn(sub, 'Speed and load profile', src, 'speed_load_profile', [120 50 260 110]);
fn(sub, 'V-f modulator (flux ratio)', src, 'vf_modulator', [560 40 740 160]);
fn(sub, 'Inverter (average) + induction motor + load', src, 'im_plant', [820 40 1020 240]);
L = @(a, b) add_line(sub, a, b, 'autorouting', 'on');
L('Clock/1', 'Speed and load profile/1');
v = 'V-f modulator (flux ratio)'; m = 'Inverter (average) + induction motor + load';
if on
    fn(sub, 'Slip compensation', src, 'slip_compensation', [340 40 480 120]);
    fn(sub, 'MotorSense observer (AFO + adaptive ESO)', src, 'motorsense_im_observer', [1120 260 1340 440]);
    add_block('simulink/Discrete/Unit Delay', [sub '/Delay flux ratio'], 'SampleTime', ts, 'InitialCondition', '1', 'Position', [1420 300 1460 330]);
    add_block('simulink/Discrete/Unit Delay', [sub '/Delay slip'], 'SampleTime', ts, 'InitialCondition', '0', 'Position', [1420 350 1460 380]);
    s = 'Slip compensation'; o = 'MotorSense observer (AFO + adaptive ESO)';
    L('Clock/1', [s '/1']); L('Speed and load profile/1', [s '/2']); L('Delay slip/1', [s '/3']); L('Motor parameters/1', [s '/4']);
    L([s '/1'], [v '/2']); L('Delay flux ratio/1', [v '/3']);
    L('Clock/1', [o '/1']); L([m '/1'], [o '/2']); L([v '/2'], [o '/3']); L('Motor parameters/1', [o '/4']);
    L([o '/6'], 'Delay flux ratio/1'); L([o '/7'], 'Delay slip/1');
    obs_out = {[o '/1'], [o '/2'], [o '/3'], [o '/8'], [o '/4']};
else
    add_block('simulink/Sources/Constant', [sub '/Rated flux (no observer)'], 'Value', '1', 'Position', [440 120 480 150]);
    add_block('simulink/Sources/Constant', [sub '/No observer'], 'Value', '0', 'Position', [1120 260 1160 290]);
    L('Speed and load profile/1', [v '/2']); L('Rated flux (no observer)/1', [v '/3']);
    obs_out = repmat({'No observer/1'}, 1, 5);
end
L('Clock/1', [v '/1']); L('MotorSense action (0 = off, 1 = on)/1', [v '/4']); L('Motor parameters/1', [v '/5']);
L('Clock/1', [m '/1']); L([v '/1'], [m '/2']); L([v '/2'], [m '/3']); L('Speed and load profile/2', [m '/4']); L('Motor parameters/1', [m '/5']);
names = {'wm', 'TL', 'Ploss', 'Pin', 'Pout', 'flux_ratio', 'wm_hat', 'Te_hat', 'TL_hat', 'TL_fixed_eso', 'Ploss_hat'};
srcs = [{[m '/2'], [m '/3'], [m '/4'], [m '/5'], [m '/6'], [v '/3']}, obs_out];
for j = 1:11
    add_block('built-in/Outport', [sub '/' names{j}], 'Position', [1600 40+j*45 1630 54+j*45]);
    L(srcs{j}, [names{j} '/1']);
end
end

function fn(sub, name, src, fname, pos)
blk = [sub '/' name];
add_block('simulink/User-Defined Functions/MATLAB Function', blk, 'Position', pos);
tok = regexp(src, ['%%BLOCK ' fname '\s*\n(.*?)%%END'], 'tokens', 'once');
rt = sfroot;
ch = rt.find('-isa', 'Stateflow.EMChart', 'Path', blk);
ch.Script = tok{1};
% fix every port to double with a known size (scalars except the vectors listed),
% so Simulink does not have to infer sizes around the feedback loops
vec = {'p', '[57 1]'; 'meas', '[4 1]'; 'vab', '[2 1]'};
d = ch.find('-isa', 'Stateflow.Data');
for k = 1:numel(d)
    if any(strcmp(d(k).Scope, {'Input', 'Output'}))
        i = find(strcmp(vec(:, 1), d(k).Name), 1);
        if isempty(i), d(k).Props.Array.Size = '1'; else, d(k).Props.Array.Size = vec{i, 2}; end
        d(k).DataType = 'double';
    end
end
end

%% ============================================================================================
function R = compare(L, rows)
win = [2.5 3.0; 4.0 4.5; 5.5 6.0; 8.0 8.5];
nm = {'20% load, 100 rad/s', '20% load, 150 rad/s', '50% load, 150 rad/s', '100% load, 150 rad/s'};
fprintf('\n%-22s %12s %12s %8s %9s %9s %6s %9s %9s\n', 'Operating point', 'Loss A (W)', 'Loss B (W)', 'Change', 'Eff A %', 'Eff B %', 'Flux', 'Spd err%', 'TL err%');
for i = 1:4
    a = L{1}(:,1) >= win(i,1) & L{1}(:,1) < win(i,2); b = L{2}(:,1) >= win(i,1) & L{2}(:,1) < win(i,2);
    R.loss(:, i) = [mean(L{1}(a,4)); mean(L{2}(b,4))];
    R.eff(:, i) = [mean(L{1}(a,6))/mean(L{1}(a,5)); mean(L{2}(b,6))/mean(L{2}(b,5))];
    R.flux(i) = mean(L{2}(b,7));
    R.spd_err(i) = 100*mean(abs(L{2}(b,8) - L{2}(b,2)))/150;
    R.tl_err(i) = 100*mean(abs(L{2}(b,10) - L{2}(b,3)))/2055;
    R.loss_est_err(i) = 100*(mean(L{2}(b,12)) - R.loss(2, i))/R.loss(2, i);
    fprintf('%-22s %12.0f %12.0f %+7.1f%% %9.1f %9.1f %6.2f %9.2f %9.2f\n', nm{i}, R.loss(1,i), R.loss(2,i), ...
        100*(R.loss(2,i)/R.loss(1,i) - 1), 100*R.eff(1,i), 100*R.eff(2,i), R.flux(i), R.spd_err(i), R.tl_err(i));
end
fprintf('MotorSense loss-estimate error (%%): %s\n', sprintf('%+.1f  ', R.loss_est_err));
R.L = L;
try
    gA = [0.37 0.45 0.44]; gB = [0.12 0.54 0.39]; sm = @(x) movmean_(x, 50);
    f = figure('Name', 'MotorSense IM: without vs with observer', 'Color', 'w', 'Position', [50 50 1300 760]);
    subplot(2,3,1); plot(L{1}(:,1), sm(L{1}(:,4))/1e3, 'Color', gA, 'LineWidth', 1.4); hold on;
    plot(L{2}(:,1), sm(L{2}(:,4))/1e3, 'Color', gB, 'LineWidth', 1.4); plot(L{2}(:,1), sm(L{2}(:,12))/1e3, 'r--');
    grid on; ylim([0 28]); title('Motor loss (kW)'); legend('A: without', 'B: with MotorSense', 'B: observer estimate', 'Location', 'northwest'); xlabel('time (s)');
    subplot(2,3,2); b = bar(R.loss'/1e3); set(b(1), 'FaceColor', gA); set(b(2), 'FaceColor', gB); grid on;
    set(gca, 'XTickLabel', {'20%,100', '20%,150', '50%,150', '100%,150'}); title('Steady-state loss (kW)'); legend('A: without', 'B: with MotorSense', 'Location', 'northwest');
    subplot(2,3,3); plot(L{2}(:,1), L{2}(:,7), 'Color', gB, 'LineWidth', 2); grid on; ylim([0.4 1.1]); title('Flux ratio set by MotorSense'); xlabel('time (s)');
    subplot(2,3,4); plot(L{2}(:,1), L{2}(:,2), 'k', L{2}(:,1), L{2}(:,8), 'r--'); grid on; title('Speed (rad/s): true vs observer'); legend('true', 'observer', 'Location', 'southeast'); xlabel('time (s)');
    subplot(2,3,5); plot(L{2}(:,1), L{2}(:,3), 'k', L{2}(:,1), L{2}(:,11), 'Color', [0.6 0.78 0.7]); hold on; plot(L{2}(:,1), L{2}(:,10), 'r');
    grid on; title('Load torque (N m): no sensor'); legend('true', 'fixed-gain ESO', 'adaptive ESO', 'Location', 'northwest'); xlabel('time (s)');
    subplot(2,3,6); b = bar(100*R.eff'); set(b(1), 'FaceColor', gA); set(b(2), 'FaceColor', gB); grid on; ylim([80 96]); set(gca, 'XTickLabel', {'20%,100', '20%,150', '50%,150', '100%,150'});
    title('Efficiency (%)'); legend('A: without', 'B: with MotorSense', 'Location', 'northwest');
    print(f, 'MotorSense_IM_comparison.png', '-dpng', '-r150');
catch err
    fprintf('Figure skipped: %s\n', err.message);
end
end

function y = movmean_(x, n)
y = filter(ones(n, 1)/n, 1, x);
end

%% ============================================================================================
%% MATLAB Function blocks (each section is copied into one Simulink block)
%% ============================================================================================
%%BLOCK speed_load_profile
function [w_ref, load_level] = speed_load_profile(t)
% Speed reference (mechanical rad/s) and load level (fraction of rated torque):
% soft start to 100 rad/s, ramp 100 -> 150 rad/s at 3-3.5 s, load 20 % -> 50 % (4.5 s) -> 100 % (6 s).
if t < 1.5,     w_ref = 100*t/1.5;
elseif t < 3.0, w_ref = 100;
elseif t < 3.5, w_ref = 100 + 50*(t - 3.0)/0.5;
else,           w_ref = 150;
end
if t < 4.5,     load_level = 0.20;
elseif t < 6.0, load_level = 0.50;
else,           load_level = 1.00;
end
end
%%END

%%BLOCK slip_compensation
function w_cmd = slip_compensation(t, w_ref, slip_hat, p)
% MotorSense action 1: add the observer's slip estimate (electrical rad/s) to the speed
% reference after start-up, so the shaft keeps its speed when the flux is lowered.
w_cmd = w_ref;
if t > 2.0, w_cmd = w_ref + slip_hat/p(8); end
end
%%END

%%BLOCK vf_modulator
function [vab, we_cmd, flux_ratio] = vf_modulator(t, w_cmd, k_target, on, p)
% V/f modulator (average inverter). on = 0: rated flux (flux ratio 1).
% on = 1: MotorSense action 2 - the flux ratio follows the observer's loss-minimising target,
% slew-limited to 1 per second, after start-up (t > 2 s).
persistent th kphi
if isempty(th), th = 0; end
if isempty(kphi), kphi = 1; end
if t == 0, th = 0; kphi = 1; end
Ts = p(17); pp = p(8); Vdc = p(9);
if on > 0.5 && t > 2.0
    kphi = kphi + max(-Ts, min(Ts, k_target - kphi));
end
we_cmd = pp*w_cmd;
m = min(max(0.9*(we_cmd/(2*pi))/50, 0.05), 0.9)*kphi;
th = mod(th + we_cmd*Ts, 2*pi);
vab = [m*(Vdc/2)*cos(th); m*(Vdc/2)*sin(th)];
flux_ratio = kphi;
end
%%END

%%BLOCK im_plant
function [meas, wm, TL, Ploss, Pin, Pout] = im_plant(t, vab, we_cmd, load_level, p)
% Induction motor (stationary frame, Heun integration) + pump-like start + load steps.
% meas = [va vb ia ib] with sensor noise (what a clamp-on meter sees).
% Losses: stator + rotor copper, iron (Steinmetz-type), friction, stray.
persistent x s
if isempty(x), x = zeros(5, 1); end
if isempty(s), s = 7; end
if t == 0, x = zeros(5, 1); s = 7; end
Ts = p(17); Rs = p(1); Rr = p(2); Lm = p(5); Lr = Lm + p(4); B = p(7);
T_rated = p(10); W_rated = p(11);
va = vab(1); vb = vab(2);
if t < 2.0, TL = 0.20*T_rated*min(1, max(x(5), 0)/90)^2;
else,       TL = load_level*T_rated;
end
[d1, Te] = im_deriv(x, va, vb, TL, p);
x1 = x + Ts*d1;
d2 = im_deriv(x1, va, vb, TL, p);
x = x + 0.5*Ts*(d1 + d2);
n = zeros(4, 1);
for k = 1:4
    [nk, s] = lcg(s); n(k) = nk;
end
meas = [va + 8*n(3)*p(18); vb + 8*n(4)*p(18); x(1) + 0.15*n(1)*p(18); x(2) + 0.15*n(2)*p(18)];
wm = x(5);
ira = (x(3) - Lm*x(1))/Lr; irb = (x(4) - Lm*x(2))/Lr;
pma = Lm*(x(1) + ira); pmb = Lm*(x(2) + irb);
fr = abs(we_cmd)/(2*pi)/50; br = sqrt(pma^2 + pmb^2)/p(13);
Pfe = p(12)*(0.6*fr + 0.4*fr^2)*br^2;
Pst = p(14)*T_rated*W_rated*(Te/T_rated)^2;
Ploss = 1.5*Rs*(x(1)^2 + x(2)^2) + 1.5*Rr*(ira^2 + irb^2) + Pfe + B*wm^2 + Pst;
Pin = 1.5*(va*x(1) + vb*x(2)) + Pfe + Pst;
Pout = TL*wm;
end

function [dx, Te] = im_deriv(x, va, vb, TL, p)
Rs = p(1); Rr = p(2); Lm = p(5); Ls = Lm + p(3); Lr = Lm + p(4); J = p(6); B = p(7); pp = p(8);
sig = 1 - Lm^2/(Ls*Lr); Tr = Lr/Rr; we = pp*x(5); sL = sig*Ls;
dpa = (Lm/Tr)*x(1) - x(3)/Tr - we*x(4);
dpb = (Lm/Tr)*x(2) - x(4)/Tr + we*x(3);
dia = (va - Rs*x(1) - (Lm/Lr)*dpa)/sL;
dib = (vb - Rs*x(2) - (Lm/Lr)*dpb)/sL;
Te = 1.5*pp*(Lm/Lr)*(x(3)*x(2) - x(4)*x(1));
dx = [dia; dib; dpa; dpb; (Te - TL - B*x(5))/J];
end

function [n, s] = lcg(s)
u = 0;
for i = 1:4
    s = mod(1103515245*s + 12345, 2147483648); u = u + s/2147483648;
end
n = (u - 2)*sqrt(3);
end
%%END

%%BLOCK motorsense_im_observer
function [wm_hat, Te_hat, TL_hat, Ploss_hat, eff_hat, k_target, slip_hat, TL_fixed_eso] = motorsense_im_observer(t, meas, we_cmd, p)
% MotorSense observer: uses ONLY meas = [va vb ia ib] and the drive's own frequency command.
%  - Adaptive full-order observer (stator current + rotor flux), speed from a Lyapunov
%    adaptation law (flux-normalised PI)                                [Yu et al., PRECEDE 2021]
%  - Adaptive ESO on the shaft equation -> load torque; bandwidth
%    wo = wmin + (wmax - wmin) tanh(k|e|)                               [Zuo et al., IEEE TTE 2022]
%  - Fixed-gain ESO in parallel (comparison), loss split, efficiency,
%    loss-minimising flux-ratio target (equivalent-circuit table) and slip estimate.
persistent ia ib pa pb we xi wA zA wL zL Tlf slf
if isempty(ia), ia = 0; end
if isempty(ib), ib = 0; end
if isempty(pa), pa = 0; end
if isempty(pb), pb = 0; end
if isempty(we), we = 0; end
if isempty(xi), xi = 0; end
if isempty(wA), wA = 0; end
if isempty(zA), zA = 0; end
if isempty(wL), wL = 0; end
if isempty(zL), zL = 0; end
if isempty(Tlf), Tlf = 0; end
if isempty(slf), slf = 0; end
if t == 0
    ia = 0; ib = 0; pa = 0; pb = 0; we = 0; xi = 0; wA = 0; zA = 0; wL = 0; zL = 0; Tlf = 0; slf = 0;
end
Ts = p(17); Rr = p(2); Lm = p(5); Ls = Lm + p(3); Lr = Lm + p(4); J = p(6); B = p(7); pp = p(8);
T_rated = p(10); W_rated = p(11); Rs = p(15);
sig = 1 - Lm^2/(Ls*Lr); Tr = Lr/Rr;
va = meas(1); vb = meas(2); iam = meas(3); ibm = meas(4);
% adaptive full-order observer
a11 = -(Rs/(sig*Ls) + (1 - sig)/(sig*Tr)); c1 = Lm/(sig*Ls*Lr);
dia = a11*ia + c1*(pa/Tr + we*pb) + va/(sig*Ls);
dib = a11*ib + c1*(pb/Tr - we*pa) + vb/(sig*Ls);
dpa = (Lm/Tr)*ia - pa/Tr - we*pb;
dpb = (Lm/Tr)*ib - pb/Tr + we*pa;
ia = ia + Ts*dia; ib = ib + Ts*dib; pa = pa + Ts*dpa; pb = pb + Ts*dpb;
ea = iam - ia; eb = ibm - ib;
epsw = (ea*pb - eb*pa)/max(pa^2 + pb^2, 20);
xi = xi + 2e4*epsw*Ts;
we = 200*epsw + xi;
wm_hat = we/pp;
Te_hat = 1.5*pp*(Lm/Lr)*(pa*ibm - pb*iam);
% adaptive ESO and fixed-gain ESO (load torque)
e = wm_hat - wA; wo = 6 + 54*tanh(0.5*abs(e));
wA = wA + Ts*(Te_hat/J - B*wA/J + zA + 2*wo*e); zA = zA + Ts*wo^2*e;
e2 = wm_hat - wL;
wL = wL + Ts*(Te_hat/J - B*wL/J + zL + 120*e2); zL = zL + Ts*3600*e2;
TL_hat = -J*zA; TL_fixed_eso = -J*zL;
Tlf = Tlf + Ts/0.05*(TL_hat - Tlf);
slf = slf + Ts/0.02*(Rr*Te_hat/(1.5*pp*max(pa^2 + pb^2, 1)) - slf);
slip_hat = slf;
% loss split and efficiency
ira = (pa - Lm*iam)/Lr; irb = (pb - Lm*ibm)/Lr;
pma = Lm*(iam + ira); pmb = Lm*(ibm + irb);
Pcu = 1.5*Rs*(iam^2 + ibm^2) + 1.5*Rr*(ira^2 + irb^2);
fr = abs(we_cmd)/(2*pi)/50; br = sqrt(pma^2 + pmb^2)/p(13);
Pfe = p(12)*(0.6*fr + 0.4*fr^2)*br^2;
Ploss_hat = Pcu + Pfe + B*wA^2 + p(14)*T_rated*W_rated*(Te_hat/T_rated)^2;
Pin = 1.5*(va*iam + vb*ibm) + Pfe;
eff_hat = max(0, min(1, (Pin - Ploss_hat)/max(Pin, 1)));
% loss-minimising flux-ratio target from the steady-state equivalent circuit
ld = p(19:31); k100 = p(32:44); k150 = p(45:57);
lf = min(max(Tlf/T_rated, 0), 1.2);
a = min(max((wA - 100)/50, 0), 1);
k_target = (1 - a)*interp1(ld, k100, lf) + a*interp1(ld, k150, lf);
end
%%END
