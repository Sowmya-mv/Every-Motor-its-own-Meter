function R = MotorSense_IPMSM_v2(mode)
%MOTORSENSE_IPMSM_SIMULINK  IPMSM drive: with/without MTPA and with/without the MotorSense observer.
%
%   R = MotorSense_IPMSM_v2            builds MotorSense_IPMSM_model_v2.slx, simulates it, plots
%   R = MotorSense_IPMSM_v2('script')  runs the identical block code as a MATLAB loop
%
%   Machine: salient-rotor IPMSM (6 poles, 1 kW, 7.7 N m, Ld 3.5 mH, Lq 9.8 mH, Lq/Ld = 2.8).
%   Chosen because MTPA uses reluctance torque: 9 % less current and 16.5 % less loss.
%
%   The model has four rows that receive the same speed reference and load:
%     Row A  Id* = 0      + encoder      baseline: no MTPA, no observer
%     Row B  MTPA / ME    + encoder      MTPA only
%     Row C  Id* = 0      + observer     observer only (sensorless after 0.25 s)
%     Row D  MTPA / ME    + observer     MotorSense (both)
%   Each row is a subsystem built from named MATLAB Function blocks:
%     Speed and load profile -> Speed PI -> Id/Iq reference -> Current PI + decoupling ->
%     Inverter (average) + IPMSM + load -> Encoder / MotorSense observer -> feedback.
%   Scopes at the top level overlay all four rows: loss, current, Id, efficiency, speed,
%   rotor-angle error. A comparison figure and a table are produced after the run.
%
%   MotorSense - "Every Motor, Its Own Meter" - Sowmya S, IIT Madras.

if nargin < 1 || isempty(mode)
    if exist('new_system', 'file') || exist('new_system', 'builtin'), mode = 'simulink'; else, mode = 'script'; end
end
p = ipmsm_params();
Ts = p(15); Tend = 1.4; dec = round(1e-3/Ts);
rows = {'A', 'Id* = 0 + encoder', 0, 0; 'B', 'MTPA-ME + encoder', 1, 0; ...
        'C', 'Id* = 0 + observer', 0, 1; 'D', 'MTPA-ME + observer (MotorSense)', 1, 1};
fprintf('MotorSense IPMSM: %s mode\n', mode);
if strcmpi(mode, 'simulink')
    L = run_simulink(p, rows, Ts, Tend, dec);
else
    for r = 1:4, L{r} = run_script(p, rows{r, 3}, rows{r, 4}, Ts, Tend, dec); end
end
R = compare(L, rows, p);
end

%% ============================================================================================
function p = ipmsm_params()
% [R Ld Lq lm pp J B Vdc T_rated W_rated Rc k_stray I_rated w_speedloop Ts noise]
Rs = 0.75; Ld = 3.5e-3; Lq = 9.8e-3; lm = 0.142; pp = 3; J = 0.0164; B = 0.002; Vdc = 200;
Tr = 7.7; Wr = 1000*2*pi/60;
Rc = 1.5*(lm*pp*Wr)^2/(0.025*Tr*Wr);          % iron loss = 2.5 % of rated power at rated speed
p = [Rs; Ld; Lq; lm; pp; J; B; Vdc; Tr; Wr; Rc; 0.005; Tr/(1.5*pp*lm); 2*pi*8; 10e-6; 1];
end

%% ============================================================================================
%% Script mode: same blocks, same order, same one-step delays as the Simulink model
function L = run_script(p, mtpa, useobs, Ts, Tend, dec)
N = round(Tend/Ts); L = zeros(floor(N/dec), 12); li = 0;
meas_d = zeros(16, 1); thh_d = 0; wh_d = 0;
thh = 0; whh = 0; Teh = 0; Plh = 0; ths = 0; wsm = 0; eo = 0; es = 0;
for k = 1:N
    t = (k-1)*Ts;
    [w_ref, TL] = speed_load_profile(t, p);
    [th_e, wm_e] = encoder(meas_d);
    if useobs, [th, wm] = feedback_select(t, th_e, wm_e, thh_d, wh_d); else, th = th_e; wm = wm_e; end
    T_ref = speed_pi(t, w_ref, wm, p);
    [id_ref, iq_ref] = id_reference(t, T_ref, w_ref, wm, mtpa, p);
    vab = current_pi(t, id_ref, iq_ref, meas_d, th, wm, p);
    [meas, wm_t, Te, Ploss, Is, eff, id, th_t] = ipmsm_plant(t, vab, TL, p);
    if useobs
        [thh, whh, Teh, Plh, ths, wsm] = motorsense_observer(t, meas, p);
        [eo, es] = angle_error(thh, ths, th_t);
    end
    meas_d = meas; thh_d = thh; wh_d = whh;
    if mod(k, dec) == 0
        li = li + 1; L(li, :) = [t, wm_t, Te, Ploss, Is, eff, id, whh, Teh, Plh, eo, es];
    end
end
L = L(1:li, :);
end

%% ============================================================================================
%% Simulink model builder
function L = run_simulink(p, rows, Ts, Tend, dec)
mdl = 'MotorSense_IPMSM_model_v2';
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
new_system(mdl);
set_param(mdl, 'Solver', 'FixedStepDiscrete', 'FixedStep', num2str(Ts), 'StopTime', num2str(Tend), ...
    'SaveOutput', 'off', 'SaveTime', 'off', 'SignalLogging', 'off', 'ReturnWorkspaceOutputs', 'on');
src = fileread([mfilename('fullpath') '.m']);
for r = 1:4
    sub = sprintf('%s/Row %s: %s', mdl, rows{r, 1}, rows{r, 2});
    y0 = 40 + (r - 1)*140;
    add_block('built-in/Subsystem', sub, 'Position', [100 y0 360 y0+100]);
    build_row(sub, src, p, Ts, rows{r, 3}, rows{r, 4});
end
% top-level comparison scopes and logs (outports of each row: 1 wm, 2 Te, 3 Ploss, 4 |Is|, 5 eff,
% 6 id, 7 wm_hat, 8 Te_hat, 9 Ploss_hat, 10 angle err observer, 11 angle err conventional SMO)
scopes = {'Scope: loss (W) - rows A B C D', 3, 1:4; 'Scope: current magnitude (A) - rows A B C D', 4, 1:4; ...
          'Scope: Id (A) - rows A B C D', 6, 1:4; 'Scope: efficiency - rows A B C D', 5, 1:4; ...
          'Scope: speed (rad per s) - rows A B C D', 1, 1:4};
for s = 1:size(scopes, 1)
    y0 = 40 + (s - 1)*110;
    mx = add_block('simulink/Signal Routing/Mux', sprintf('%s/Mux %d', mdl, s), 'Inputs', '4', 'Position', [520 y0 525 y0+80]);
    sc = add_block('simulink/Sinks/Scope', [mdl '/' scopes{s, 1}], 'Position', [580 y0+20 620 y0+60]);
    for r = scopes{s, 3}
        h = add_line(mdl, sprintf('Row %s: %s/%d', rows{r, 1}, rows{r, 2}, scopes{s, 2}), sprintf('Mux %d/%d', s, r), 'autorouting', 'on');
        set_param(h, 'Name', sprintf('%s %s', rows{r, 1}, scope_short(scopes{s, 2})));
    end
    add_line(mdl, sprintf('Mux %d/1', s), [scopes{s, 1} '/1'], 'autorouting', 'on');
end
D = sprintf('Row D: %s', rows{4, 2});
obs_scopes = {'Scope: MotorSense speed - true vs observer', [1 7]; 'Scope: MotorSense torque - true vs observer', [2 8]; ...
              'Scope: MotorSense loss - true vs observer', [3 9]; 'Scope: rotor-angle error - AERLSMO vs conventional SMO', [10 11]};
for s = 1:size(obs_scopes, 1)
    y0 = 40 + (s - 1)*110;
    mx = sprintf('MuxD %d', s);
    add_block('simulink/Signal Routing/Mux', [mdl '/' mx], 'Inputs', '2', 'Position', [760 y0 765 y0+60]);
    add_block('simulink/Sinks/Scope', [mdl '/' obs_scopes{s, 1}], 'Position', [820 y0+10 860 y0+50]);
    for j = 1:2, add_line(mdl, sprintf('%s/%d', D, obs_scopes{s, 2}(j)), sprintf('%s/%d', mx, j), 'autorouting', 'on'); end
    add_line(mdl, [mx '/1'], [obs_scopes{s, 1} '/1'], 'autorouting', 'on');
end
% logs: one To Workspace per row (all 11 outports)
for r = 1:4
    row = sprintf('Row %s: %s', rows{r, 1}, rows{r, 2});
    mx = sprintf('Log mux %s', rows{r, 1});
    y0 = 600 + (r - 1)*70;
    add_block('simulink/Signal Routing/Mux', [mdl '/' mx], 'Inputs', '11', 'Position', [520 y0 525 y0+60]);
    add_block('simulink/Sinks/To Workspace', sprintf('%s/log_%s', mdl, rows{r, 1}), 'VariableName', ['log_' rows{r, 1}], ...
        'SaveFormat', 'Structure With Time', 'Decimation', num2str(dec), 'MaxDataPoints', 'inf', 'Position', [580 y0+15 680 y0+45]);
    for j = 1:11, add_line(mdl, sprintf('%s/%d', row, j), sprintf('%s/%d', mx, j), 'autorouting', 'on'); end
    add_line(mdl, [mx '/1'], sprintf('log_%s/1', rows{r, 1}), 'autorouting', 'on');
end
save_system(mdl); open_system(mdl);
so = sim(mdl);
for r = 1:4
    x = so.get(['log_' rows{r, 1}]); v = squeeze(x.signals.values);
    if size(v, 1) ~= numel(x.time), v = v.'; end
    L{r} = [x.time, v(:, [1 2 3 4 5 6 7 8 9 10 11])];
end
end

function build_row(sub, src, p, Ts, mtpa, useobs)
ts = num2str(Ts);
add_block('simulink/Sources/Digital Clock', [sub '/Clock'], 'SampleTime', ts, 'Position', [20 60 60 90]);
add_block('simulink/Sources/Constant', [sub '/Motor parameters'], 'VectorParams1D', 'off', 'Value', mat2str(p, 10), 'Position', [20 260 140 290]);
add_block('simulink/Sources/Constant', [sub '/Reference mode (0 = Id*=0, 1 = MTPA-ME)'], 'Value', num2str(mtpa), 'Position', [380 320 420 350]);
fn(sub, 'Speed and load profile', src, 'speed_load_profile', [120 50 260 110]);
fn(sub, 'Encoder', src, 'encoder', [300 400 420 450]);
fn(sub, 'Speed PI', src, 'speed_pi', [480 40 620 120]);
fn(sub, 'Id-Iq reference (Id*=0 or MTPA-ME)', src, 'id_reference', [700 40 880 160]);
fn(sub, 'Current PI + decoupling + inverse Park', src, 'current_pi', [960 40 1140 200]);
fn(sub, 'Inverter (average) + IPMSM + load', src, 'ipmsm_plant', [1220 40 1400 260]);
add_block('simulink/Discrete/Unit Delay', [sub '/Sensor delay'], 'SampleTime', ts, 'InitialCondition', 'zeros(16,1)', 'Position', [1220 400 1260 430]);
L = @(a, b) add_line(sub, a, b, 'autorouting', 'on');
L('Clock/1', 'Speed and load profile/1'); L('Motor parameters/1', 'Speed and load profile/2');
L('Sensor delay/1', 'Encoder/1');
if useobs
    fn(sub, 'MotorSense observer (AERLSMO + PLL)', src, 'motorsense_observer', [1500 300 1700 460]);
    fn(sub, 'Feedback select (encoder until 0.25 s, then observer)', src, 'feedback_select', [480 380 640 500]);
    fn(sub, 'Observer accuracy', src, 'angle_error', [1780 380 1900 460]);
    add_block('simulink/Discrete/Unit Delay', [sub '/Observer delay theta'], 'SampleTime', ts, 'InitialCondition', '0', 'Position', [1760 300 1800 330]);
    add_block('simulink/Discrete/Unit Delay', [sub '/Observer delay speed'], 'SampleTime', ts, 'InitialCondition', '0', 'Position', [1760 340 1800 370]);
    L('Clock/1', 'Feedback select (encoder until 0.25 s, then observer)/1');
    L('Encoder/1', 'Feedback select (encoder until 0.25 s, then observer)/2');
    L('Encoder/2', 'Feedback select (encoder until 0.25 s, then observer)/3');
    L('Observer delay theta/1', 'Feedback select (encoder until 0.25 s, then observer)/4');
    L('Observer delay speed/1', 'Feedback select (encoder until 0.25 s, then observer)/5');
    fb = 'Feedback select (encoder until 0.25 s, then observer)';
    L('Clock/1', 'MotorSense observer (AERLSMO + PLL)/1');
    L('Inverter (average) + IPMSM + load/1', 'MotorSense observer (AERLSMO + PLL)/2');
    L('Motor parameters/1', 'MotorSense observer (AERLSMO + PLL)/3');
    L('MotorSense observer (AERLSMO + PLL)/1', 'Observer delay theta/1');
    L('MotorSense observer (AERLSMO + PLL)/2', 'Observer delay speed/1');
    L('MotorSense observer (AERLSMO + PLL)/1', 'Observer accuracy/1');
    L('MotorSense observer (AERLSMO + PLL)/5', 'Observer accuracy/2');
    L('Inverter (average) + IPMSM + load/8', 'Observer accuracy/3');
else
    fb = 'Encoder';
end
L('Clock/1', 'Speed PI/1'); L('Speed and load profile/1', 'Speed PI/2'); L([fb '/2'], 'Speed PI/3'); L('Motor parameters/1', 'Speed PI/4');
r = 'Id-Iq reference (Id*=0 or MTPA-ME)';
L('Clock/1', [r '/1']); L('Speed PI/1', [r '/2']); L('Speed and load profile/1', [r '/3']); L([fb '/2'], [r '/4']);
L('Reference mode (0 = Id*=0, 1 = MTPA-ME)/1', [r '/5']); L('Motor parameters/1', [r '/6']);
c = 'Current PI + decoupling + inverse Park';
L('Clock/1', [c '/1']); L([r '/1'], [c '/2']); L([r '/2'], [c '/3']); L('Sensor delay/1', [c '/4']);
L([fb '/1'], [c '/5']); L([fb '/2'], [c '/6']); L('Motor parameters/1', [c '/7']);
m = 'Inverter (average) + IPMSM + load';
L('Clock/1', [m '/1']); L([c '/1'], [m '/2']); L('Speed and load profile/2', [m '/3']); L('Motor parameters/1', [m '/4']);
L([m '/1'], 'Sensor delay/1');
% row outports: 1 wm 2 Te 3 Ploss 4 |Is| 5 eff 6 id 7 wm_hat 8 Te_hat 9 Ploss_hat 10 angle err 11 angle err SMO
names = {'wm', 'Te', 'Ploss', 'Is', 'eff', 'id', 'wm_hat', 'Te_hat', 'Ploss_hat', 'angle_err_obs', 'angle_err_smo'};
srcs = {[m '/2'], [m '/3'], [m '/4'], [m '/5'], [m '/6'], [m '/7']};
if useobs
    o = 'MotorSense observer (AERLSMO + PLL)';
    srcs = [srcs, {[o '/2'], [o '/3'], [o '/4'], 'Observer accuracy/1', 'Observer accuracy/2'}];
else
    add_block('simulink/Sources/Constant', [sub '/No observer'], 'Value', '0', 'Position', [1500 300 1540 330]);
    srcs = [srcs, repmat({'No observer/1'}, 1, 5)];
end
for j = 1:11
    add_block('built-in/Outport', [sub '/' names{j}], 'Position', [2000 40+j*45 2030 54+j*45]);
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
vec = {'p', '[16 1]'; 'meas', '[16 1]'; 'vab', '[2 1]'};
d = ch.find('-isa', 'Stateflow.Data');
for k = 1:numel(d)
    if any(strcmp(d(k).Scope, {'Input', 'Output'}))
        i = find(strcmp(vec(:, 1), d(k).Name), 1);
        if isempty(i), d(k).Props.Array.Size = '1'; else, d(k).Props.Array.Size = vec{i, 2}; end
        d(k).DataType = 'double';
    end
end
end

function s = scope_short(k)
c = {'wm', 'Te', 'loss', 'Is', 'eff', 'id'}; s = c{k};
end

%% ============================================================================================
%% Comparison table and figure
function R = compare(L, rows, p)
rpm = 60/(2*pi);
win = [0.45 0.6; 0.8 0.9; 1.25 1.4];
nm = {'50% load, 500 rpm', '100% load, 500 rpm', '100% load, 1000 rpm'};
fprintf('\n%-34s', 'Loss (W)'); fprintf('%22s', nm{:}); fprintf('\n');
for r = 1:4
    fprintf('%-34s', ['Row ' rows{r, 1} ': ' rows{r, 2}]);
    for i = 1:3
        ix = L{r}(:, 1) >= win(i, 1) & L{r}(:, 1) < win(i, 2);
        R.loss(r, i) = mean(L{r}(ix, 4)); R.Is(r, i) = mean(L{r}(ix, 5)); R.eff(r, i) = mean(L{r}(ix, 6));
        R.ang(r, i) = mean(abs(L{r}(ix, 11))); R.ang_smo(r, i) = mean(abs(L{r}(ix, 12)));
        R.spd_err(r, i) = mean(abs(L{r}(ix, 8) - L{r}(ix, 2)))*rpm;
        fprintf('%14.1f (%+5.1f%%)', R.loss(r, i), 100*(R.loss(r, i)/R.loss(1, i) - 1));
    end
    fprintf('\n');
end
fprintf('\nCurrent |Is| (A):   A %.2f   B %.2f   C %.2f   D %.2f   (100%% load, 1000 rpm)\n', R.Is(:, 3));
fprintf('Efficiency (%%):     A %.1f   B %.1f   C %.1f   D %.1f\n', 100*R.eff(:, 3));
fprintf('Observer (row D):   angle error %.4f rad (conventional SMO %.4f), speed error %.2f rpm\n', R.ang(4, 2), R.ang_smo(4, 2), R.spd_err(4, 2));
R.L = L; R.rows = rows;
try
    col = {[0.37 0.45 0.44], [0.95 0.63 0.24], [0.6 0.78 0.7], [0.12 0.54 0.39]};
    f = figure('Name', 'MotorSense IPMSM: with / without MTPA and observer', 'Color', 'w', 'Position', [50 50 1300 760]);
    leg = cellfun(@(a, b) [a ': ' b], rows(:, 1), rows(:, 2), 'UniformOutput', false);
    subplot(2,3,1); hold on; for r = 1:4, plot(L{r}(:,1), L{r}(:,4), 'Color', col{r}, 'LineWidth', 1.4); end
    grid on; title('Motor loss (W)'); legend(leg, 'Location', 'northwest'); xlabel('time (s)');
    subplot(2,3,2); hold on; for r = 1:4, plot(L{r}(:,1), L{r}(:,5), 'Color', col{r}, 'LineWidth', 1.4); end
    grid on; title('Current magnitude |I_s| (A)'); xlabel('time (s)');
    subplot(2,3,3); b = bar(R.loss(:, 2:3)'); grid on; set(gca, 'XTickLabel', nm(2:3));
    for r = 1:4, set(b(r), 'FaceColor', col{r}); end
    title('Steady-state loss (W)'); legend(rows(:, 1), 'Location', 'northwest');
    subplot(2,3,4); hold on; for r = 1:4, plot(L{r}(:,1), L{r}(:,7), 'Color', col{r}, 'LineWidth', 1.4); end
    grid on; title('I_d (A): 0 for rows A, C; MTPA/ME for B, D'); xlabel('time (s)');
    subplot(2,3,5); plot(L{4}(:,1), L{4}(:,2)*rpm, 'k', L{4}(:,1), L{4}(:,8)*rpm, 'r--'); grid on;
    title('Row D speed (rpm): true vs observer'); legend('true', 'observer', 'Location', 'southeast'); xlabel('time (s)');
    subplot(2,3,6); ix = L{4}(:,1) > 0.25; plot(L{4}(ix,1), L{4}(ix,12), 'Color', [0.6 0.78 0.7]); hold on;
    plot(L{4}(ix,1), L{4}(ix,11), 'r'); grid on; ylim([-0.2 0.2]);
    title('Rotor-angle error (rad)'); legend('conventional SMO', 'MotorSense AERLSMO'); xlabel('time (s)');
    print(f, 'MotorSense_IPMSM_comparison.png', '-dpng', '-r150');
catch err
    fprintf('Figure skipped: %s\n', err.message);
end
end

%% ============================================================================================
%% MATLAB Function blocks (each section is copied into one Simulink block)
%% ============================================================================================
%%BLOCK speed_load_profile
function [w_ref, TL] = speed_load_profile(t, p)
% Speed reference (mechanical rad/s) and load torque (N m):
% ramp to half speed, 50 % load; full-load step at 0.6 s; ramp to rated speed at 0.9-1.0 s.
Wr = p(10); Tr = p(9);
if t < 0.2,     w_ref = 0.5*Wr*t/0.2;
elseif t < 0.9, w_ref = 0.5*Wr;
elseif t < 1.0, w_ref = 0.5*Wr + 0.5*Wr*(t - 0.9)/0.1;
else,           w_ref = Wr;
end
if t < 0.05,    TL = 0;
elseif t < 0.6, TL = 0.5*Tr;
else,           TL = Tr*(0.5 + 0.5*min(1, (t - 0.6)/0.02));
end
end
%%END

%%BLOCK encoder
function [theta, wm] = encoder(meas)
% Shaft encoder: rotor electrical angle and mechanical speed (elements 5 and 6 of the sensor bus).
theta = meas(5); wm = meas(6);
end
%%END

%%BLOCK feedback_select
function [theta, wm] = feedback_select(t, theta_enc, wm_enc, theta_obs, wm_obs)
% Encoder for start-up (no back-EMF at standstill), MotorSense observer after 0.25 s.
if t >= 0.25
    theta = theta_obs; wm = wm_obs;
else
    theta = theta_enc; wm = wm_enc;
end
end
%%END

%%BLOCK speed_pi
function T_ref = speed_pi(t, w_ref, wm, p)
% Speed PI controller with anti-windup: torque reference (N m).
persistent xw
if isempty(xw), xw = 0; end
if t == 0, xw = 0; end
J = p(6); ws = p(14); Ts = p(15); Tmax = 1.6*p(9);
ew = w_ref - wm;
Tu = 2*ws*J*ew + xw;
T_ref = min(max(Tu, -Tmax), Tmax);
if T_ref == Tu, xw = xw + ws^2*J*ew*Ts; end
end
%%END

%%BLOCK id_reference
function [id_ref, iq_ref, me_on] = id_reference(t, T_ref, w_ref, wm, ref_mode, p)
% Current references for the torque reference.
% ref_mode = 0 : Id* = 0 (conventional)
% ref_mode = 1 : MTPA in transients   Id = (lm - sqrt(lm^2 + 4 (Ld-Lq)^2 Iq^2)) / (2 (Lq-Ld))
%            ME in steady state   Id minimising copper + iron loss for the same torque
persistent idf idme Tf me ewf cnt
if isempty(idf), idf = 0; end
if isempty(idme), idme = 0; end
if isempty(Tf), Tf = 0; end
if isempty(me), me = 0; end
if isempty(ewf), ewf = 0; end
if isempty(cnt), cnt = 0; end
if t == 0, idf = 0; idme = 0; Tf = 0; me = 0; ewf = 0; cnt = 0; end
Ld = p(2); Lq = p(3); lm = p(4); pp = p(5); Tr = p(9); Wr = p(10); Ts = p(15);
Tf = Tf + Ts/0.02*(T_ref - Tf);
if ref_mode < 0.5
    id_ref = 0; iq_ref = T_ref/(1.5*pp*lm); me_on = 0;
    return
end
dL = Lq - Ld; idm = 0; iqm = T_ref/(1.5*pp*lm);
for it = 1:6
    idm = (lm - sqrt(lm^2 + 4*dL^2*iqm^2))/(2*dL);
    iqm = T_ref/(1.5*pp*(lm + (Ld - Lq)*idm));
end
ewf = ewf + Ts/0.01*((w_ref - wm) - ewf);
steady = abs(ewf) < 0.02*Wr && abs(T_ref - Tf) < 0.08*Tr;
cnt = cnt + 1;
if cnt >= round(1e-3/Ts) && steady
    cnt = 0; idme = me_search(Tf, wm*pp, p, idm);
end
if steady, me = min(me + Ts/0.05, 1); else, me = max(me - Ts/0.01, 0); end
idf = idf + Ts/0.03*(((1 - me)*idm + me*idme) - idf);
id_ref = idf; iq_ref = T_ref/(1.5*pp*(lm + (Ld - Lq)*id_ref)); me_on = me;
end

function idb = me_search(T, we, p, id0)
% golden-section search for the minimum electrical (copper + iron) loss
Ir = p(13); a = id0 - Ir; b = min(0, id0 + 0.5*Ir); g = (sqrt(5) - 1)/2;
c = b - g*(b - a); d = a + g*(b - a);
for it = 1:25
    if eloss(c, T, we, p) < eloss(d, T, we, p), b = d; else, a = c; end
    c = b - g*(b - a); d = a + g*(b - a);
end
idb = 0.5*(a + b);
end

function P = eloss(id, T, we, p)
R = p(1); Ld = p(2); Lq = p(3); lm = p(4); pp = p(5); Rc = p(11);
den = lm + (Ld - Lq)*id;
if den < 0.2*lm
    P = 1e9;
else
    iq = T/(1.5*pp*den);
    P = 1.5*R*(id^2 + iq^2) + 1.5*we^2*((Ld*id + lm)^2 + (Lq*iq)^2)/Rc;
end
end
%%END

%%BLOCK current_pi
function vab = current_pi(t, id_ref, iq_ref, meas, theta, wm, p)
% d-q current PI controllers with decoupling, voltage limit Vdc/sqrt(3), inverse Park.
persistent xd xq
if isempty(xd), xd = 0; end
if isempty(xq), xq = 0; end
if t == 0, xd = 0; xq = 0; end
R = p(1); Ld = p(2); Lq = p(3); lm = p(4); pp = p(5); Vmax = p(8)/sqrt(3); Ts = p(15);
wcc = 2*pi*400;
c = cos(theta); s = sin(theta);
id = c*meas(1) + s*meas(2); iq = -s*meas(1) + c*meas(2);       % Park of measured currents
ed = id_ref - id; eq = iq_ref - iq;
vd = wcc*Ld*ed + xd - wm*pp*Lq*iq;
vq = wcc*Lq*eq + xq + wm*pp*(Ld*id + lm);
vm = sqrt(vd^2 + vq^2);
if vm > Vmax
    vd = vd*Vmax/vm; vq = vq*Vmax/vm;
else
    xd = xd + wcc*R*ed*Ts; xq = xq + wcc*R*eq*Ts;
end
vab = [c*vd - s*vq; s*vd + c*vq];
end
%%END

%%BLOCK ipmsm_plant
function [meas, wm, Te, Ploss, Is, eff, id, theta] = ipmsm_plant(t, vab, TL, p)
% Average-value inverter + IPMSM (rotor d-q frame) + mechanical load.
% meas (sensor bus) = [ia ib va vb theta wm Te TL Pin Pout Ploss Pcu Pfe id iq |Is|]
% ia, ib carry 1 % sensor noise. Iron loss uses the equivalent resistance Rc.
persistent x s
if isempty(x), x = zeros(4, 1); end
if isempty(s), s = 11; end
if t == 0, x = zeros(4, 1); s = 11; end
R = p(1); Ld = p(2); Lq = p(3); lm = p(4); pp = p(5); J = p(6); B = p(7);
Tr = p(9); Wr = p(10); Rc = p(11); Ts = p(15);
th = x(4); c = cos(th); sn = sin(th);
vd = c*vab(1) + sn*vab(2); vq = -sn*vab(1) + c*vab(2);
we = pp*x(3);
did = (vd - R*x(1) + we*Lq*x(2))/Ld;
diq = (vq - R*x(2) - we*Ld*x(1) - we*lm)/Lq;
Te0 = 1.5*pp*(lm*x(2) + (Ld - Lq)*x(1)*x(2));
x(1) = x(1) + Ts*did; x(2) = x(2) + Ts*diq; x(3) = x(3) + Ts*(Te0 - TL - B*x(3))/J;
x(4) = mod(x(4) + Ts*pp*x(3), 2*pi);
id = x(1); iq = x(2); wm = x(3); theta = x(4); we = pp*wm;
Te = 1.5*pp*(lm*iq + (Ld - Lq)*id*iq);
[n1, s] = lcg(s); [n2, s] = lcg(s);
c = cos(theta); sn = sin(theta);
ia = c*id - sn*iq + 0.01*p(13)*n1*p(16); ib = sn*id + c*iq + 0.01*p(13)*n2*p(16);
Pcu = 1.5*R*(id^2 + iq^2);
Pfe = 1.5*we^2*((Ld*id + lm)^2 + (Lq*iq)^2)/Rc;
Pout = TL*wm; Ploss = Pcu + Pfe + p(12)*Tr*Wr*(Te/Tr)^2 + B*wm^2; Pin = Pout + Ploss;
Is = sqrt(id^2 + iq^2); eff = Pout/max(Pin, 1e-3);
meas = [ia; ib; vab(1); vab(2); theta; wm; Te; TL; Pin; Pout; Ploss; Pcu; Pfe; id; iq; Is];
end

function [n, s] = lcg(s)
u = 0;
for i = 1:4
    s = mod(1103515245*s + 12345, 2147483648); u = u + s/2147483648;
end
n = (u - 2)*sqrt(3);
end
%%END

%%BLOCK motorsense_observer
function [theta_hat, wm_hat, Te_hat, Ploss_hat, theta_smo, wm_smo] = motorsense_observer(t, meas, p)
% MotorSense observer: uses ONLY the terminal signals meas(1:4) = [ia ib va vb].
%  AERLSMO: extended back-EMF current observer, adaptive exponential reaching law
%    nu = p_a sat(e/phi) + eps e,   p_a = p0 + 1.3 |E_hat|  (always > |E|)  [Zou et al., SLED 2025]
%  PLL on the filtered back-EMF + low-pass-filter phase-lag compensation -> angle and speed
%  Torque and loss estimates; a conventional sign-function SMO runs in parallel (comparison).
persistent ia ib Ea Eb th w xp wf ic ibc Eac Ebc thp ws
if isempty(ia), ia = 0; end
if isempty(ib), ib = 0; end
if isempty(Ea), Ea = 0; end
if isempty(Eb), Eb = 0; end
if isempty(th), th = 0; end
if isempty(w), w = 0; end
if isempty(xp), xp = 0; end
if isempty(wf), wf = 0; end
if isempty(ic), ic = 0; end
if isempty(ibc), ibc = 0; end
if isempty(Eac), Eac = 0; end
if isempty(Ebc), Ebc = 0; end
if isempty(thp), thp = 0; end
if isempty(ws), ws = 0; end
if t == 0
    ia = 0; ib = 0; Ea = 0; Eb = 0; th = 0; w = 0; xp = 0; wf = 0;
    ic = 0; ibc = 0; Eac = 0; Ebc = 0; thp = 0; ws = 0;
end
R = p(1); Ld = p(2); Lq = p(3); lm = p(4); pp = p(5); B = p(7);
Tr = p(9); Wr = p(10); Rc = p(11); Ts = p(15);
iam = meas(1); ibm = meas(2); va = meas(3); vb = meas(4);
wc = 2*pi*300; wn = 2*pi*40;
% ---- AERLSMO ----
ea = ia - iam; eb = ib - ibm;
pa = 5 + 1.3*sqrt(Ea^2 + Eb^2);
nua = pa*min(max(ea/0.2, -1), 1) + 5*ea;
nub = pa*min(max(eb/0.2, -1), 1) + 5*eb;
ia = ia + Ts*(va - R*ia - wf*(Ld - Lq)*ib - nua)/Ld;
ib = ib + Ts*(vb - R*ib + wf*(Ld - Lq)*ia - nub)/Ld;
Ea = Ea + Ts*wc*(nua - Ea); Eb = Eb + Ts*wc*(nub - Eb);
Em = max(sqrt(Ea^2 + Eb^2), 1e-3);
perr = (-Ea*cos(th) - Eb*sin(th))/Em;
xp = xp + wn^2*perr*Ts; w = 2*wn*perr + xp;
th = mod(th + w*Ts, 2*pi); wf = wf + Ts/0.002*(w - wf);
theta_hat = mod(th + atan(wf/wc), 2*pi);
wm_hat = wf/pp;
% ---- conventional SMO (comparison only) ----
kc = 1.5*lm*pp*Wr;
eca = ic - iam; ecb = ibc - ibm;
nca = kc*sign(eca); ncb = kc*sign(ecb);
ic = ic + Ts*(va - R*ic - ws*(Ld - Lq)*ibc - nca)/Ld;
ibc = ibc + Ts*(vb - R*ibc + ws*(Ld - Lq)*ic - ncb)/Ld;
Eac = Eac + Ts*wc*(nca - Eac); Ebc = Ebc + Ts*wc*(ncb - Ebc);
theta_smo = mod(atan2(-Eac, Ebc) + atan(ws/wc), 2*pi);
dth = theta_smo - thp; dth = dth - 2*pi*round(dth/(2*pi)); thp = theta_smo;
ws = ws + Ts*2*pi*30*(dth/Ts - ws);
wm_smo = ws/pp;
% ---- torque and loss ----
id = cos(theta_hat)*iam + sin(theta_hat)*ibm; iq = -sin(theta_hat)*iam + cos(theta_hat)*ibm;
Te_hat = 1.5*pp*(lm*iq + (Ld - Lq)*id*iq);
Pcu = 1.5*R*(iam^2 + ibm^2);
Pfe = 1.5*wf^2*((Ld*id + lm)^2 + (Lq*iq)^2)/Rc;
Ploss_hat = Pcu + Pfe + p(12)*Tr*Wr*(Te_hat/Tr)^2 + B*wm_hat^2;
end
%%END

%%BLOCK angle_error
function [err_obs, err_smo] = angle_error(theta_hat, theta_smo, theta_true)
% Accuracy check only (uses the true angle): wrapped angle errors in rad.
err_obs = mod(theta_hat - theta_true + pi, 2*pi) - pi;
err_smo = mod(theta_smo - theta_true + pi, 2*pi) - pi;
end
%%END
