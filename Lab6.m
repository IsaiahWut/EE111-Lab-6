%% EE111 Signals and Systems — Laboratory #6
% Isaiah Alcayde, 862412837 (EE111)
%
% Windowed FIR Filter Design using the Hamming Window
%
% Recall from Lab 5:
%   h_tilde_LP[n] = hLP[n-M]   (rectangular window / truncation)
%
% Lab 6 uses the Hamming window instead:
%   h_tilde_LP[n] = hLP[n-M] * w[n]
%   where w[n] = 0.54 + 0.46*cos(pi*(n-M)/M),  0 <= n <= 2M
%
% Parts:
%   1) Compare |H_tilde_LP(e^jw)| (Hamming) vs Lab 5 (rectangular)
%   2) Highpass filter via H_tilde_HP(z) = H_tilde_LP(-z),  cutoff w1 = pi/3
%   3) Bandpass filter via H_tilde_BP(z) = H_tilde_LP(-z^2),
%      cutoffs wa = pi/3, wb = 2*pi/3
 
clear; close all; clc;
 
omega = linspace(-pi, pi, 10000);   % frequency axis, same as Lab 5
 
% Part 1:

fprintf('=== PART 1: Hamming Window LPF vs Rectangular Window (Lab 5) ===\n');
 
% Use the same parameter sets as Lab 5 so the comparison is direct
params = [pi/4, 10; pi/4, 20; pi/4, 50; pi/2, 20; 3*pi/4, 20];
labels = {'\omega_c=\pi/4, M=10', '\omega_c=\pi/4, M=20', '\omega_c=\pi/4, M=50', ...
          '\omega_c=\pi/2, M=20', '\omega_c=3\pi/4, M=20'};
 
% ---- Linear-scale comparison ----
figure('Name','Part 1: Linear Magnitude Comparison','NumberTitle','off', ...
       'Position',[100 100 1200 800]);
 
for k = 1:size(params,1)
    wc = params(k,1);
    M  = params(k,2);
    n  = 0:2*M;
 
    % Ideal shifted LP impulse response (same for both windows)
    n_shifted = n - M;
    h_ideal = zeros(1, 2*M+1);
    for i = 1:length(n_shifted)
        if n_shifted(i) == 0
            h_ideal(i) = wc / pi;
        else
            h_ideal(i) = sin(wc * n_shifted(i)) / (pi * n_shifted(i));
        end
    end
 
    % Rectangular window (Lab 5): no extra multiplication
    h_rect = h_ideal;
 
    % Hamming window (Lab 6)
    w_hamming = 0.54 + 0.46 * cos(pi * (n - M) / M);
    h_hamming = h_ideal .* w_hamming;
 
    % DTFT by direct summation (same method as Lab 5)
    H_rect    = zeros(1, length(omega));
    H_hamming = zeros(1, length(omega));
    for i = 1:length(n)
        H_rect    = H_rect    + h_rect(i)    * exp(-1j * omega * n(i));
        H_hamming = H_hamming + h_hamming(i) * exp(-1j * omega * n(i));
    end
 
    subplot(3,2,k);
    plot(omega/pi, abs(H_rect),    'r--', 'LineWidth', 1.2); hold on;
    plot(omega/pi, abs(H_hamming), 'b',   'LineWidth', 1.4);
    xline(-wc/pi, 'k:', 'LineWidth', 1);
    xline( wc/pi, 'k:', 'LineWidth', 1);
    xlabel('\omega / \pi');
    ylabel('|H̃_{LP}(e^{j\omega})|');
    title(labels{k});
    xlim([-1 1]); ylim([-0.1 1.2]); grid on;
    legend('Rectangular (Lab 5)', 'Hamming (Lab 6)', 'Location', 'NE');
end
 
subplot(3,2,6); axis off;
sgtitle('Part 1: |H̃_{LP}(e^{j\omega})| — Hamming vs Rectangular Window (Linear Scale)', ...
        'FontSize', 12, 'FontWeight', 'bold');
 
% ---- dB-scale comparison ----
figure('Name','Part 1: dB Magnitude Comparison','NumberTitle','off', ...
       'Position',[100 100 1200 800]);
 
for k = 1:size(params,1)
    wc = params(k,1);
    M  = params(k,2);
    n  = 0:2*M;
    n_shifted = n - M;
 
    h_ideal = zeros(1, 2*M+1);
    for i = 1:length(n_shifted)
        if n_shifted(i)==0; h_ideal(i) = wc/pi;
        else; h_ideal(i) = sin(wc*n_shifted(i))/(pi*n_shifted(i)); end
    end
 
    w_hamming = 0.54 + 0.46 * cos(pi*(n-M)/M);
    h_rect    = h_ideal;
    h_hamming = h_ideal .* w_hamming;
 
    H_rect    = zeros(1,length(omega));
    H_hamming = zeros(1,length(omega));
    for i = 1:length(n)
        H_rect    = H_rect    + h_rect(i)    * exp(-1j*omega*n(i));
        H_hamming = H_hamming + h_hamming(i) * exp(-1j*omega*n(i));
    end
 
    % Find index closest to omega=0 for normalization
    [~, idx0] = min(abs(omega));
    H_rect_dB    = 20*log10(abs(H_rect)    / abs(H_rect(idx0))    + eps);
    H_hamming_dB = 20*log10(abs(H_hamming) / abs(H_hamming(idx0)) + eps);
 
    subplot(3,2,k);
    plot(omega/pi, H_rect_dB,    'r--', 'LineWidth', 1.2); hold on;
    plot(omega/pi, H_hamming_dB, 'b',   'LineWidth', 1.4);
    xline(-wc/pi, 'k:', 'LineWidth', 1);
    xline( wc/pi, 'k:', 'LineWidth', 1);
    xlabel('\omega / \pi');
    ylabel('20log_{10}(|H̃_{LP}| / |H̃_{LP}(e^{j0})|)  [dB]');
    title(labels{k});
    xlim([-1 1]); ylim([-80 5]); grid on;
    legend('Rectangular (Lab 5)', 'Hamming (Lab 6)', 'Location', 'SW');
end
 
subplot(3,2,6); axis off;
sgtitle('Part 1: |H̃_{LP}(e^{j\omega})| — Hamming vs Rectangular Window (dB Scale)', ...
        'FontSize', 12, 'FontWeight', 'bold');
 %% ---- Part 1 Extension: Alpha comparison (alpha = 1, 0.5, 0.54) ----
% General window:  w[n] = alpha + (1-alpha)*cos(pi*(n-M)/M)
%   alpha = 1.00  ->  Rectangular window
%   alpha = 0.50  ->  Hanning window
%   alpha = 0.54  ->  Hamming window (chosen to minimise peak sidelobe)

figure('Name','Part 1: Alpha Comparison','NumberTitle','off', ...
       'Position',[100 100 1000 750]);

wc_a = pi/2;
M_a  = 20;
n_a  = 0:2*M_a;
ns_a = n_a - M_a;

% Ideal LP impulse response
h_ideal_a = zeros(1, 2*M_a+1);
for i = 1:length(ns_a)
    if ns_a(i)==0; h_ideal_a(i) = wc_a/pi;
    else; h_ideal_a(i) = sin(wc_a*ns_a(i))/(pi*ns_a(i)); end
end

alphas       = [1.00,              0.50,           0.54        ];
alph_labels  = {'\alpha=1.00 (Rectangular)', ...
                '\alpha=0.50 (Hanning)',      ...
                '\alpha=0.54 (Hamming)'       };
colors       = {'r',  'g',  'b' };
styles       = {'--', '-.', '-' };

[~, idx0] = min(abs(omega));

% Linear scale
subplot(2,1,1);
for ai = 1:3
    w_gen = alphas(ai) + (1-alphas(ai))*cos(pi*(n_a-M_a)/M_a);
    h_gen = h_ideal_a .* w_gen;
    H_gen = zeros(1,length(omega));
    for i = 1:length(n_a)
        H_gen = H_gen + h_gen(i)*exp(-1j*omega*n_a(i));
    end
    plot(omega/pi, abs(H_gen), colors{ai}, ...
         'LineStyle', styles{ai}, 'LineWidth', 1.5); hold on;
end
xline(-wc_a/pi,'k:','LineWidth',1);
xline( wc_a/pi,'k:','LineWidth',1);
xlabel('\omega / \pi');
ylabel('|H̃_{LP}(e^{j\omega})|');
title('Effect of \alpha — Linear Scale  (\omega_c=\pi/2, M=20)');
legend(alph_labels{1},alph_labels{2},alph_labels{3},'Location','NE');
xlim([-1 1]); ylim([-0.1 1.2]); grid on;

% dB scale
subplot(2,1,2);
for ai = 1:3
    w_gen = alphas(ai) + (1-alphas(ai))*cos(pi*(n_a-M_a)/M_a);
    h_gen = h_ideal_a .* w_gen;
    H_gen = zeros(1,length(omega));
    for i = 1:length(n_a)
        H_gen = H_gen + h_gen(i)*exp(-1j*omega*n_a(i));
    end
    H_dB = 20*log10(abs(H_gen)/abs(H_gen(idx0)) + eps);
    plot(omega/pi, H_dB, colors{ai}, ...
         'LineStyle', styles{ai}, 'LineWidth', 1.5); hold on;
end
xline(-wc_a/pi,'k:','LineWidth',1);
xline( wc_a/pi,'k:','LineWidth',1);
xlabel('\omega / \pi');
ylabel('20log_{10}(|H̃_{LP}| / |H̃_{LP}(e^{j0})|)  [dB]');
title('Effect of \alpha — dB Scale  (\omega_c=\pi/2, M=20)');
legend(alph_labels{1},alph_labels{2},alph_labels{3},'Location','SW');
xlim([-1 1]); ylim([-80 5]); grid on;

sgtitle('Part 1: Effect of \alpha on Window Shape and Filter Response', ...
        'FontSize',12,'FontWeight','bold');
%  PART 2 — Highpass Filter:  H_tilde_HP(z) = H_tilde_LP(-z)
%
%  IDEAL RELATIONSHIP between wc and w1:
%
%    Substituting z -> -z  means  e^{jw} -> e^{j(w-pi)},
%    i.e. the frequency axis is shifted by pi.
%    The LP passband  [0, wc]  becomes the HP passband  [pi-wc, pi].
%    Therefore the HP cutoff frequency satisfies:
%
%         w1 = pi - wc   =>   wc = pi - w1
%
%    We want w1 = pi/3, so the LP prototype needs:
%         wc = pi - pi/3 = 2*pi/3
%
%  IMPLEMENTATION:
%    In the time domain,  h_tilde_HP[n] = (-1)^n * h_tilde_LP[n]
%    (multiplying by e^{j*pi*n} = (-1)^n shifts the spectrum by pi).
%% =========================================================
fprintf('\n=== PART 2: Highpass Filter  (w1 = pi/3) ===\n');
 
w1    = pi/3;        % desired HP cutoff frequency
wc_hp = pi - w1;     % LP prototype cutoff  =  2*pi/3
M_hp  = 40;          % filter half-length
 
n_hp  = 0 : 2*M_hp;
ns_hp = n_hp - M_hp;
 
% LP prototype impulse response
h_lp_hp = zeros(1, 2*M_hp+1);
for i = 1:length(ns_hp)
    if ns_hp(i)==0; h_lp_hp(i) = wc_hp/pi;
    else;           h_lp_hp(i) = sin(wc_hp*ns_hp(i)) / (pi*ns_hp(i)); end
end
 
% Apply Hamming window
w_hp    = 0.54 + 0.46 * cos(pi*(n_hp - M_hp)/M_hp);
h_lp_hp = h_lp_hp .* w_hp;
 
% Apply (-1)^n modulation to shift spectrum to highpass
h_hp = h_lp_hp .* ((-1).^n_hp);
 
% DTFT
H_HP = zeros(1, length(omega));
for i = 1:length(n_hp)
    H_HP = H_HP + h_hp(i) * exp(-1j * omega * n_hp(i));
end
 
[~, idx0] = min(abs(omega));
H_HP_dB = 20*log10(abs(H_HP) / max(abs(H_HP)) + eps);
 
figure('Name','Part 2: Highpass Filter','NumberTitle','off','Position',[100 100 900 700]);
 
subplot(2,1,1);
plot(omega/pi, abs(H_HP), 'b', 'LineWidth', 1.5);
xline(-w1/pi, 'r--', 'LineWidth', 1.2);
xline( w1/pi, 'r--', 'LineWidth', 1.2);
xlabel('\omega / \pi');
ylabel('|H̃_{HP}(e^{j\omega})|');
title('Part 2: HPF Magnitude Response (Linear Scale)   \omega_1 = \pi/3,  \omega_c = 2\pi/3');
xlim([-1 1]); ylim([-0.1 1.2]); grid on;
legend('Hamming HPF','Cutoff \omega_1 = \pm\pi/3','Location','NE');
 
subplot(2,1,2);
plot(omega/pi, H_HP_dB, 'b', 'LineWidth', 1.5);
xline(-w1/pi, 'r--', 'LineWidth', 1.2);
xline( w1/pi, 'r--', 'LineWidth', 1.2);
xlabel('\omega / \pi');
ylabel('20log_{10}(|H̃_{HP}| / |H̃_{HP}|_{max})  [dB]');
title('Part 2: HPF Magnitude Response (dB Scale)');
xlim([-1 1]); ylim([-80 5]); grid on;
legend('Hamming HPF','Cutoff \omega_1 = \pm\pi/3','Location','SW');

%  PART 3 — Bandpass Filter:  H_tilde_BP(z) = H_tilde_LP(-z^2)
%
%  IDEAL RELATIONSHIP between wc and wa, wb:
%
%    The substitution z -> z^2  maps  omega -> 2*omega (freq. doubling).
%    Then z -> -z^2  additionally shifts by pi, so in total:
%         LP passband  [-wc, wc]  maps to  BP passband centred at w0=pi/2.
%
%    Specifically, the LP passband edge wc maps to:
%         upper BP edge:  wb = (pi + wc) / 2  =  pi/2 + wc/2
%         lower BP edge:  wa = (pi - wc) / 2  =  pi/2 - wc/2
%
%    Desired cutoffs: wa = pi/3, wb = 2*pi/3.
%    Solving for wc:
%         wb - wa = wc   =>   wc = 2*pi/3 - pi/3 = pi/3
%         (check: pi/2 +- pi/6 = 2*pi/3 and pi/3  -- correct)
%
%  IMPLEMENTATION:
%    The z -> -z^2 substitution in the time domain corresponds to
%    modulating the LP prototype by cos(w0*(n-M)) and scaling by 2:
%         h_BP[n] = 2 * h_LP[n] * cos(w0 * (n-M))    with w0 = pi/2
%    The factor 2 is needed because the energy splits between the
%    positive and negative frequency passbands, each receiving half
%    the LP passband gain.
%% =========================================================
fprintf('\n=== PART 3: Bandpass Filter  (wa = pi/3, wb = 2*pi/3) ===\n');
 
wa    = pi/3;           % lower BP cutoff
wb    = 2*pi/3;         % upper BP cutoff
w0    = (wa + wb)/2;    % centre frequency  =  pi/2
wc_bp = wb - wa;        % LP prototype cutoff  =  pi/3
M_bp  = 40;             % filter half-length
 
n_bp  = 0 : 2*M_bp;
ns_bp = n_bp - M_bp;
 
% LP prototype impulse response
h_lp_bp = zeros(1, 2*M_bp+1);
for i = 1:length(ns_bp)
    if ns_bp(i)==0; h_lp_bp(i) = wc_bp/pi;
    else;           h_lp_bp(i) = sin(wc_bp*ns_bp(i)) / (pi*ns_bp(i)); end
end
 
% Apply Hamming window
w_bp    = 0.54 + 0.46 * cos(pi*(n_bp - M_bp)/M_bp);
h_lp_bp = h_lp_bp .* w_bp;
 
% Apply BP modulation:  h_BP[n] = 2 * h_LP[n] * cos(w0*(n-M))
h_bp = 2 * h_lp_bp .* cos(w0 * ns_bp);
 
% DTFT
H_BP = zeros(1, length(omega));
for i = 1:length(n_bp)
    H_BP = H_BP + h_bp(i) * exp(-1j * omega * n_bp(i));
end
 
H_BP_dB = 20*log10(abs(H_BP) / max(abs(H_BP)) + eps);
 
figure('Name','Part 3: Bandpass Filter','NumberTitle','off','Position',[100 100 900 700]);
 
subplot(2,1,1);
plot(omega/pi, abs(H_BP), 'b', 'LineWidth', 1.5);
xline(-wb/pi, 'r--', 'LineWidth', 1.2);
xline(-wa/pi, 'g--', 'LineWidth', 1.2);
xline( wa/pi, 'g--', 'LineWidth', 1.2);
xline( wb/pi, 'r--', 'LineWidth', 1.2);
xlabel('\omega / \pi');
ylabel('|H̃_{BP}(e^{j\omega})|');
title('Part 3: BPF Magnitude Response (Linear Scale)   \omega_a=\pi/3,  \omega_b=2\pi/3');
xlim([-1 1]); ylim([-0.1 1.2]); grid on;
legend('Hamming BPF','\omega_b = \pm2\pi/3','\omega_a = \pm\pi/3','Location','NE');
 
subplot(2,1,2);
plot(omega/pi, H_BP_dB, 'b', 'LineWidth', 1.5);
xline(-wb/pi, 'r--', 'LineWidth', 1.2);
xline(-wa/pi, 'g--', 'LineWidth', 1.2);
xline( wa/pi, 'g--', 'LineWidth', 1.2);
xline( wb/pi, 'r--', 'LineWidth', 1.2);
xlabel('\omega / \pi');
ylabel('20log_{10}(|H̃_{BP}| / |H̃_{BP}|_{max})  [dB]');
title('Part 3: BPF Magnitude Response (dB Scale)');
xlim([-1 1]); ylim([-80 5]); grid on;
legend('Hamming BPF','\omega_b = \pm2\pi/3','\omega_a = \pm\pi/3','Location','SW');
 
 