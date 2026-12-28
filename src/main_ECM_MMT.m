%% ESERCITAZIONE 9 - Modellazione ECM & MMT & shell-model del citometro ad impedenza
% Modellazione e Simulazione di Sistemi Fisiologici - A.A. 2025/2026
% Riferimenti: dettagli_esercitazione_9.pdf, slide ECM&MMT,
%   Honrado, ..., Caselli, Biosens. Bioelectron. 2019 (ESI, Fig. S9),
%   Irimajiri, Hanai, Inouye, J. Theor. Biol. 1979 (Fig. 3)
%
%  a) Single-shell model + Clausius-Mossotti: segnale S = r^3 * fCM per
%     beads, cellule vitali, necrotiche, corpi apoptotici (con e senza
%     membrana permeabile). Diametro elettrico (radice cubica di |S|) e fase
%     di S, anche normalizzati rispetto alle beads.
%  b) Double-shell model (cellula con nucleo) e permittivita' complessa della
%     sospensione eps_star_mix (MMT): parte reale e immaginaria.
%     Facoltativo: effetto dei singoli parametri (cf. Irimajiri Fig. 3).
%
%  Nessun toolbox richiesto.  Output: tabella a video, figure PNG in figs/
%
% PROCEDIMENTO GENERALE: con le permittivita' complesse calcolo la permittivita'
% equivalente di ogni particella (single-shell), il fattore di Clausius-Mossotti
% e il segnale S = r^3 fCM in frequenza, da cui diametro elettrico e fase; poi
% con il double-shell e la formula di Maxwell (MMT) calcolo la permittivita'
% complessa di una sospensione di cellule nucleate e la sensibilita' ai
% parametri.

clear
close all
clc

eps0 = 8.854e-12;                    % permittivita' del vuoto [F/m]

%% =====================================================================
%  a) SINGLE-SHELL
%  =====================================================================
% Procedimento: per ogni tipo di particella calcolo eps* interno e di
% membrana, la eps* equivalente con il single-shell (d << r, verificato con la
% formula esatta), fCM rispetto al mezzo e S = r^3 fCM. Ricavo |S|^(1/3) e la
% fase, anche normalizzati sulle beads, li stampo a 0.5 e 10 MHz e li grafico
% in frequenza e nel piano diametro-fase.
d_mem   = 10e-9;                     % spessore della membrana [m]
sig_med = 1.6;   eps_med = 80*eps0;  % mezzo
eps_mem = 12.8*eps0;                 % permittivita' della membrana

% tabella dei tipi (dettagli_esercitazione_9.pdf)
tipi = struct( ...
  'nome',    {'bead', 'cellula vitale', 'cellula necrotica', 'corpo apoptotico', 'corpo apoptotico permeabile'}, ...
  'r',       {3e-6,   9e-6,    9e-6,   3e-6,   3e-6}, ...       % raggio [m]
  'sig_mem', {1e10,   0,       1e-3,   0,      1e-3}, ...       % conducibilita' membrana [S/m]
  'sig_int', {2.7e-3, 0.6,     0.6,    0.6,    0.6}, ...        % conducibilita' interna [S/m]
  'eps_int', num2cell([2.5, 60, 60, 60, 60]*eps0));       % permittivita' interna [F/m]
% nota: per la bead sig_mem = 1e10 ("infinito") rende la membrana trasparente,
% cioe' la bead e' una sfera omogenea di polistirene (sig_int, eps_int)

n_f = 200;  f = logspace(5, 7, n_f);  omega = 2*pi*f;      % 0.1 - 10 MHz
eps_med_c = eps_c(sig_med, eps_med, omega);

nt = numel(tipi);
S = zeros(nt, n_f);  fCM = S;
for i = 1:nt
    e_int  = eps_c(tipi(i).sig_int, tipi(i).eps_int, omega);
    e_memb = eps_c(tipi(i).sig_mem, eps_mem, omega);
    e_cell = single_shell(e_int, e_memb, tipi(i).r, d_mem);         % approssimazione d << r
    fCM(i,:) = (e_cell - eps_med_c)./(e_cell + 2*eps_med_c);         % fattore di Clausius-Mossotti
    S(i,:)   = tipi(i).r^3*fCM(i,:);                                 % segnale (a meno di costanti)
end
% verifica dell'approssimazione single-shell con la formula esatta
e_ex = single_shell_esatto(eps_c(0.6, 60*eps0, omega), eps_c(0, eps_mem, omega), 9e-6, d_mem);
e_ap = single_shell(eps_c(0.6, 60*eps0, omega), eps_c(0, eps_mem, omega), 9e-6, d_mem);
fprintf('Single-shell: scarto relativo max tra formula approssimata ed esatta = %.1e\n', max(abs(e_ap - e_ex)./abs(e_ex)));

% diametro elettrico e fase, anche rispetto alle beads (d_bead = 6 um) come in Fig. S9
d_bead = 2*tipi(1).r;
D_el   = abs(S).^(1/3);                                     % radice cubica di |S| [m]
D_norm = d_bead*(abs(S)./abs(S(1,:))).^(1/3);               % diametro elettrico calibrato sulle beads [m]
fase   = angle(S);                                          % fase di S [rad]
fase_rel = angle(S./S(1,:));                                % fase rispetto alle beads [rad]

f_chk = [0.5e6, 10e6];
fprintf('\n%-30s %-9s %-11s %-11s %-11s %-11s\n', 'tipo', 'd [um]', 'D@0.5MHz', 'D@10MHz', 'fase@0.5MHz', 'fase@10MHz');
for i = 1:nt
    Dv = interp1(f, D_norm(i,:), f_chk)*1e6;  Fv = interp1(f, fase_rel(i,:), f_chk);
    fprintf('%-30s %-9.1f %-11.2f %-11.2f %-11.3f %-11.3f\n', tipi(i).nome, 2e6*tipi(i).r, Dv, Fv);
end

col = [0 0 0; 0.1 0.2 0.6; 0.85 0.15 0.15; 0.3 0.75 0.93; 0.47 0.67 0.19];
figure('Name', 'a radice cubica e fase di S', 'Position', [100 100 1100 450])
subplot(1, 2, 1)
for i = 1:nt, semilogx(f, D_el(i,:)*1e6, 'LineWidth', 2, 'Color', col(i,:)); hold on; end
grid on; xlabel('Frequenza [Hz]'); ylabel('|S|^{1/3} [\mum]'); title('Radice cubica del modulo di S')
legend({tipi.nome}, 'Location', 'east'); xline(f_chk, ':k', 'HandleVisibility', 'off');
subplot(1, 2, 2)
for i = 1:nt, semilogx(f, fase(i,:), 'LineWidth', 2, 'Color', col(i,:)); hold on; end
grid on; xlabel('Frequenza [Hz]'); ylabel('\angle S [rad]'); title('Fase di S')
xline(f_chk, ':k');

figure('Name', 'a diametro e fase rispetto alle beads', 'Position', [100 100 1100 450])
subplot(1, 2, 1)
for i = 1:nt, semilogx(f, D_norm(i,:)*1e6, 'LineWidth', 2, 'Color', col(i,:)); hold on; end
grid on; xlabel('Frequenza [Hz]'); ylabel('Diametro elettrico D [\mum]'); ylim([0 20])
title('D = d_{bead} (|S|/|S_{bead}|)^{1/3}'); legend({tipi.nome}, 'Location', 'east')
xline(f_chk, ':k', 'HandleVisibility', 'off');
subplot(1, 2, 2)
for i = 1:nt, semilogx(f, fase_rel(i,:), 'LineWidth', 2, 'Color', col(i,:)); hold on; end
grid on; xlabel('Frequenza [Hz]'); ylabel('\Phi [rad]'); title('Fase rispetto alle beads (cf. Fig. S9)')
xline(f_chk, ':k');

% scatter "fase a 0.5 MHz vs diametro" come nei dati sperimentali: i vari tipi
% si separano soprattutto in fase
figure('Name', 'a mappa diametro fase')
for i = 1:nt
    Dv = interp1(f, D_norm(i,:), 0.5e6)*1e6;  Fv = interp1(f, fase_rel(i,:), 0.5e6);
    plot(Dv, Fv, 'o', 'MarkerSize', 12, 'MarkerFaceColor', col(i,:), 'MarkerEdgeColor', 'k'); hold on
    text(Dv + 0.4, Fv, tipi(i).nome, 'FontSize', 9)
end
grid on; xlabel('D @ 0.5 MHz [\mum]'); ylabel('\Phi @ 0.5 MHz [rad]'); xlim([0 22])
title('Posizione dei tipi di particella nel piano diametro-fase')

%% =====================================================================
%  b) DOUBLE-SHELL (Irimajiri et al. 1979, Fig. 3) E SOSPENSIONE (MMT)
%  =====================================================================
% Procedimento: definisco i parametri della cellula nucleata (Irimajiri) e
% calcolo eps_mix in tre passi: nucleo come single-shell, nucleo nel
% citoplasma con Maxwell, membrana plasmatica come single-shell; poi MMT per
% la sospensione con frazione di volume phi. Ricavo permittivita' relativa e
% conducibilita', verifico il limite a bassa frequenza, trovo i picchi di
% rilassamento e confronto con la stessa cellula senza nucleo.
ds.r_cell  = 6.5e-6;    ds.r_np   = 4.67e-6;     % raggi cellula e nucleoplasma [m]
ds.d_mem   = 80e-10;    ds.d_ne   = 400e-10;     % spessori membrana e involucro nucleare [m]
ds.sig_np  = 10e-1;     ds.eps_np  = 77*eps0;    % nucleoplasma
ds.sig_ne  = 4e-3*1e-1; ds.eps_ne  = 40*eps0;    % involucro nucleare
ds.sig_cyt = 10e-1;     ds.eps_cyt = 77*eps0;    % citoplasma
ds.sig_mem = 8e-7*1e-1; ds.eps_mem = 9*eps0;     % membrana plasmatica
ds.sig_med = 1;         ds.eps_med = 77*eps0;    % mezzo
ds.phi     = 0.1;       % frazione di volume delle cellule nella sospensione

fb = logspace(4, 8, 300);  wb = 2*pi*fb;          % 0.01 - 100 MHz
[eps_mix, e_cell] = double_shell_mix(ds, wb);
eps_r = real(eps_mix)/eps0;                       % permittivita' relativa
sig   = -imag(eps_mix).*wb;                       % conducibilita' [S/m]  (eps* = eps - j sig/omega)
fprintf('\nDouble-shell, phi = %.2f: eps_mix/eps0 da %.0f a %.0f, sigma_mix da %.4f a %.4f S/m\n', ...
        ds.phi, eps_r(1), eps_r(end), sig(1), sig(end));
fprintf('  verifica bassa frequenza (sfere isolanti): sigma_mix = sig_med(1-phi)/(1+phi/2) = %.4f S/m\n', ...
        ds.sig_med*(1 - ds.phi)/(1 + ds.phi/2));
% frequenze caratteristiche (massimo delle perdite dielettriche)
loss = -imag(eps_mix) - ds.sig_med*(1 - ds.phi)/(1 + ds.phi/2)./wb;   % parte immaginaria senza la conduzione DC
[~, ipk] = findpeaks_semplice(loss);
fprintf('  picchi di rilassamento a %s MHz\n', mat2str(round(fb(ipk)/1e6, 2)));

figure('Name', 'b eps star mix', 'Position', [100 100 1000 420])
subplot(1, 2, 1)
yyaxis left;  semilogx(fb/1e6, eps_r/100, 'o-', 'MarkerSize', 3, 'LineWidth', 1); ylabel('eps_{mix}/100')
yyaxis right; semilogx(fb/1e6, sig, 'o-', 'MarkerSize', 3, 'LineWidth', 1);       ylabel('sig_{mix} [S/m]')
grid on; xlabel('Frequenza [MHz]'); title('Permittivita'' e conducibilita'' della sospensione')
subplot(1, 2, 2)
yyaxis left;  semilogx(fb/1e6, real(eps_mix), 'LineWidth', 1.8); ylabel('Re(\epsilon^*_{mix}) [F/m]')
yyaxis right; loglog(fb/1e6, -imag(eps_mix), 'LineWidth', 1.8); ylabel('-Im(\epsilon^*_{mix}) = \sigma/\omega [F/m]')
grid on; xlabel('Frequenza [MHz]')
title('Parte reale e immaginaria di \epsilon^*_{mix} = \epsilon - j\sigma/\omega')

% confronto single-shell vs double-shell (stessa cellula senza nucleo)
ds0 = ds;  ds0.r_np = 1e-12;                      % nucleo trascurabile
eps_mix0 = double_shell_mix(ds0, wb);
figure('Name', 'b confronto single double shell')
yyaxis left;  semilogx(fb/1e6, eps_r/100, 'LineWidth', 2); hold on
semilogx(fb/1e6, real(eps_mix0)/eps0/100, '--', 'LineWidth', 1.5); ylabel('eps_{mix}/100')
yyaxis right; semilogx(fb/1e6, sig, 'LineWidth', 2); hold on
semilogx(fb/1e6, -imag(eps_mix0).*wb, '--', 'LineWidth', 1.5); ylabel('sig_{mix} [S/m]')
grid on; xlabel('Frequenza [MHz]'); legend('double-shell', 'senza nucleo', 'Location', 'west')
title('Effetto del nucleo: confronto con la stessa cellula senza nucleo')

%% === b) FACOLTATIVO: SENSIBILITA' AI PARAMETRI (cf. Irimajiri Fig. 3) ===
% Procedimento: per ogni parametro del double-shell lo faccio variare su
% alcuni valori tenendo fissi gli altri, ricalcolo eps_mix e grafico
% permittivita' e conducibilita' della sospensione.
sens = { 'eps_mem', [6 7 8 9 10]*eps0,           '\epsilon_{mem}/\epsilon_0', eps0;
        'sig_mem', [8e-8 8e-6 8e-5 2e-4],        '\sigma_{mem} [S/m]',       1;
        'eps_ne',  [20 40 60]*eps0,              '\epsilon_{ne}/\epsilon_0', eps0;
        'sig_ne',  [4e-6 4e-5 4e-4 4e-3],        '\sigma_{ne} [S/m]',        1;
        'r_np',    [3 4 4.67 5.5]*1e-6,          'r_{np} [\mum]',            1e-6;
        'sig_np',  [0.2 0.5 1 2],                '\sigma_{np} [S/m]',        1;
        'sig_cyt', [0.2 0.5 1 2],                '\sigma_{cyt} [S/m]',       1;
        'phi',     [0.05 0.1 0.2],               '\phi',                     1 };
figure('Name', 'b sensibilita parametri', 'Position', [50 50 1200 900])
for i = 1:size(sens, 1)
    subplot(4, 2, i)
    vals = sens{i, 2};
    for v = vals
        dsv = ds;  dsv.(sens{i,1}) = v;
        em  = double_shell_mix(dsv, wb);
        yyaxis left;  semilogx(fb/1e6, real(em)/eps0/100, '-', 'LineWidth', 1.2); hold on
        yyaxis right; semilogx(fb/1e6, -imag(em).*wb, '-', 'LineWidth', 1.2); hold on
    end
    yyaxis left;  ylabel('eps_{mix}/100');  yyaxis right; ylabel('sig_{mix}')
    grid on; xlim([1e-2 1e2])
    title(sprintf('%s = %s', sens{i,3}, mat2str(vals/sens{i,4}, 3)), 'FontSize', 9)
    if i >= 7, xlabel('Frequenza [MHz]'); end
end
sgtitle('Effetto dei parametri sul modello double-shell (le curve seguono l''ordine dei valori)')

%% === SALVATAGGIO FIGURE ===
% Procedimento: salvo tutte le figure in PNG nella cartella figs/.
if ~exist('figs', 'dir'), mkdir('figs'); end
figHandles = findobj('Type', 'figure');
for k = 1:numel(figHandles)
    nome = regexprep(regexprep(lower(figHandles(k).Name), '[^a-z0-9]+', '_'), '^_|_$', '');
    exportgraphics(figHandles(k), fullfile('figs', [nome '.png']), 'Resolution', 200);
end

%% === FUNZIONI LOCALI ===
% Procedimento: eps_c() costruisce eps* = eps - j sig/omega; single_shell() e
% single_shell_esatto() danno la eps* di una sfera con guscio;
% double_shell_mix() applica in sequenza nucleo, citoplasma, membrana e MMT;
% findpeaks_semplice() trova i massimi locali.
function e = eps_c(sig, eps, omega)
% permittivita' complessa eps* = eps + sig/(j omega)
e = eps - 1j*sig./omega;
end

function e_cell = single_shell(e_int, e_mem, r, d)
% single-shell per membrana sottile (d << r), slide ECM&MMT:
%   eps_cell = eps_int * chi/(1 + chi),  chi = (eps_mem/d)/(eps_int/r)
chi = (e_mem/d)./(e_int/r);
e_cell = e_int.*chi./(1 + chi);
end

function e_cell = single_shell_esatto(e_int, e_mem, r, d)
% formula esatta del guscio sferico (Irimajiri 1979), nu = ((r-d)/r)^3
nu = ((r - d)/r)^3;  E = e_int./e_mem;
e_cell = e_mem.*(2*(1 - nu) + (1 + 2*nu)*E)./((2 + nu) + (1 - nu)*E);
end

function [eps_mix, e_cell] = double_shell_mix(p, omega)
% Double-shell (appunti di lezione):
%  I)  nucleo: nucleoplasma + involucro nucleare  -> sfera omogenea eps_nuc
%  II) nucleo immerso nel citoplasma (Maxwell, frazione phi_n) -> eps_int
%  III) membrana plasmatica attorno a eps_int     -> eps_cell
%  infine MMT: sospensione di cellule con frazione di volume phi
e_np  = eps_c(p.sig_np,  p.eps_np,  omega);
e_ne  = eps_c(p.sig_ne,  p.eps_ne,  omega);
e_cyt = eps_c(p.sig_cyt, p.eps_cyt, omega);
e_mem = eps_c(p.sig_mem, p.eps_mem, omega);
e_med = eps_c(p.sig_med, p.eps_med, omega);
e_nuc = single_shell(e_np, e_ne, p.r_np, p.d_ne);                       % I
phi_n = (p.r_np/(p.r_cell - p.d_mem))^3;                                % volume del nucleo nel citoplasma
f_n   = (e_nuc - e_cyt)./(e_nuc + 2*e_cyt);
e_int = e_cyt.*(1 + 2*phi_n*f_n)./(1 - phi_n*f_n);                      % II
e_cell = single_shell(e_int, e_mem, p.r_cell, p.d_mem);                 % III
f_c   = (e_cell - e_med)./(e_cell + 2*e_med);
eps_mix = e_med.*(1 + 2*p.phi*f_c)./(1 - p.phi*f_c);                    % MMT
end

function [pk, ipk] = findpeaks_semplice(y)
% massimi locali stretti (senza Signal Processing Toolbox)
ipk = find(y(2:end-1) > y(1:end-2) & y(2:end-1) > y(3:end)) + 1;
pk  = y(ipk);
end
