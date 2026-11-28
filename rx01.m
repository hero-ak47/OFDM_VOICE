%% =====================================================================
%  OFDM VOICE RECEIVER  (thu het -> sync -> OFDM -> Viterbi -> Codec2 -> WAV)
%
%   - Thu/ doc toan bo tin hieu, xu ly offline (don gian, on dinh)
%   - Downconvert 14 kHz -> baseband, LPF, decimate 6
%   - Chirp matched filter -> sync
%   - Moi symbol: FFT -> kenh tu 40 pilot -> can bang -> soft QPSK
%   - Theo doi lech clock (timing) bang do doc pha pilot theo SC
%   - Descramble -> deinterleave -> Viterbi (soft) -> bytes -> c2dec -> wav
%% =====================================================================

clear; clc; close all;

%% ==================== CHE DO HOAT DONG ==============================

mode = 'file';       % 'record' / 'loopback' / 'sim' / 'file'

rxWavFile = 'ofdm_voice_rx_recorded.wav';
outWav    = 'voice_rx.wav';
setenv('PATH', ['C:\msys64\ucrt64\bin;' getenv('PATH')]);   % DLL cua MSYS2
c2dec = '"C:\msys64\home\ADMIN\codec2\build\src\c2dec.exe"';

sim_snr    = 20;
sim_delays = [0 15 35 60];
sim_gains  = [1 .5 .3 .15];

symBackoff = 8;        % lui diem FFT vao trong CP (mau baseband)

soft_K = 1.5;          % thang luong tu hoa soft = 0.7071*soft_K (thu 1, 1.5, 2, 3)

%% ==================== LOAD THAM SO TU TX =============================

if ~exist('ofdm_tx_ref.mat','file')
    error('Khong thay ofdm_tx_ref.mat! Chay TX truoc.');
end
load('ofdm_tx_ref.mat');

fprintf('=== OFDM Voice RX [mode: %s] ===\n', mode);

%% ==================== NGUON TIN HIEU ================================

switch mode
    case 'record'
        recDuration = ceil(txDuration) + 4;
        rec = audiorecorder(Fs_dac, 16, 1);
        fprintf('>>> DANG THU %d s... (hay phat TX ngay bay gio)\n', recDuration);
        recordblocking(rec, recDuration);
        y = getaudiodata(rec, 'double');
        ys = y / (max(abs(y)) + eps);
        audiowrite(rxWavFile, ys, Fs_dac, 'BitsPerSample', 24);
        fprintf('Da luu %s\n', rxWavFile);

    case 'loopback'
        [y, ~] = audioread('ofdm_tx_signal.wav');

    case 'sim'
        [y, ~] = audioread('ofdm_tx_signal.wav');
        rng(42);
        h_ch = zeros(max(sim_delays)+1, 1);
        h_ch(sim_delays+1) = sim_gains;
        y = filter(h_ch, 1, y(:,1));
        noiseP = mean(y.^2) / 10^(sim_snr/10);
        y = y + sqrt(noiseP)*randn(size(y));

    case 'file'
        [y, ~] = audioread(rxWavFile);

    otherwise
        error('Mode khong hop le.');
end
y = y(:,1);

%% ==================== FRONT-END =====================================

n    = (0:numel(y)-1).';
y_iq = y .* exp(-1j*2*pi*fc/Fs_dac*n);

h_aa   = 2 * fir1(Nfilt-1, 1/Lup);
y_filt = filter(h_aa, 1, y_iq);
bb     = y_filt(1:Lup:end);

%% ==================== SYNC (CHIRP) ==================================

L_sync = numel(syncSym);
E_sync = sum(abs(syncSym).^2);

corr_out   = filter(flipud(conj(syncSym)), 1, bb);
energy_out = filter(ones(L_sync,1), 1, abs(bb).^2);
M = abs(corr_out).^2 ./ (energy_out*E_sync + 1e-3*max(energy_out)*E_sync + eps);

[maxM, pk] = max(M);
fprintf('[SYNC] M = %.3f tai mau %d\n', maxM, pk);
if maxM < 0.3
    error('Khong tim thay preamble (M = %.3f). Kiem tra am luong / vi tri loa-mic.', maxM);
end

%% ==================== OFDM DEMOD ====================================

symLen = N + CP;
rp     = pk + gapLen + 1 - symBackoff;

kp = kUsed(pilotPos).';
kd = kUsed(dataPos).';
kA = kUsed(:);

rxRaw  = zeros(bitsPerSym, nSym);      % gia tri mem CHUA luong tu hoa (0 = trung tinh)
eqAll  = zeros(nD, nSym);
bTrack = nan(1, nSym);
Hmag   = nan(numel(kUsed), nSym);

nRef = 5;  bHist = [];  bRef = 0;  errAvg = 0;
nDec = 0;

for s = 1:nSym
    if rp < 1 || rp + symLen - 1 > numel(bb)
        warning('Het tin hieu o symbol %d/%d.', s, nSym);
        break;
    end

    seg = bb(rp+CP : rp+symLen-1);
    Yu  = fft(seg)/sqrt(N);
    Yu  = Yu(bin);

    % --- kenh tai pilot ---
    Hp = Yu(pilotPos) ./ pilotVal;

    % --- do doc pha theo SC (timing offset) ---
    dk    = diff(kp);
    dphi  = angle(conj(Hp(1:end-1)) .* Hp(2:end));
    w     = abs(Hp(1:end-1)) .* abs(Hp(2:end));
    slope = sum(w .* dphi ./ dk) / (sum(w) + eps);   % rad / SC
    bMeas = -slope * N / (2*pi);                     % so mau FFT dang lui truoc
    bTrack(s) = bMeas;

    % --- noi suy kenh sau khi bo doc pha tuyen tinh ---
    Hd   = Hp .* exp(-1j*slope*kp);
    Hall = interp1(kp, Hd, kA, 'linear', 'extrap') .* exp(1j*slope*kA);

    Hmag(:, s) = abs(Hall);

    % --- can bang (chi de ve chom sao) ---
    Xe = Yu(dataPos) ./ Hall(dataPos);
    eqAll(:, s) = Xe;

    % --- gia tri mem: Z = Y*conj(H) chia cho cong suat kenh TRUNG BINH cua symbol.
    %     SC bi fade (|H|^2 nho) cho |r| nho -> "khong chac", thay vi bi khuech dai nhieu
    Z   = Yu(dataPos) .* conj(Hall(dataPos));
    Hm2 = mean(abs(Hp).^2);
    Xw  = Z / Hm2;
    rxRaw(:, s) = reshape([real(Xw) imag(Xw)].', [], 1);

    % --- theo doi timing ---
    if s <= nRef
        bHist(end+1) = bMeas; %#ok<AGROW>
        if s == nRef, bRef = mean(bHist); end
        sh = 0;
    else
        errAvg = 0.9*errAvg + 0.1*(bMeas - bRef);
        sh = fix(errAvg);
        errAvg = errAvg - sh;
    end

    rp  = rp + symLen + sh;
    nDec = s;
end

fprintf('Da giai %d/%d symbol\n', nDec, nSym);

%% ==================== DESCRAMBLE / DEINTERLEAVE / VITERBI ===========

trellis = poly2trellis(7, [171 133]);
quant   = @(R, K) round(3.5 - 3.5*max(min(R/(0.7071*K), 1), -1));

rxSoft = quant(rxRaw, soft_K);
rs     = rxSoft(:);

preBER = mean((rs > 3.5) ~= txStream);

%% ---- phan bo loi theo symbol / theo SC (rs chua descramble) ----
err = (rs > 3.5) ~= txStream;
E   = reshape(err, bitsPerSym, nSym);
berSym = mean(E(:, 1:nDec), 1);
berSC  = squeeze(mean(mean(reshape(E(:, 1:nDec), 2, nD, nDec), 1), 3));

figure('Name','Phan bo loi','Position',[150 100 1000 800]);
subplot(3,1,1);
plot(berSym, '.-'); grid on; xlabel('Symbol'); ylabel('BER'); title('BER theo symbol');
subplot(3,1,2);
stem(kUsed(dataPos), berSC, 'filled'); grid on; xlabel('k'); ylabel('BER'); title('BER theo SC data');
subplot(3,1,3);
plot(kUsed, 20*log10(mean(Hmag(:, 1:nDec), 2) + eps), 'o-'); grid on;
xlabel('k'); ylabel('|H| (dB)'); title('Dap ung kenh trung binh');

%% ---- quet thang soft_K (dung bits tham chieu, chi de tinh chinh) ----
fprintf('\nQuet soft_K (post-FEC BER):\n');
for Kt = [1 1.5 2 3 4]
    qq = quant(rxRaw(:), Kt);
    qq(scr == 1) = 7 - qq(scr == 1);
    cc = zeros(numel(qq), 1);  cc(perm) = qq;
    dd = vitdec(cc(1:nc), trellis, 35, 'term', 'soft', 3);
    fprintf('  K = %.1f  ->  %.4g\n', Kt, mean(dd(1:nb) ~= bits));
end

%% ---- giai ma voi soft_K da chon ----
rs(scr == 1) = 7 - rs(scr == 1);
c = zeros(numel(rs), 1);
c(perm) = rs;

dec = vitdec(c(1:nc), trellis, 35, 'term', 'soft', 3);
rbits = dec(1:nb);
rbits = rbits(:);

postBER = mean(rbits ~= bits);

fprintf('\n============================================================\n');
fprintf('Pre-FEC  BER = %.4g\n', preBER);
fprintf('Post-FEC BER = %.4g  (%d / %d bit sai)\n', postBER, sum(rbits ~= bits), nb);
fprintf('============================================================\n');

%% ==================== BIT -> CODEC2 -> WAV ==========================

bytes = uint8(2.^(7:-1:0) * reshape(rbits, 8, []));

fid = fopen('voice_rx.bit', 'w');
fwrite(fid, bytes, 'uint8');
fclose(fid);

st = system(sprintf('%s %s voice_rx.bit voice_rx.raw', c2dec, c2rate));
voiceOK = false;
if st == 0
    fid = fopen('voice_rx.raw', 'r');
    v = fread(fid, inf, 'int16'); fclose(fid);
    v = v / 32768;
    audiowrite(outWav, v / (max(abs(v)) + eps) * 0.9, Fs_bb);
    fprintf('Da luu giong thu duoc: %s\n', outWav);
    voiceOK = true;
    sound(v / (max(abs(v)) + eps) * 0.9, Fs_bb);
else
    warning('Khong chay duoc c2dec. Da luu voice_rx.bit, hay giai ma thu cong.');
end

%% ==================== HIEN THI ======================================

figure('Name','OFDM Voice RX','Position',[100 100 1200 700]);

subplot(2,2,1);
plot(M); grid on; title('Chirp sync metric'); xlabel('Mau'); ylabel('M');

subplot(2,2,2);
e = eqAll(:, 1:nDec); e = e(:);
plot(real(e), imag(e), '.', 'MarkerSize', 4); grid on; axis equal;
xlim([-2 2]); ylim([-2 2]);
title(sprintf('QPSK (pre-FEC BER = %.2g)', preBER));

subplot(2,2,3);
plot(bTrack, '.-'); grid on;
title('Timing offset do duoc (mau)'); xlabel('Symbol'); ylabel('b');

subplot(2,2,4);
if voiceOK
    plot((0:numel(v)-1)/Fs_bb, v); grid on;
    title('Giong thu duoc'); xlabel('s');
else
    title('Chua co giong');
end
