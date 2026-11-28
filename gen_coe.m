%% =====================================================================
%  gen_coe_voice.m  -  Thiet ke BPF + LPF cho OFDM VOICE (160 SC, +-2.5 kHz quanh fc) va xuat file .coe
%
%  Chuoi RX:  ADC 48 kHz -> BPF -> mixer (14 kHz) -> LPF_I/LPF_Q -> ↓6 -> 8 kHz
%    BPF : thong 11.3-16.7 kHz (OFDM chiem 11.5-16.5 kHz), chan <= 9 kHz va >= 19 kHz
%    LPF : thong 0-2.6 kHz (data den +-2.516 kHz), chan >= 5.4 kHz
%          (>= 5.5 kHz la vung se gap vao +-2.5 kHz sau khi ↓6, nen day la gioi han tren cua bang chuyen tiep)
%    LPF co do loi 2 (nhu h_aa = 2*fir1(...) trong rx.m, vi nhan thuc voi exp(-j..) lam bien do con 1/2)
%
%  Can: Signal Processing Toolbox (firpm, freqz). Tuy chon: ofdm_tx_ref.mat + ofdm_tx_signal.wav de chay thu chuoi.
%  Cac file .coe cu cua project (tuy chon) de KHOP DO LOI so nguyen, giu nguyen cat bit phia sau va nguong detector.
%% =====================================================================
clear; clc; close all;

%% ==================== THAM SO =======================================
Fs = 48000;  fc = 14000;  Lup = 6;

coeBits = 16;                 % do rong he so trong FIR Compiler (signed)
nTapsB  = 63;                 % so tap BPF (le -> pha tuyen tinh, doi xung)
nTapsL  = 63;                 % so tap LPF

bpf.stopLo = 9000;   bpf.passLo = 11300;  bpf.passHi = 16700;  bpf.stopHi = 19000;
bpf.rip_dB = 1.0;    bpf.att_dB = 50;     % ty le trong so ripple/chan (khong phai cam ket cung)

lpf.pass   = 2600;   lpf.stop   = 5400;
lpf.rip_dB = 0.5;    lpf.att_dB = 60;
lpf.gain   = 2;               % do loi DC (dung 2 nhu rx.m)

% Khop do loi voi file .coe cu (de '' neu khong dung).  BPF khop |H(fc)|, LPF khop |H(0)|
oldBPF = 'bpf_ofdm_fir.coe';
oldLPF = 'lpf_ofdm_fir.coe';

outBPF = 'bpf_voice.coe';
outLPF = 'lpf_voice.coe';

runChainTest = true;          % chay thu BER bang ofdm_tx_signal.wav (neu co)
symBackoff   = 8;

%% ==================== THIET KE BPF ==================================
[dpB, dsB] = devs(bpf.rip_dB, bpf.att_dB);
fB = [0 bpf.stopLo bpf.passLo bpf.passHi bpf.stopHi Fs/2] / (Fs/2);
aB = [0 0 1 1 0 0];
wB = [1/dsB  1/dpB  1/dsB];
hB = firpm(nTapsB-1, fB, aB, wB);
hB = hB / abs(freqz(hB, 1, fc, Fs));                    % do loi 1 tai fc

%% ==================== THIET KE LPF ==================================
[dpL, dsL] = devs(lpf.rip_dB, lpf.att_dB);
fL = [0 lpf.pass lpf.stop Fs/2] / (Fs/2);
aL = [1 1 0 0];
wL = [1/dpL  1/dsL];
hL = firpm(nTapsL-1, fL, aL, wL);
hL = lpf.gain * hL / sum(hL);                           % do loi DC = lpf.gain

%% ==================== LUONG TU HOA SO NGUYEN ========================
[cB, sB, modeB] = quantCoe(hB, coeBits, fc, Fs, oldBPF);
[cL, sL, modeL] = quantCoe(hL, coeBits, 0,  Fs, oldLPF);

writecoe(outBPF, cB);
writecoe(outLPF, cL);

%% ==================== KIEM TRA DAP UNG ==============================
[HB, f] = freqz(cB/sB, 1, 16384, Fs);   HBdb = 20*log10(abs(HB) + 1e-12);
[HL, ~] = freqz(cL/sL, 1, 16384, Fs);   HLdb = 20*log10(abs(HL) + 1e-12) - 20*log10(lpf.gain);

inB = f >= 11500 & f <= 16500;
stB = f <= bpf.stopLo | f >= bpf.stopHi;
inL = f <= 2520;
stL = f >= lpf.stop;

fprintf('\n================ KET QUA ================\n');
fprintf('BPF (%d tap, he so max |int| = %d, %s)\n', nTapsB, max(abs(cB)), modeB);
fprintf('   ripple trong 11.5-16.5 kHz : %.3f dB\n', max(HBdb(inB)) - min(HBdb(inB)));
fprintf('   suy hao ngoai bang (<=9k, >=19k) so voi bang thong : %.1f dB\n', mean(HBdb(inB)) - max(HBdb(stB)));
fprintf('   do tre nhom = %d mau @48k\n', (nTapsB-1)/2);
fprintf('LPF (%d tap, he so max |int| = %d, %s)\n', nTapsL, max(abs(cL)), modeL);
fprintf('   ripple trong 0-2.52 kHz : %.3f dB\n', max(HLdb(inL)) - min(HLdb(inL)));
fprintf('   suy hao tai 2.5 kHz so voi DC : %.3f dB\n', interp1(f, HLdb, 2500));
fprintf('   suy hao >= 5.4 kHz        : %.1f dB\n', -max(HLdb(stL)));
fprintf('   do tre nhom = %d mau @48k\n', (nTapsL-1)/2);
fprintf('\nCau hinh FIR Compiler (moi file):\n');
fprintf('   Coefficient Source = COE File ; Signed ; Fixed Point ; Coefficient Width = %d\n', coeBits);
fprintf('   BPF : Fractional bits = %.2f (he so nguyen = float * %.1f), do loi nguyen tai fc  = %.1f\n', log2(sB), sB, abs(freqz(cB,1,fc,Fs)));
fprintf('   LPF : Fractional bits = %.2f (he so nguyen = float * %.1f), do loi nguyen tai DC  = %.1f\n', log2(sL), sL, sum(cL));
fprintf('   Dat Filter Type/Symmetric theo he so (doi xung le) neu IP cho phep, GIU NGUYEN cac thong so toc do/decimation cua IP cu.\n');
fprintf('Da ghi: %s , %s\n', outBPF, outLPF);

figure('Name','BPF / LPF cho voice','Position',[100 100 1100 700]);
subplot(2,1,1);
plot(f/1000, HBdb); grid on; xlim([0 24]); ylim([-100 5]); hold on;
vline(11.5,'g--'); vline(16.5,'g--'); vline(bpf.stopLo/1000,'r:'); vline(bpf.stopHi/1000,'r:');
title(sprintf('BPF %d tap (xanh: bang OFDM 11.5-16.5 kHz)', nTapsB)); xlabel('kHz'); ylabel('dB');
subplot(2,1,2);
plot(f/1000, HLdb); grid on; xlim([0 12]); ylim([-100 5]); hold on;
vline(2.5,'g--'); vline(lpf.stop/1000,'r:');
title(sprintf('LPF %d tap (xanh: +-2.5 kHz, do: bat dau chan %.1f kHz)', nTapsL, lpf.stop/1000)); xlabel('kHz'); ylabel('dB');

%% ==================== CHAY THU CHUOI (tuy chon) =====================
if runChainTest && exist('ofdm_tx_ref.mat','file') && exist('ofdm_tx_signal.wav','file')
    R = load('ofdm_tx_ref.mat');
    [x, ~] = audioread('ofdm_tx_signal.wav');  x = x(:,1);
    sim_delays = [0 15 35 60];  sim_gains = [1 .5 .3 .15];
    h_ch = zeros(max(sim_delays)+1, 1);  h_ch(sim_delays+1) = sim_gains;
    y0 = filter(h_ch, 1, x);

    hBase = 2 * fir1(R.Nfilt-1, 1/Lup);                % bo loc dang dung trong rx.m (khong co BPF)
    hBnew = cB / sB;   hLnew = cL / sL;                % bo loc moi sau luong tu

    fprintf('\nChay thu chuoi (pre-FEC BER, cung toc nhieu):\n');
    fprintf('  SNR  | rx.m (fir1, khong BPF) | BPF+LPF moi (luong tu)\n');
    for snr = [20 12 8]
        rng(42);
        y = y0 + sqrt(mean(y0.^2)/10^(snr/10)) * randn(size(y0));
        b0 = chainBER(y, [],    hBase, R, symBackoff, fc, Fs, Lup);
        b1 = chainBER(y, hBnew, hLnew, R, symBackoff, fc, Fs, Lup);
        fprintf('  %2d dB |  %.4f                |  %.4f\n', snr, b0, b1);
    end
    fprintf('Ky vong: cot moi <= cot rx.m (hoac xap xi). Cao hon nhieu -> xem lai tham so/so tap.\n');
else
    fprintf('\n(Bo qua chay thu chuoi: can ofdm_tx_ref.mat va ofdm_tx_signal.wav)\n');
end

fprintf('\nNHAC LAI: doi bo loc -> chay lai preamble_bittrue_hw.m de cap nhat E_MIN, THR_LO, THR_HI, DATA_OFFSET.\n');

%% =====================================================================
%                           HAM PHU
%% =====================================================================

function vline(x, sty)
    yl = ylim;  plot([x x], yl, sty);
end

function [dp, ds] = devs(rip_dB, att_dB)
    dp = (10^(rip_dB/20) - 1) / (10^(rip_dB/20) + 1);   % do lech bang thong
    ds = 10^(-att_dB/20);                               % do lech bang chan
end

function [ci, s, mode] = quantCoe(h, bits, refFreq, Fs, oldFile)
    h = h(:).';
    s = 2^floor(log2((2^(bits-1) - 1) / max(abs(h))));  % mac dinh: luy thua 2 lon nhat con vua do rong
    mode = 'do loi theo luy thua 2';
    if ~isempty(oldFile) && exist(oldFile, 'file')
        co   = readcoe(oldFile);
        gOld = abs(freqz(co(:).', 1, refFreq, Fs));
        gNew = abs(freqz(h, 1, refFreq, Fs));
        s    = gOld / gNew;                             % khop do loi so nguyen voi file cu
        mode = sprintf('khop do loi file cu %s', oldFile);
    end
    ci = round(h * s);
    if max(abs(ci)) > 2^(bits-1) - 1
        warning('He so vuot %d bit khi khop do loi cu (max %d). Tang coeBits hoac bo khop do loi.', bits, max(abs(ci)));
    end
end

function c = readcoe(fn)
    t = fileread(fn);
    t = t(strfind(lower(t), 'coefdata'):end);
    t = regexprep(t, '^[^=]*=', '');
    t = regexprep(t, '[;,\s]', ' ');
    c = sscanf(t, '%f');
end

function writecoe(fn, c)
    c = round(c(:));
    fid = fopen(fn, 'w');
    fprintf(fid, '; FIR coefficients (%d tap, doi xung) sinh boi gen_coe_voice.m\n', numel(c));
    fprintf(fid, 'radix = 10;\ncoefdata =\n');
    fprintf(fid, '%d,\n', c(1:end-1));
    fprintf(fid, '%d;\n', c(end));
    fclose(fid);
end

function ber = chainBER(y, hB, hL, R, symBackoff, fc, Fs, Lup)
    y = y(:);
    if ~isempty(hB), y = filter(hB, 1, y); end
    n  = (0:numel(y)-1).';
    bb = filter(hL, 1, y .* exp(-1j*2*pi*fc/Fs*n));
    bb = bb(1:Lup:end);

    L  = numel(R.syncSym);  Es = sum(abs(R.syncSym).^2);
    c  = filter(flipud(conj(R.syncSym)), 1, bb);
    e  = filter(ones(L,1), 1, abs(bb).^2);
    M  = abs(c).^2 ./ (e*Es + 1e-3*max(e)*Es + eps);
    [~, pk] = max(M);

    symLen = R.N + R.CP;
    rp = pk + R.gapLen + 1 - symBackoff;
    kp = R.kUsed(R.pilotPos).';  kA = R.kUsed(:);
    err = 0;  cnt = 0;
    for s = 1:R.nSym
        if rp < 1 || rp + symLen - 1 > numel(bb), break; end
        seg = bb(rp+R.CP : rp+symLen-1);
        Y   = fft(seg) / sqrt(R.N);   Y = Y(R.bin);
        Hp  = Y(R.pilotPos) ./ R.pilotVal;
        dphi = angle(conj(Hp(1:end-1)) .* Hp(2:end));
        w    = abs(Hp(1:end-1)) .* abs(Hp(2:end));
        sl   = sum(w .* dphi ./ diff(kp)) / (sum(w) + eps);
        Hd   = Hp .* exp(-1j*sl*kp);
        Ha   = interp1(kp, Hd, kA, 'linear', 'extrap') .* exp(1j*sl*kA);
        Z    = Y(R.dataPos) .* conj(Ha(R.dataPos));
        r    = reshape([real(Z) imag(Z)].', [], 1);
        idx  = (s-1)*R.bitsPerSym + (1:R.bitsPerSym);
        err  = err + sum((r < 0) ~= R.txStream(idx));
        cnt  = cnt + R.bitsPerSym;
        rp   = rp + symLen;
    end
    ber = err / max(cnt, 1);
end
