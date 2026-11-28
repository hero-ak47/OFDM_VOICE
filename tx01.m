%% =====================================================================
%  OFDM VOICE TRANSMITTER  (ghi am -> Codec2 -> FEC -> QPSK OFDM -> loa)
%
%   - Ghi am (hoac doc file wav) o 8 kHz
%   - Nen bang Codec2 (c2enc) -> file .bit
%   - FEC convolutional 1/2 (K=7) + interleaver + scrambler
%   - OFDM: 160 SC (+-2.5 kHz quanh fc), 40 pilot + 120 data, QPSK
%   - 240 bit/symbol, symbol = 256+64 mau @8k = 40 ms -> 6 kbps tho
%     -> sau FEC ~3 kbps (du cho Codec2 2400/3200)
%   - Can: Communications Toolbox (convenc, poly2trellis), codec2 (c2enc)
%% =====================================================================

clear; clc; close all;
setenv('PATH', ['C:\msys64\ucrt64\bin;' getenv('PATH')]);   % DLL cua MSYS2
c2enc = '"C:\msys64\home\ADMIN\codec2\build\src\c2enc.exe"';
c2dec = '"C:\msys64\home\ADMIN\codec2\build\src\c2dec.exe"';
%% ==================== CHE DO NGUON ==================================

srcMode = 'record';          % 'record' / 'file'
srcFile = 'input_voice.wav'; % dung khi srcMode = 'file'
recDur  = 0.25;                 % giay (ngan thi nhanh, 5-10 s la hop ly)

c2rate  = '3200';            % 3200 2400 1600 1400 1300 1200 700C


%% ==================== THAM SO HE THONG ==============================

Fs_bb  = 8000;
Fs_dac = 48000;
Lup    = Fs_dac/Fs_bb;       % 6
N      = 256;
CP     = 64;                 % phong tuong 8 ms; tang len 96 neu phong vang
fc     = 14000;
df     = Fs_bb/N;            % 31.25 Hz

kUsed = [-80:-1, 1:80];      % 160 SC, bo DC
bin   = mod(kUsed, N) + 1;

isP      = mod(kUsed, 4) == 0;   % pilot moi 4 SC (k = +-4, +-8, ..., +-80)
pilotPos = find(isP);
dataPos  = find(~isP);
nP = numel(pilotPos);            % 40
nD = numel(dataPos);             % 120
bitsPerSym = 2*nD;               % QPSK: 240

rng(3);
pilotVal = 1 - 2*randi([0 1], nP, 1);   % pilot BPSK ngau nhien (giam PAPR)

%% ==================== GHI AM / DOC FILE =============================

if strcmp(srcMode, 'record')
    rec = audiorecorder(Fs_bb, 16, 1);
    input(sprintf('Nhan Enter roi noi trong %d s... ', recDur), 's');
    fprintf('>>> DANG GHI AM...\n');
    recordblocking(rec, recDur);
    fprintf('>>> Xong.\n');
    x = getaudiodata(rec, 'double');
else
    [x, fs] = audioread(srcFile);
    x = x(:,1);
    if fs ~= Fs_bb
        x = resample(x, Fs_bb, fs);    % can Signal Processing Toolbox
    end
end

x = x / (max(abs(x)) + eps) * 0.9;
audiowrite('voice_tx_input.wav', x, Fs_bb);

fid = fopen('voice_tx_input.raw', 'w');
fwrite(fid, round(x*32767), 'int16');
fclose(fid);

%% ==================== CODEC2 ========================================

st = system(sprintf('%s %s voice_tx_input.raw voice_tx.bit', c2enc, c2rate));
if st ~= 0
    error('Khong chay duoc c2enc. Cai codec2 va them vao PATH (hoac sua bien c2enc).');
end

% Giai ma thu ngay tai TX de co file "chat luong ly tuong" so sanh
st = system(sprintf('%s %s voice_tx.bit voice_tx_ref.raw', c2dec, c2rate));
if st == 0
    fid = fopen('voice_tx_ref.raw', 'r');
    v = fread(fid, inf, 'int16'); fclose(fid);
    audiowrite('voice_ref_codec2.wav', v/32768, Fs_bb);
end

fid = fopen('voice_tx.bit', 'r');
data = fread(fid, inf, 'uint8'); fclose(fid);

numBytes = numel(data);
bits = reshape(dec2bin(data, 8).' - '0', [], 1);
nb   = numel(bits);

fprintf('Codec2 %s bps: %d byte (%d bit)\n', c2rate, numBytes, nb);

%% ==================== FEC + INTERLEAVER + SCRAMBLER =================

trellis = poly2trellis(7, [171 133]);
coded   = convenc([bits; zeros(6,1)], trellis);   % them 6 bit duoi de ket thuc trellis
coded   = coded(:);
nc      = numel(coded);

nSym  = ceil(nc / bitsPerSym);
total = nSym * bitsPerSym;
coded = [coded; zeros(total - nc, 1)];

rng(7);  perm = randperm(total).';
rng(5);  scr  = randi([0 1], total, 1);

txStream = mod(coded(perm) + scr, 2);

%% ==================== PREAMBLE CHIRP ================================

chirp_dur = 0.05;
Lc  = round(chirp_dur*Fs_bb);
t_c = (0:Lc-1).' / Fs_bb;
f0 = -800;  f1 = 800;
c_phase = 2*pi * (f0*t_c + (f1-f0)/(2*chirp_dur) * t_c.^2);
win     = 0.5 - 0.5*cos(2*pi*(0:Lc-1).'/(Lc-1));
syncSym = exp(1j*c_phase) .* win;

%% ==================== DATA SYMBOLS ==================================

dBits     = reshape(txStream, bitsPerSym, nSym);
symbolLen = N + CP;
dataSyms  = zeros(symbolLen*nSym, 1);

for s = 1:nSym
    X = zeros(N, 1);
    X(bin(isP))  = pilotVal;
    X(bin(~isP)) = qpskMap(dBits(:, s));
    dataSyms((s-1)*symbolLen+1 : s*symbolLen) = ofdmMod(X, N, CP);
end

fprintf('So OFDM symbol = %d (%.2f s)\n', nSym, nSym*symbolLen/Fs_bb);

%% ==================== GHEP KHUNG ====================================

guardLen = round(Fs_bb * 0.2);
gapLen   = round(Fs_bb * 0.02);

tx_bb = [zeros(guardLen,1); syncSym; zeros(gapLen,1); dataSyms; zeros(guardLen,1)];

%% ==================== UPSAMPLE + UPCONVERT ==========================

Nfilt    = 96;
h_interp = Lup * fir1(Nfilt-1, 1/Lup);

tx_up = zeros(length(tx_bb)*Lup, 1);
tx_up(1:Lup:end) = tx_bb;
tx_up = filter(h_interp, 1, tx_up);

n       = (0:length(tx_up)-1).';
tx_pass = real(tx_up .* exp(1j*2*pi*fc/Fs_dac*n));
tx_pass = 0.8 * tx_pass / max(abs(tx_pass));

txDuration = length(tx_pass)/Fs_dac;

%% ==================== LUU FILE ======================================

audiowrite(fullfile(pwd,'ofdm_tx_signal.wav'), tx_pass, Fs_dac, 'BitsPerSample', 24);

save(fullfile(pwd,'ofdm_tx_ref.mat'), ...
    'Fs_bb','Fs_dac','Lup','N','CP','fc','df', ...
    'kUsed','bin','isP','pilotPos','dataPos','nP','nD','pilotVal','bitsPerSym', ...
    'syncSym','gapLen','txStream','scr','perm','nSym','nb','nc','numBytes', ...
    'bits','c2rate','Nfilt','h_interp','txDuration');

%% ==================== PHAT QUA LOA ==================================

fprintf('\n>>> Bat RX (mode record) truoc, roi nhan ENTER o day de phat (%.1f s).\n', txDuration);
pause;
sound(tx_pass, Fs_dac);
pause(txDuration + 0.5);
fprintf('Phat xong!\n');

%% ==================== HAM PHU =======================================

function s = ofdmMod(X, N, CP)
    x = ifft(X) * sqrt(N);
    s = [x(end-CP+1:end); x];
end

function s = qpskMap(b)
    % bit1 -> I, bit2 -> Q ; 0 -> +, 1 -> -
    b = reshape(b, 2, []);
    s = ((1 - 2*b(1,:)) + 1j*(1 - 2*b(2,:))).' / sqrt(2);
end
