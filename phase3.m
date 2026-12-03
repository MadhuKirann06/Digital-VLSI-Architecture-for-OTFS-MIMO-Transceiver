%% =========================================================================
%  PROJECT: Digital VLSI Architecture for OTFS-MIMO Transceivers
%  MODULE : STAGE 3 - Hardware Co-Verification & Metric Evaluation
%  AUTHOR : MADHUKIRAN MURUGAN
% =========================================================================
clc; clear; close all;

%% 1. Framing Parameters & File Ingestion
N_subcarriers = 128;     % Delay subcarriers (N)
M_timeslots   = 32;      % Doppler timeslots (M)
TOTAL_SAMPLES = N_subcarriers * M_timeslots; % 4096 Complex Samples
SCALE_FACTOR  = 2^12;    % Q4.12 Fixed-Point Scale Factor (4096)

fprintf('------------------------------------------------------------\n');
fprintf('   STAGE 3: HARDWARE CO-VERIFICATION & METRIC EVALUATION    \n');
fprintf('------------------------------------------------------------\n');

% Open Hex Data Files
fid_ref = fopen('matlab_reference.txt', 'r');
fid_rtl = fopen('verilog_output.txt', 'r');

if fid_ref == -1
    error('[ERROR] Unable to open "matlab_reference.txt". Ensure it is uploaded to your MATLAB Online Files folder.');
end
if fid_rtl == -1
    error('[ERROR] Unable to open "verilog_output.txt". Ensure it is uploaded to your MATLAB Online Files folder.');
end

ref_raw = textscan(fid_ref, '%s', 'Delimiter', '\n');
rtl_raw = textscan(fid_rtl, '%s', 'Delimiter', '\n');
fclose(fid_ref); 
fclose(fid_rtl);

%% 2. Sanitize and Extract Valid 8-Character Hex Vectors
ref_clean = {};
for i = 1:length(ref_raw{1})
    str = strtrim(char(ref_raw{1}{i}));
    str_hex_only = regexprep(str, '[^0-9a-fA-F]', '');
    if length(str_hex_only) >= 8
        ref_clean{end+1} = str_hex_only(1:8); %#ok<AGROW>
    end
end

rtl_clean = {};
for i = 1:length(rtl_raw{1})
    str = strtrim(char(rtl_raw{1}{i}));
    str_hex_only = regexprep(str, '[^0-9a-fA-F]', '');
    if length(str_hex_only) >= 8
        rtl_clean{end+1} = str_hex_only(1:8); %#ok<AGROW>
    end
end

if length(ref_clean) < TOTAL_SAMPLES || length(rtl_clean) < TOTAL_SAMPLES
    error('[ERROR] Found fewer than 4096 valid hex lines. Reference: %d lines, RTL Output: %d lines.', ...
        length(ref_clean), length(rtl_clean));
end

%% 3. Hex String Decoding to Signed Q4.12 Floating-Point Representation
ref_cplx = zeros(TOTAL_SAMPLES, 1);
rtl_cplx = zeros(TOTAL_SAMPLES, 1);

for k = 1:TOTAL_SAMPLES
    r_hex = ref_clean{k};
    v_hex = rtl_clean{k};
    
    % Decode MATLAB Reference Vector (16-bit Signed Real + 16-bit Signed Imag)
    r_re  = typecast(uint16(hex2dec(r_hex(1:4))), 'int16');
    r_im  = typecast(uint16(hex2dec(r_hex(5:8))), 'int16');
    ref_cplx(k) = (double(r_re) + 1i * double(r_im)) / SCALE_FACTOR;
    
    % Decode Verilog Hardware Output Vector
    v_re  = typecast(uint16(hex2dec(v_hex(1:4))), 'int16');
    v_im  = typecast(uint16(hex2dec(v_hex(5:8))), 'int16');
    rtl_cplx(k) = (double(v_re) + 1i * double(v_im)) / SCALE_FACTOR;
end

%% 4. Error Metrics Calculation (SQNR & EVM)
error_vec = rtl_cplx - ref_cplx;
signal_power = sum(abs(ref_cplx).^2);
noise_power  = sum(abs(error_vec).^2);

if noise_power == 0
    SQNR_dB = Inf;
    EVM_percent = 0.0;
    fprintf('\n[VERIFICATION SUCCESS] Bit-Exact Match! Zero Hardware Quantization Noise.\n');
else
    SQNR_dB = 10 * log10(signal_power / noise_power);
    EVM_percent = (sqrt(noise_power / TOTAL_SAMPLES) / max(abs(ref_cplx))) * 100;
end

fprintf('Total Evaluated Frame Samples : %d Complex Points\n', TOTAL_SAMPLES);
fprintf('Signal-to-Quantization Noise  : %.2f dB\n', SQNR_dB);
fprintf('Error Vector Magnitude (EVM)   : %.4f %%\n', EVM_percent);
fprintf('------------------------------------------------------------\n');

%% 5. Visual Diagnostic Plots & Image Export
fig_stage3 = figure('Name', 'Stage 3: Physical-Layer Hardware Co-Verification', 'Color', 'w');

% Plot A: Constellation Overlay Alignment
subplot(1, 2, 1);
plot(real(ref_cplx), imag(ref_cplx), 'bo', 'LineWidth', 1.5, 'MarkerSize', 8); hold on;
plot(real(rtl_cplx), imag(rtl_cplx), 'r+', 'LineWidth', 1.2, 'MarkerSize', 6);
grid on; axis square;
title('16-QAM Constellation Overlay Alignment', 'FontSize', 11);
xlabel('In-Phase (I)', 'FontSize', 10);
ylabel('Quadrature (Q)', 'FontSize', 10);
legend('MATLAB Golden Reference', 'Verilog RTL Hardware Output', 'Location', 'northeast');

% Plot B: Sample-by-Sample Error Vector Magnitude
subplot(1, 2, 2);
stem(1:TOTAL_SAMPLES, abs(error_vec), 'r', 'Marker', 'none', 'LineWidth', 1);
grid on; axis square;
title('Point-by-Point Error Vector Magnitude', 'FontSize', 11);
xlabel('Sample Index (1 to 4096)', 'FontSize', 10);
ylabel('Absolute Error Magnitude |e[k]|', 'FontSize', 10);
ylim([-0.1, 1]);

% --- EXPORT HIGH-RESOLUTION GRAPHIC FOR IEEE PAPER ---
exportgraphics(fig_stage3, 'OTFS_Stage3_Coverification_Plot.png', 'Resolution', 300);
fprintf('✔ Exported high-resolution graphic: "OTFS_Stage3_Coverification_Plot.png"\n');