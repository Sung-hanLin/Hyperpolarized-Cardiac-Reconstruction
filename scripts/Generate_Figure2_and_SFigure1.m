% =========================================================================
% SCRIPT: Generate_Figure2_and_SFigure1.m
% 
% Description:
%   Generates Figure 2 and Supplementary Figure 1 for the manuscript.
%   This script simulates the hemodynamic signal of hyperpolarized [1-13C]
%   pyruvate and models the signal modulation artifacts caused by cardiac 
%   phase misalignment due to heart rate (HR) variability.
%
% Core Logic:
%   1. Loads simulated/phantom LV volume data.
%   2. Automatically calibrates physiological phases: locks End-Diastole (ED)
%      to phi = 0 and sets End-Systole (ES) as the starting phase.
%   3. Builds a Fourier model of the ventricular volume.
%   4. Simulates unaligned dynamic signals across various physiological HRs.
%
% Author: Sung-Han Lin, et al.
% =========================================================================

clear; clc; close all;

%% 1. Load Data & Physiological Phase Calibration
fprintf('Loading segmentation data and performing physiological phase calibration...\n');

% Load synthetic/phantom 3D mask data (20 cardiac frames)
data_file = 'MRXCAT_cine_SA_20frames.mat';
if ~isfile(data_file)
    error('File %s not found. Please ensure it is in the current directory.', data_file);
end
load(data_file, 'msk_3d_final');

% Calculate LV Volume (assuming mask value 5 is LV blood pool)
voxel_vol_mL = 0.001; 
vol_LV_mL = squeeze(sum(sum(msk_3d_final == 5, 1), 2)) * voxel_vol_mL;

% --- Calibration Step A: Align ED to phi = 0 ---
[~, ed_idx] = max(vol_LV_mL); % Find End-Diastole (maximum volume)
% Circshift array so ED becomes the first element (Index 1)
vol_LV_calibrated = circshift(vol_LV_mL, -(ed_idx - 1));

% --- Calibration Step B: Identify physiological ES phase ---
[~, es_idx] = min(vol_LV_calibrated); % Find End-Systole (minimum volume)

% Create phase array from 0 to 0.95
phases_idx = (1:20)';
phi_data = (phases_idx - 1) / 20; 

% Determine precise ES phase (Target Phase for simulation)
startPhase = phi_data(es_idx);
fprintf('>> Calibration complete: ED locked at phi=0, ES falls at phi=%.2f\n', startPhase);

% Build Fourier model for the calibrated LV volume
ft = fittype('fourier2');
opts = fitoptions('Method', 'NonlinearLeastSquares', ...
                  'StartPoint', [0 0 0 0 0 2*pi], ...
                  'Lower', [-Inf -Inf -Inf -Inf -Inf 2*pi], ...
                  'Upper', [ Inf  Inf  Inf  Inf  Inf 2*pi]);
fittedmodel = fit(phi_data, vol_LV_calibrated, ft, opts);

fprintf('Modulation model built. Starting heart rate artifact simulation...\n');

%% 2. Core Simulation Parameters
TR = 2000;         % Temporal resolution (ms)
NumTimeP = 80;     % Number of time points (acquisitions)
T1 = 30;           % T1 relaxation time of pyruvate (s)
PTT_ref = 6.7;     % Reference Pulmonary Transit Time (s)
HR_ref = 59;       % Reference Heart Rate (bpm)

%% 3. Generate Figure 2 (Standard HR range)
HRs_Fig2 = [45, 59, 73, 87, 101]; 
Generate_Simulation_Figure(HRs_Fig2, TR, NumTimeP, startPhase, T1, PTT_ref, HR_ref, fittedmodel, 'Figure 2', 'Figure2_Simulation');

%% 4. Generate Supplementary Figure 1 (Extended HR range)
HRs_SFig1 = [38, 52, 66, 80, 94]; 
Generate_Simulation_Figure(HRs_SFig1, TR, NumTimeP, startPhase, T1, PTT_ref, HR_ref, fittedmodel, 'Supplementary Figure 1', 'SFigure1_Simulation');

%% 5. Save Workspace Variables
fprintf('Saving simulation variables to Workspace_Simulation_Final.mat...\n');
save('Workspace_Simulation_Final.mat');
fprintf('Processing complete! Figures and workspace have been saved successfully.\n');


%% ========================================================================
%% HELPER FUNCTION: Core Plotting Logic
%% ========================================================================
function Generate_Simulation_Figure(HRs, TR, NumTimeP, startPhase, T1, PTT_ref, HR_ref, fittedmodel, fig_title, save_name)
    fprintf('Generating %s...\n', fig_title);
    
    fig_handle = figure('Name', fig_title, 'Color', 'w', 'Position', [50, 50, 2400, 800]);
    t_layout = tiledlayout(2, 5, 'TileSpacing', 'normal', 'Padding', 'compact');
    
    for i = 1:length(HRs)
        current_HR = HRs(i);
        PTT = PTT_ref * (HR_ref / current_HR);
        RR_ms = (60 / current_HR) * 1000;
        raw_ratio = TR / RR_ms;
        phase_drift = raw_ratio - floor(raw_ratio);
        
        phases = zeros(NumTimeP, 1);
        phases(1) = startPhase; % Start sampling from ES
        for k = 1:NumTimeP-1
            next_ph = phases(k) + phase_drift;
            phases(k+1) = next_ph - floor(next_ph);
        end
        
        [results_sim] = Sim_Silent(TR, NumTimeP, PTT, T1);
        signal_ideal = results_sim.input_function_Total; 
        
        % Volume modulation: Normalized to ES (minimum volume)
        % Signal increases as phase drifts towards ED, and decreases towards ES.
        vols = fittedmodel(phases);
        norm_vols = vols ./ fittedmodel(startPhase); 
        signal_unaligned = signal_ideal .* norm_vols;
        
        % --- Top Row: Signal Intensity ---
        nexttile(i); hold on;
        p1 = plot(1:NumTimeP, signal_ideal, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Phase Aligned');
        p2 = plot(1:NumTimeP, signal_unaligned, 'b--', 'LineWidth', 1.5, 'DisplayName', 'Unaligned');
        title(sprintf('HR=%d bpm (PTT=%.1fs)', current_HR, PTT));
        xlim([0, NumTimeP]); ylim([0, 2.3]); 
        grid off; box off;
        set(gca, 'LineWidth', 1.5, 'TickDir', 'out', 'XTickLabel', []); 
        if i == 1
            ylabel('Signal intensity (a.u.)');
            lgd = legend([p1, p2], 'Location', 'northeast'); set(lgd, 'Box', 'off');
        else
            set(gca, 'YTickLabel', []);
        end
        hold off;
        
        % --- Bottom Row: Phase Drift ---
        nexttile(i + 5); hold on;
        yline(startPhase, 'r:', 'LineWidth', 2.0);
        plot(1:NumTimeP, phases, '-o', 'Color', 'b', 'LineWidth', 1.0, 'MarkerSize', 4, 'MarkerFaceColor', 'b');    
        title(sprintf('\\Delta\\phi = %.2f', phase_drift), 'FontWeight', 'normal'); 
        xlim([0, NumTimeP]); ylim([0, 1]);
        grid off; box off;
        set(gca, 'LineWidth', 1.5, 'TickDir', 'out'); 
        xlabel('Time Points');
        if i == 1
            ylabel('\phi');
        else
            set(gca, 'YTickLabel', []);
        end
        hold off;
    end
    
    % Standardize font settings for publications
    all_text = findall(fig_handle, '-property', 'FontName');
    set(all_text, 'FontName', 'Arial', 'FontSize', 16, 'FontWeight', 'bold');
    
    % Export figures
    savefig(fig_handle, [save_name, '.fig']);
    exportgraphics(fig_handle, [save_name, '.png'], 'Resolution', 600);
    exportgraphics(fig_handle, [save_name, '.tif'], 'Resolution', 600, 'ContentType', 'image');
end

%% ========================================================================
%% HELPER FUNCTION: Basic Hemodynamic Simulation (Sim_Silent)
%% ========================================================================
function [results] = Sim_Silent(TR_ms, NumTimeP, PTT, T1)
    experiment.kPL = 0.02; 
    experiment.std_noise = 0.005;
    acq.TR = TR_ms/1000;
    acq.N = NumTimeP;
    t = (1:acq.N)*acq.TR;

    % RV Input Function (Gamma-variate)
    Time_arrival_RV = 12; 
    Tp_arrival_RV = Time_arrival_RV/acq.TR;
    k_RV = 2; theta_RV = 1.5;
    input_function_RV = zeros(length(t),1);
    for tt = 1:acq.N
        if tt >= Tp_arrival_RV
            input_function_RV(tt,1) = (1/(gamma(k_RV)*theta_RV^k_RV)) * ...
                ((tt-Tp_arrival_RV)^(k_RV-1)) * exp(-(tt-Tp_arrival_RV)/theta_RV) * exp(-(tt-Tp_arrival_RV)/T1); 
        end
    end
    input_function_RV = input_function_RV/experiment.std_noise;
    input_function_RV = input_function_RV/max(input_function_RV,[],'all'); 

    % LV Input Function (Delayed and broadened)
    Time_arrival_LV = Time_arrival_RV + PTT;
    Tp_arrival_LV = Time_arrival_LV/acq.TR;
    k_LV = 4; theta_LV = 1.5;
    input_function_LV = zeros(length(t),1);
    for tt = 1:acq.N
        if tt >= Tp_arrival_LV
            input_function_LV(tt,1) = (1/(gamma(k_LV)*theta_LV^k_LV)) * ...
                ((tt-Tp_arrival_LV)^(k_LV-1)) * exp(-(tt-Tp_arrival_LV)/theta_LV) * exp(-(tt-Tp_arrival_LV)/T1); 
        end
    end
    input_function_LV = 1.6 * input_function_LV/experiment.std_noise;
    input_function_LV = input_function_LV/max(input_function_LV,[],'all'); 
    
    % Total Signal Superposition
    results.input_function_Total = input_function_RV + input_function_LV;
    results.input_function_Total = results.input_function_Total / max(results.input_function_Total,[],'all');
end