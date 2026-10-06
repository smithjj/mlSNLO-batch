% This example demonstrates how to set up 2D-MIX-LP for a crystal made of several segments, each with its own
% length, effective nonlinear coefficient (deff), phase mismatch (Delta k), and birefringent walk off angles.
% It follows the structure of example_script_2d_mix_lp_cw.m: define every input parameter in a data structure,
% call snlo_2d_mix_lp_func with it, press the 'Accept' and 'Run' buttons programmatically, then load the output
% file and plot the results. The beams here are cw, but the same inputs apply to pulsed beams.
%
% How multiple crystal segments are specified:
%   mix_2d_lp_segment_lengths - length of each segment in mm (1 by N). With this field present,
%                               mix_2d_lp_crystal_length must be [sum of the segment lengths, N].
%                               (Without it, mix_2d_lp_crystal_length = [total length, N] means N equal segments.)
%   mix_2d_lp_deff            - deff of each segment in pm/V (1 by N); a single value is used for every segment.
%   mix_2d_lp_deltak          - Delta k of each segment in 1/mm (1 by N); a single value is used for every segment.
%                               The Delta k phase accumulates continuously from one segment to the next.
%   mix_2d_lp_wo_angles       - walk off angles in mrad, a 3 by N array: rows are red1, red2, blue and columns are
%                               segments. The angles, including their signs, are used just as entered: there is no
%                               automatic alternation of the walk off direction. (A 3 by 1 array or 3 element vector,
%                               one angle per wave, keeps the old behavior of alternating sign from segment to segment.)
%
% In the input window these appear as lists in the boxes, e.g. Crystal length "1; 2; 1.5; 1", Deff "2.01 -2.01 2.01 -1.5",
% Delta k "0 2 -1 0.5", and walk off angles (one box for each wave) "56 -56 40 -40".

%% define the inputs
segment_lengths = [1.0, 2.0, 2.0, 1.0];     % length of each of the 4 crystal segments (in mm)
segment_deff    = [2.01, 2.01, 2.01, 2.01];% deff of each segment (in pm/V)
segment_deltak  = [-0.3, -0.3, -0.3, -0.3];          % Delta k = k_blue - k_red1 - k_red2 of each segment (in 1/mm)
segment_wo      = [  0,   0,   0,   0;      % red1 walk off angle in each segment (in mrad)
                     0,   0,   0,   0;      % red2 walk off angle in each segment (in mrad)
                    56, -56,  56, -56];     % blue walk off angle in each segment (in mrad)

clear inputs
inputs.mix_2d_lp_wavelengths= [1000,1000,500];          % wavelengths (in nm)
inputs.mix_2d_lp_ref_inds   = [1.655,1.655,1.655];      % refractive indices
inputs.mix_2d_lp_phase      = [0,0,0];                  % input phases (in radians)
inputs.mix_2d_lp_input_refl = [0,0,0];                  % power reflectivity at crystal input face
inputs.mix_2d_lp_output_refl= [0,0,0];                  % power reflectivity at crystal output face
inputs.mix_2d_lp_crystal_losses = [0,0,0];              % linear absorption (in 1/mm)
inputs.mix_2d_lp_pulseenergy    = [15000,15000,0];         % input powers (in watts)
inputs.mix_2d_lp_pulse_durations= [0,0,0];              % input pulse durations of 0 for cw beams
inputs.mix_2d_lp_pulse_delays   = [0,0,0];              % input pulse delays relative to blue wave
inputs.mix_2d_lp_beam_diameters = 0.04*ones(3,2);       % input beam diameters (in fwhm mm); rows are red1, red2, blue; columns are in the walkoff direction and perpendicular to it
inputs.mix_2d_lp_supergaussian_coeff = [1,1,1];         % supergaussian coefficient for spatial input beam profile
inputs.mix_2d_lp_n2_red1    = [0,0,0];                  % red1 nonlinear refractive index (in sq. cm/W)
inputs.mix_2d_lp_n2_red2    = [0,0,0];                  % red2 nonlinear refractive index (in sq. cm/W)
inputs.mix_2d_lp_n2_blue    = [0,0,0];                  % blue nonlinear refractive index (in sq. cm/W)
inputs.mix_2d_lp_beta_red1  = [0,0,0];                  % red1 2-photon absorption coefficient (in cm/W)
inputs.mix_2d_lp_beta_red2  = [0,0,0];                  % red2 2-photon absorption coefficient (in cm/W)
inputs.mix_2d_lp_beta_blue  = [0,0,0];                  % blue 2-photon absorption coefficient (in cm/W)
inputs.mix_2d_lp_offset_wodir = [0,0,0];                % spatial offset in walkoff direction (in mm)
inputs.mix_2d_lp_rad_curv   = 1e7*ones(3,1);            % input beam radii of curvature (in mm in air) for [red1;red2;blue]; optionally a 3 by 2 array for the walkoff direction and perpendicular to it
inputs.mix_2d_lp_nz         = 120;                      % total number of z integration steps, divided among the segments in proportion to their lengths
inputs.mix_2d_lp_nxny       = [64,32];                  % number of grid points in the transverse (x,y) directions
inputs.mix_2d_lp_lx_ly      = [0.4,0.2];                % size of grid in walkoff direction, perpendicular to walkoff direction (in mm)
inputs.mix_2d_lp_dist_to_image = 0;                     % distance from the crystal exit face to image plane (in mm)
inputs.mix_2d_lp_nt         = 30;                       % number of time steps to include (only used for pulsed beams)
inputs.mix_2d_lp_save_movie = false;                    % set to true to save movie data of each wave's irradiance and fluence
inputs.mix_2d_lp_auto_analyze = false;                  % set to true to automatically calculate the beam quality factor M-squared of each wave

% parameters that differ from segment to segment
inputs.mix_2d_lp_segment_lengths = segment_lengths;                 % length of each segment (in mm)
inputs.mix_2d_lp_crystal_length = [sum(segment_lengths), length(segment_lengths)]; % [total crystal length (in mm), number of segments]
inputs.mix_2d_lp_deff       = segment_deff;             % deff of each segment (in pm/V)
inputs.mix_2d_lp_deltak     = segment_deltak;           % Delta k of each segment (in 1/mm)
inputs.mix_2d_lp_wo_angles  = segment_wo;               % walk off angles (in mrad); rows are red1, red2, blue; columns are segments

%% call 2d mix lp, run model, load output
fcn_handles = snlo_2d_mix_lp_func(inputs);  % call the SNLO 2D-MIX-LP function with the inputs; this returns a cell array of function handles to the callbacks
run_handle = fcn_handles{1};                % the 'Run' button callback is always the first element
accept_handle = fcn_handles{2};             % the 'Accept' button callback is always the second element
close_handle = fcn_handles{end};            % the 'Close figure' callback is always the last element
accept_handle();                            % call the 'Accept' button callback; if the segment inputs are inconsistent (e.g. the wrong number of deff values), a message appears in the input window instead of continuing
run_handle();                               % call the 'Run' button callback
output = load('mix_2d_lp_cw_data.mat');     % load the cw output file; power_vs_z holds the power of each wave (columns are red1, red2, blue) at each point in zvec

%% plot power of each wave vs z, with the crystal segments marked
zvec_mm = output.zvec*1e3;                  % z positions of the integration steps (in m) -> mm
segment_edges = [0, cumsum(segment_lengths)];

fh = figure;
ax = axes('Parent',fh);
hold(ax,'on');
plot(ax,zvec_mm,output.power_vs_z(:,1),'r-',...
    zvec_mm,output.power_vs_z(:,2),'b--',...
    zvec_mm,output.power_vs_z(:,3),'g-','LineWidth',1.5);
yl = ylim(ax);
for K = 1:length(segment_edges)
    plot(ax,segment_edges([K,K]),yl,'k:');   % boundary between segments
end
for K = 1:length(segment_lengths)
    text(ax,mean(segment_edges(K:K+1)),yl(2),sprintf('d_{eff}=%g\n\\Deltak=%g\nwo_{blue}=%g',...
        segment_deff(K),segment_deltak(K),segment_wo(3,K)),...
        'HorizontalAlignment','center','VerticalAlignment','top','FontSize',8);
end
ylim(ax,yl);
xlim(ax,segment_edges([1,end]));
xlabel(ax,'z [mm]');
ylabel(ax,'Power [W]');
legend(ax,'Red1','Red2','Blue','Location','east');
title(ax,'Power vs z through a crystal of 4 segments','FontWeight','normal');

fprintf('Power at crystal output: red1 %.4g W, red2 %.4g W, blue %.4g W\n',output.power_vs_z(end,:));
