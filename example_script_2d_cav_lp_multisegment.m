% This example demonstrates how to set up 2D-CAV-LP for a cavity whose nonlinear crystal is made of several
% segments, each with its own length, effective nonlinear coefficient (deff), phase mismatch (Delta k), and
% birefringent walk off angles. It follows the structure of example_script_2d_cav_lp.m: define every input
% parameter in a data structure, call snlo_2d_cav_lp_func with it, press the 'Accept' and 'Run' buttons
% programmatically, then load the output files and plot the results.
%
% How multiple crystal segments are specified:
%   cav_2d_lp_segment_lengths - length of each segment in mm (1 by N). The segment lengths must add up to
%                               cav_2d_lp_crystal_length (the total crystal length in mm).
%   cav_2d_lp_deff            - deff of each segment in pm/V (1 by N); a single value is used for every segment.
%   cav_2d_lp_deltak          - Delta k of each segment in 1/mm (1 by N); a single value is used for every segment.
%                               The Delta k phase accumulates continuously from one segment to the next.
%   cav_2d_lp_walkoff_angles  - walk off angles in mrad, a 3 by N array: rows are red1, red2, blue and columns are
%                               segments. The angles, including their signs, are used just as entered: there is no
%                               automatic alternation of the walk off direction. (A 3 element vector, one angle per
%                               wave, alternates the sign from segment to segment.) As for a crystal with a single
%                               segment, the walk off of each wave is taken relative to the red1 wave, which is assumed
%                               to overlap itself after one pass through the cavity.
% In a linear cavity (cav_2d_lp_cavity_type = 1) the backward-going waves pass through the segments in reverse
% order, with the walk off direction reversed. In a ring cavity there are only forward-going waves.
%
% In the input window these appear as lists in the boxes, e.g. Crystal length "6; 10; 8; 6", Deff "2 -2 2 -2",
% Delta k "0 1 -1 0.5", and walk off angles (one box for each wave) "20 -20 15 -15" for blue.

%% define the inputs
segment_lengths = [6, 10, 8, 6];    % length of each of the 4 crystal segments (in mm)
segment_deff    = [2, -2, 2, -2];   % deff of each segment (in pm/V)
segment_deltak  = [0, 1, -1, 0.5];  % Delta k = k_blue - k_red1 - k_red2 of each segment (in 1/mm)
segment_wo      = [  0,   0,   0,   0;     % red1 walk off angle in each segment (in mrad)
                     0,   0,   0,   0;     % red2 walk off angle in each segment (in mrad)
                    20, -20,  15, -15];    % blue walk off angle in each segment (in mrad)

clear inputs
inputs.cav_2d_lp_wavelengths = [800,800,400];   % wavelengths (in nm)
inputs.cav_2d_lp_ref_inds = [1.6,1.6,1.625];    % refractive indices
inputs.cav_2d_lp_left_refl_c = [0,0,0];         % left crystal face power reflectivity coefficient (0-1)
inputs.cav_2d_lp_right_refl_c = [0,0,0];        % right crystal face power reflectivity coefficient (0-1)
inputs.cav_2d_lp_crystal_loss = [0,0,0];        % linear crystal losses (in 1/mm)
inputs.cav_2d_lp_left_energy_pwr = [10,10,3000]; % left input power (in W) for cw beams: red1, red2 seeds and the blue pump
inputs.cav_2d_lp_right_energy_pwr = [0,0];      % red1 and red2 right input power (in W) for cw beams
inputs.cav_2d_lp_pulse_duration = [0,0,0;1,1,1].'; % input pulse durations of 0 for cw beams, with temporal super Gaussian coefficient (integer 1-10)
inputs.cav_2d_lp_pulse_delay = [0,0];           % temporal delays relative to blue input pulse for red1, red2 waves (in ns)
inputs.cav_2d_lp_beam_diameters  = [0.13787,0.13787,0.15];  % input beam diameters (in FWHM mm)
inputs.cav_2d_lp_spatial_supergaussian = [1,1,1];           % spatial input beam super gaussian coefficient (integer 1-10)
inputs.cav_2d_lp_beam_offset = [0,0,0];         % spatial input beam offset in the walkoff direction relative to blue beam center (in mm)
inputs.cav_2d_lp_beam_roc = [50,50,50];         % input beam radii of curvature (in mm in air) for [red1,red2,blue]
inputs.cav_2d_lp_left_refl_m = [0.95,0.9,0.1];  % left mirror power reflectivity coefficient (0-1)
inputs.cav_2d_lp_right_refl_m = [0.95,0.9,0.9]; % right mirror power reflectivity coefficient (0-1)
inputs.cav_2d_lp_phase_lc = [0,0,0];            % single pass phase for left mirror to left crystal face (in radians)
inputs.cav_2d_lp_phase_cr = [1.646,1.646,0];    % single pass phase for right crystal face to right mirror (in radians)
inputs.cav_2d_lp_phase_rl = [0,0,0];            % single pass phase for right mirror to left mirror if ring cavity (in radians)
inputs.cav_2d_lp_mirror_rocs = [50,50];         % left and right mirrors radii of curvature (in mm)
inputs.cav_2d_lp_leg_lengths = [17.5,17.5,30];  % cavity leg lengths (in mm): left mirror to left crystal face, right crystal face to right mirror, and right mirror to left mirror if ring cavity
inputs.cav_2d_lp_nz = 120;                      % total number of (z) integration steps through the nonlinear crystal, divided among the segments in proportion to their lengths
inputs.cav_2d_lp_nxny = [32,32];                % number of spatial grid points in the walkoff direction, and perpendicular to walkoff direction
inputs.cav_2d_lp_lxly = [0.75,0.75];            % size of spatial grid (in mm) in walkoff direction, and perpendicular to walkoff direction
inputs.cav_2d_lp_cavity_type = 1;               % 0 for ring cavity; 1 for linear cavity
inputs.cav_2d_lp_cavity_inversion = 0;          % 1 if ring inverts beam in walk off direction on each cavity pass, 0 otherwise
inputs.cav_2d_lp_nstarts = 2;                   % number of starts (inverse of time resolution); number of time points per cavity round trip time
inputs.max_model_time = 20e-9;                  % stop model execution after modeling up to this point in time (in s)

% parameters that differ from segment to segment
inputs.cav_2d_lp_segment_lengths = segment_lengths;         % length of each segment (in mm)
inputs.cav_2d_lp_crystal_length = sum(segment_lengths);     % total length of the nonlinear crystal (in mm)
inputs.cav_2d_lp_deff = segment_deff;           % deff of each segment (in pm/V)
inputs.cav_2d_lp_deltak = segment_deltak;       % Delta k of each segment (in 1/mm)
inputs.cav_2d_lp_walkoff_angles = segment_wo;   % walk off angles (in mrad); rows are red1, red2, blue; columns are segments

%% call 2d cav lp, run model, load output
fcn_handles = snlo_2d_cav_lp_func(inputs);  % call the SNLO 2D-CAV-LP function with the inputs; this returns a cell array of function handles to the callbacks
run_handle = fcn_handles{1};                % the 'Run' button callback is always the first element
accept_handle = fcn_handles{2};             % the 'Accept' button callback is always the second element
close_handle = fcn_handles{end};            % the 'Close figure' callback is always the last element
accept_handle();                            % call the 'Accept' button callback; if the segment inputs are inconsistent (e.g. the wrong number of deff values), a message appears in the input window instead of continuing
run_handle();                               % call the 'Run' button callback
power_right = importdata('PWR_R.DAT');      % powers transmitted through the right mirror vs time: columns are time (in s), red1, red2, blue powers (in W)
power_left = importdata('PWR_L.DAT');       % powers transmitted through the left mirror vs time
output = load('2d_cav_lp_outputl.mat');     % output file, with the power of each wave vs z through the crystal at each time (power_vs_t_and_z, forward-going; power_vs_t_and_z_b, backward-going)
if isstruct(power_right), power_right = power_right.data; end
if isstruct(power_left), power_left = power_left.data; end

%% plot the power of each wave vs z in the crystal at the last time modeled, with the crystal segments marked
zvec_mm = output.zvec*1e3;                  % z positions of the integration steps (in m) -> mm
last_time_index = find(any(any(output.power_vs_t_and_z~=0,1),3),1,'last'); % last time point that was modeled
power_forward = squeeze(output.power_vs_t_and_z(:,last_time_index,:));      % forward-going power vs z; columns are red1, red2, blue
power_backward = squeeze(output.power_vs_t_and_z_b(:,last_time_index,:));   % backward-going power vs z
segment_edges = [0, cumsum(segment_lengths)];

fh = figure;
ax = subplot(2,1,1,'Parent',fh);
hold(ax,'on');
plot(ax,zvec_mm,power_forward(:,1),'r-',...
    zvec_mm,power_forward(:,2),'b-',...
    zvec_mm,power_forward(:,3),'g-','LineWidth',1.5);
plot(ax,zvec_mm,power_backward(:,1),'r--',...
    zvec_mm,power_backward(:,2),'b--',...
    zvec_mm,power_backward(:,3),'g--','LineWidth',1.5);
yl = ylim(ax);
for K = 1:length(segment_edges)
    plot(ax,segment_edges([K,K]),yl,'k:');   % boundary between segments
end
for K = 1:length(segment_lengths)
    text(ax,mean(segment_edges(K:K+1)),yl(2),sprintf('d_{eff}=%g, \\Deltak=%g, wo_{blue}=%g',...
        segment_deff(K),segment_deltak(K),segment_wo(3,K)),...
        'HorizontalAlignment','center','VerticalAlignment','top','FontSize',7);
end
ylim(ax,yl);
xlim(ax,segment_edges([1,end]));
xlabel(ax,'z [mm]');
ylabel(ax,'Power [W]');
legend(ax,'Red1 forward','Red2 forward','Blue forward','Red1 backward','Red2 backward','Blue backward','Location','eastoutside');
title(ax,'Power vs z through a crystal of 4 segments','FontWeight','normal');

%% plot the power transmitted through the right mirror vs time
ax2 = subplot(2,1,2,'Parent',fh);
plot(ax2,power_right(:,1)*1e9,power_right(:,2),'r-',...
    power_right(:,1)*1e9,power_right(:,3),'b--',...
    power_right(:,1)*1e9,power_right(:,4),'g-','LineWidth',1.5);
xlabel(ax2,'Time [ns]');
ylabel(ax2,'Power [W]');
legend(ax2,'Red1','Red2','Blue','Location','eastoutside');
title(ax2,'Power transmitted through the right mirror','FontWeight','normal');

fprintf('Power through the right mirror at the last time modeled: red1 %.4g W, red2 %.4g W, blue %.4g W\n',power_right(end,2:4));
