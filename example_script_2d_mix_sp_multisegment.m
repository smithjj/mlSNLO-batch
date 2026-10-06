% This example demonstrates how to set up 2D-MIX-SP for a crystal made of several segments, each with its own
% length, effective nonlinear coefficient (deff), phase mismatch (Delta k), and birefringent walk off angles.
% It follows the structure of example_script_2d_mix_sp_vary_deltak.m: define every input parameter in a data
% structure, call snlo_2d_mix_sp_func with it, press the 'Accept' and 'Run' buttons programmatically, then load
% the output file and plot the results.
%
% How multiple crystal segments are specified:
%   mix_2d_sp_segment_lengths - length of each segment in mm (1 by N). With this field present,
%                               mix_2d_sp_crystal_length must be [sum of the segment lengths, N].
%                               (Without it, mix_2d_sp_crystal_length = [total length, N] means N equal segments.)
%   mix_2d_sp_deff            - deff of each segment in pm/V (1 by N); a single value is used for every segment.
%   mix_2d_sp_deltak          - Delta k of each segment in 1/mm (1 by N); a single value is used for every segment.
%                               The Delta k phase accumulates continuously from one segment to the next.
%   mix_2d_sp_wo_angles       - walk off angles in mrad, a 3 by N array: rows are red1, red2, blue and columns are
%                               segments. The angles, including their signs, are used just as entered: there is no
%                               automatic alternation of the walk off direction. (A 3 by 1 array or 3 element vector,
%                               one angle per wave, keeps the old behavior of alternating sign from segment to segment.)
%
% In the input window these appear as lists in the boxes, e.g. Crystal size "0.4; 0.7; 0.5; 0.9", Deff "30 -30 30 -25",
% Delta k "0 4 -2 0.5", and walk off angles (one box for each wave) "56 -56 40 -40".

%% define the inputs
segment_lengths = [0.4, 0.5, 0.5, 0.4];     % length of each of the 4 crystal segments (in mm)
segment_deff    = [10, 12, 10, 12];         % deff of each segment (in pm/V)
segment_deltak  = [-0.3, -0.2, -0.3, -0.2]; % Delta k = k_blue - k_red1 - k_red2 of each segment (in 1/mm)
segment_wo      = [  0,   0,   0,   0;      % red1 walk off angle in each segment (in mrad)
                     0,   0,   0,   0;      % red2 walk off angle in each segment (in mrad)
                    56, -56,  56, -56];     % blue walk off angle in each segment (in mrad)

inputs.mix_2d_sp_wavelengths = [1550,1550,775];     % wavelengths (in nm)
inputs.mix_2d_sp_ref_inds = [2.142,2.142,2.184];    % refractive indices
inputs.mix_2d_sp_gvi = [2.1875,2.1875,2.2811];      % group velocity indices
inputs.mix_2d_sp_gdd = [1.04e2,1.04e2,3.99e2];      % group delay dispersion (in fs^2/mm)
inputs.mix_2d_sp_phase = [0,0,0];                   % phases at input (in rad)
inputs.mix_2d_sp_input_refl = [0,0,0];              % input face power reflectivity (0-1)
inputs.mix_2d_sp_output_refl = [0,0,0];             % output face power reflectivity (0-1)
inputs.mix_2d_sp_crystal_losses = [0,0,0];          % linear power absorption coefficient (in 1/mm)
inputs.mix_2d_sp_n2_red1 = [0,0,0];                 % red1 nonlinear refractive index (in sq cm/W)
inputs.mix_2d_sp_n2_red2 = [0,0,0];                 % red2 nonlinear refractive index (in sq cm/W)
inputs.mix_2d_sp_n2_blue = [0,0,0];                 % blue nonlinear refractive index (in sq cm/W)
inputs.mix_2d_sp_beta_red1 = [0,0,0];               % red1 two-photon absorption coefficient (in cm/W)
inputs.mix_2d_sp_beta_red2 = [0,0,0];               % red2 two-photon absorption coefficient (in cm/W)
inputs.mix_2d_sp_beta_blue = [0,0,0];               % blue two-photon absorption coefficient (in cm/W)
inputs.mix_2d_sp_pulseenergy = [5e-8,5e-8,0];       % input pulse energies (in J)
inputs.mix_2d_sp_pulse_durations = [0.1,0.1,0.1;1,1,1].'; % input pulse durations (in fwhm ps), with (super) gaussian coefficient
inputs.mix_2d_sp_pulse_delays = [0,0];              % pulse delay relative to the blue pulse (in ps)
inputs.mix_2d_sp_pulse_chirps = [0,0,0];            % linear chirp of input pulse (in THz/ps)
inputs.mix_2d_sp_beam_diameters = [0.05,0.05,0.05;0.05,0.05,0.05].'; % input beam diameter (in fwhm mm), in the walkoff direction, and perpendicular to it
inputs.mix_2d_sp_supergaussian_coeff = [1,1,1];     % spatial super gaussian coefficients
inputs.mix_2d_sp_offset_wodir = [0,0];              % spatial offset relative to blue beam center in walk off direction (in mm)
inputs.mix_2d_sp_rad_curv = [1e7,1e7,1e7;1e7,1e7,1e7].';  % input beam radii of curvature (in mm in air) for [red1,red2,blue] and [in the walkoff direction;perpendicular to the walkoff direction]
inputs.mix_2d_sp_nt = 48;                           % number of time points to consider
inputs.mix_2d_sp_nxny = [48,32];                    % number of spatial grid points in the walkoff direction, and perpendicular to walkoff direction
inputs.mix_2d_sp_lx_ly = [0.4,0.3];                 % size of spatial grid (in mm) in walkoff direction, and perpendicular to walkoff direction
inputs.mix_2d_sp_nz = 100;                          % total number of (z) integration steps through the crystal, divided among the segments in proportion to their lengths
inputs.mix_2d_sp_dist_to_image = 0;                 % distance from the crystal exit face to image plane (in mm)

% parameters that differ from segment to segment
inputs.mix_2d_sp_segment_lengths = segment_lengths;                 % length of each segment (in mm)
inputs.mix_2d_sp_crystal_length = [sum(segment_lengths), length(segment_lengths)]; % [total crystal length (in mm), number of segments]
inputs.mix_2d_sp_deff = segment_deff;               % deff of each segment (in pm/V)
inputs.mix_2d_sp_deltak = segment_deltak;           % Delta k of each segment (in 1/mm)
inputs.mix_2d_sp_wo_angles = segment_wo;            % walk off angles (in mrad); rows are red1, red2, blue; columns are segments

%% call 2d mix sp, run model, load output
fcn_handles = snlo_2d_mix_sp_func(inputs);  % call the SNLO 2D-MIX-SP function with the inputs; this returns a cell array of function handles to the callbacks
run_handle = fcn_handles{1};                % the 'Run' button callback is always the first element
accept_handle = fcn_handles{2};             % the 'Accept' button callback is always the second element
close_handle = fcn_handles{end};            % the 'Close figure' callback is always the last element
accept_handle();                            % call the 'Accept' button callback; if the segment inputs are inconsistent (e.g. the wrong number of deff values), a message appears in the input window instead of continuing
run_handle();                               % call the 'Run' button callback
output = load('mix_2d_sp_output.mat');      % load the output file; energy_vs_z holds the energy of each wave (columns are red1, red2, blue) at each point in zvec

%% plot energy of each wave vs z, with the crystal segments marked
zvec_mm = output.zvec*1e3;                  % z positions of the integration steps (in m) -> mm
segment_edges = [0, cumsum(segment_lengths)];

fh = figure;
ax = axes('Parent',fh);
hold(ax,'on');
plot(ax,zvec_mm,output.energy_vs_z(:,1)*1e9,'r-',...
    zvec_mm,output.energy_vs_z(:,2)*1e9,'b--',...
    zvec_mm,output.energy_vs_z(:,3)*1e9,'g-','LineWidth',1.5);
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
xlabel(ax,'z [mm]');
ylabel(ax,'Energy [nJ]');
legend(ax,'Red1','Red2','Blue','Location','east');
title(ax,'Energy vs z through a crystal of 4 segments','FontWeight','normal');

fprintf('Energy at crystal output: red1 %.4g nJ, red2 %.4g nJ, blue %.4g nJ\n',output.energy_vs_z(end,:)*1e9);
