% This script uses the plane-wave, short-pulse mixing model PW-mix-SP. We will
% model second harmonic generation, providing our own user-specified electric
% input field temporal profiles. These temporal profiles provide the amplitude
% and phase for each wave.

% example_custom_fields_pw_mix_sp.m In the PW-mix-SP model, for short-pulse
% plane wave modeling, we can provide our own, arbitrarily-defined temporal
% electric field profile (in amplitude and phase). To do so, include an input
% argument in the call to snlo_pw_mix_sp_func that contains the fieldname
% 'input_field', which in turn is a data struct that contains fieldnames
% 'field_red1_vs_t', 'field_red2_vs_t', 'field_blue_vs_t', and 'tvec'. The
% fields are provided in units of V/m and are complex-valued. 'tvec' is in
% seconds.

% Scaling the electric field profiles will be up to the end-user. Here's an
% example using lowest-order Gaussian profiles in time and space. Keeping
% in mind the relationships between the pulse duration, pulse energy, peak
% irradiance, peak power, and beam diameter:

nt = 512;

fundamental_energy          = 1E-6;     % Joules
fundamental_duration_fwhm   = 50e-15;   % pulse duration in seconds (full width, half-max)
fundamental_beam_diam_fwhm  = 0.250e-3; % beam diameters in meters  (full width, half-max)

fundamental_peak_irradiance = fundamental_energy / ( pi./(4*log(2)) * fundamental_duration_fwhm*fundamental_beam_diam_fwhm^2 );
fundamental_peak_fluence    = fundamental_energy * pi * fundamental_beam_diam_fwhm^2 ./ (4*log(2));
tvec = linspace(-6*fundamental_duration_fwhm, 6*fundamental_duration_fwhm, nt);
tstep = tvec(2) - tvec(1);
fundamental_pulse = pi./(4*log(2)) * fundamental_beam_diam_fwhm.^2 * fundamental_peak_irradiance * exp(-4*log(2)*tvec.^2./fundamental_duration_fwhm.^2); % power vs time, we'll split this between red1 and red2 waves to simulate type i mixing for shg

clear('inputs');
% The values from each element here will be placed in the appropriate edit boxes when pw-mix-sp is launched. 
inputs.pw_mix_sp_wavelengths    = [1064, 1064, 532];        % wavelengths (nm)
inputs.pw_mix_sp_ref_inds       = [1.6543, 1.6543, 1.6543]; % refractive index
inputs.pw_mix_sp_gvi            = [1.6738, 1.6738, 1.6994]; % group velocity index
inputs.pw_mix_sp_gdd            = [41.77, 41.77, 128.90];   % group delay dispersion (fs^2/mm)
inputs.pw_mix_sp_phases         = [0, 0, 0];                        % *: will be ignored by pw-mix-sp bc we are providing custom input fields
inputs.pw_mix_sp_n2_red1        = [0, 0, 0];                % Kerr coefficient (cm^2/W)
inputs.pw_mix_sp_n2_red2        = [0, 0, 0];                % Kerr coefficient (cm^2/W)
inputs.pw_mix_sp_n2_blue        = [0, 0, 0];                % Kerr coefficient (cm^2/W)
inputs.pw_mix_sp_beta_red1      = [0, 0, 0];                % two photon absorption (cm/W)
inputs.pw_mix_sp_beta_red2      = [0, 0, 0];                % two photon absorption (cm/W)
inputs.pw_mix_sp_beta_blue      = [0, 0, 0];                % two photon absorption (cm/W)
inputs.pw_mix_sp_input_refl     = [0, 0, 0];                % power reflectivity
inputs.pw_mix_sp_output_refl    = [0, 0, 0];                % power reflectivity
inputs.pw_mix_sp_crystal_losses = [0, 0, 0];                % per millimeter
inputs.pw_mix_sp_pulseenergy    = [1e-8, 1e-8, 0];                  % *: ignored
inputs.pw_mix_sp_beam_diameters = [0.5, 0.5, 0.5];                  % *: ignored
inputs.pw_mix_sp_pulse_durations= [0.05, 1; 0.05, 1; 0.05, 1];      % *: ignored
inputs.pw_mix_sp_pulse_chirp    = zeros(3,3);                       % *: ignored
inputs.pw_mix_sp_pulse_delay    = zeros(2,1);                       % *: ignored
inputs.pw_mix_sp_crystal_length = 15;                       % millimeters
inputs.pw_mix_sp_deff           = 2.012;                    % pm/V
inputs.pw_mix_sp_deltak         = 0;                        % rad/mm
inputs.pw_mix_sp_nz             = 50;                       % # z points in integration (1 larger than # z steps)
inputs.pw_mix_sp_nt             = 512;                      % *: ignored

inputs.input_fields.tvec = tvec;
inputs.input_fields.field_red1_vs_t = sqrt(fundamental_pulse)/2; 
inputs.input_fields.field_red2_vs_t = sqrt(fundamental_pulse)/2;
inputs.input_fields.field_blue_vs_t = zeros(size(fundamental_pulse));

f = snlo_pw_mix_sp_func(inputs);    % pass the inputs to pw-mix-sp, get back a cell array of internal handle functions
runfunc = f{1};                     % the 'Run' button callback is the first element
runfunc(); % call the run button callback function

output = load('pw_mix_sp_s.mat'); % load file of results
output_on_axis_fluence = output.out_fluence;