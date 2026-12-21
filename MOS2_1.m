% CORNERSTONE PROJECT: MECHANICS OF SOLIDS II
% ELASTIC-PLASTIC U-BEAM ANALYSIS

clear; clc; close all;

% INPUT COLLECTION & VALIDATION

disp('---------------------------------------------------------');
disp('            ELASTIC-PLASTIC U-BEAM ANALYSIS              ');
disp('---------------------------------------------------------');

% 1.1 Beam Length Inputs
fprintf('Please enter Beam Lengths in METERS (m):\n');
L_AB = Input('Enter beam length L_AB (m): ');
L_BC = Input('Enter beam length L_BC (m): ');
L_CD = Input('Enter beam length L_CD (m): ');

if (L_AB + L_BC) < 1e-4
    error('Geometry Error: Supports A and C are too close. Increase L_AB or L_BC.');
end

% 1.2 Cross-section Inputs
disp(' ');
fprintf('Please enter Cross-Section Dimensions in MILLIMETERS (mm):\n');

b_mm = Input('Enter flange width, b (mm): ');
b = b_mm / 1000;

d_mm = Input('Enter total depth, d (mm): ');
d = d_mm / 1000;

while true
    c_mm = Input('Enter flange thickness, c (mm): ');
    c = c_mm / 1000;

    if c >= d
        fprintf(2, 'Warning: Flange thickness (%.1f mm) must be less than Total Depth (%.1f mm).\n', c_mm, d_mm);
    else
        break;
    end
end

while true
    a_mm = Input('Enter web thickness, a (mm): ');
    a = a_mm / 1000;
    
    if (2 * a) >= b
        fprintf(2, 'Warning: 2 * Web Thickness (%.1f mm) must be less than Width (%.1f mm).\n', 2*a_mm, b_mm);
    else
        break;
    end
end

% 1.3 Material & Load Inputs
disp(' ');
disp('--- Material & Load ---');
sigma_Y_MPa = Input('Enter Yield Stress, sigma_Y (MPa): ');
sigma_Y = sigma_Y_MPa * 1e6;

w_kN = Input('Enter Distributed Load Magnitude, w (kN/m): ');
w = w_kN * 1e3; % Convert kN/m to N/m

% CALCULATE GEOMETRIC PROPERTIES

% 2.1 Elastic Centroid (y_bar)
A1 = b * c; 
y1 = d - c/2;
A2 = 2 * a * (d - c);
y2 = (d - c) / 2;
A_total = A1 + A2;
y_bar = (A1*y1 + A2*y2) / A_total; 

% 2.2 Moment of Inertia (I) - Parallel Axis Theorem
I1 = (b * c^3) / 12 + A1 * (y1 - y_bar)^2;
I2 = 2 * ( (a * (d-c)^3) / 12 + (A2/2) * (y2 - y_bar)^2 );
I = I1 + I2; 

% 2.3 Plastic Neutral Axis (y_NA_plastic)
y_NA_plastic = (b*c + 2*a*(d-c)) / (4*a);

% 2.4 Moment Limits
y_max = max(y_bar, d - y_bar);
M_Y = (sigma_Y * I) / y_max;

% Plastic Moment (M_P)
d_tension = y_NA_plastic / 2;
M_P_tension = (2 * a * y_NA_plastic) * d_tension * sigma_Y;
h_web_compression = d - c - y_NA_plastic;
M_P_web_compression = (2 * a * h_web_compression) * (h_web_compression/2) * sigma_Y;
d_flange = (d - c/2) - y_NA_plastic;
M_P_flange = (b * c) * d_flange * sigma_Y;

M_P = M_P_tension + M_P_web_compression + M_P_flange;
k = M_P / M_Y;

% STATICS & CRITICAL LOCATION

L_Total = L_AB + L_BC + L_CD;

% 3.1 Reaction Forces
Reaction_C = (w * (L_BC + L_CD) * (L_AB + (L_BC + L_CD)/2)) / (L_AB + L_BC);
Reaction_A = w * (L_BC + L_CD) - Reaction_C;

% 3.2 True Critical Moment Search
% Candidate 1: Zero Shear Location in Span BC (Potential Sagging Peak)
x_shear_zero = L_AB + (Reaction_A / w);
M_span_peak = 0;
if x_shear_zero > L_AB && x_shear_zero < (L_AB + L_BC)
    M_span_peak = Reaction_A * x_shear_zero - (w/2)*(x_shear_zero - L_AB)^2;
end

% Candidate 2: Moment at Support C (Potential Hogging Peak)
M_support_C = Reaction_A * (L_AB + L_BC) - (w/2)*(L_BC)^2;

% Selection: Choose the candidate with the higher ABSOLUTE magnitude
[M_app_mag, idx] = max([abs(M_span_peak), abs(M_support_C)]);

if idx == 1
    x_critical = x_shear_zero;
    M_app = M_span_peak;
else
    x_critical = L_AB + L_BC;
    M_app = M_support_C;
end

% Check for Hogging (Negative Moment)
isHogging = false;
if M_app < 0
    isHogging = true;
    fprintf('NOTE: Critical moment is Negative (Hogging) at x=%.2fm.\n', x_critical);
    fprintf('      Analysis assumes symmetric cross-section behavior.\n');
end

M_target = abs(M_app); 

% =========================================================================
% --- STEP 4: ITERATIVE SOLVER (Bisection Method) ---
% Determines the depth of plasticity (h_b) given M_target.
% =========================================================================

Case = 0;
h_b = 0; h_t = 0; y_NA = 0; X_Y = 0;

if M_target <= M_Y
    % CASE 1: ELASTIC
    Case = 1;
    y_NA = y_bar;
    h_b = 0; h_t = 0; X_Y = 0;

elseif M_target >= M_P
    % CASE 5: FULLY PLASTIC
    Case = 5;
    y_NA = y_NA_plastic;
    h_b = y_NA_plastic;
    h_t = d - y_NA_plastic;
    X_Y = 100.0;

else
    % ITERATIVE SOLVER FOR CASES 2, 3, 4
    low = 0; high = y_NA_plastic;
    tolerance = 1e-6; 
    
    while (high - low) > tolerance
        h_b_guess = (low + high) / 2;
        
        % Step 4a: Assume Case 2 (Web Yielding) and find Neutral Axis
        numerator = a * h_b_guess^2 + b*c*(d - c/2) + a*(d - c)^2;
        y_NA_guess = numerator / A_total;
        h_t_guess = d + h_b_guess - 2*y_NA_guess;
        
        currentCase = 2;
        
        % Step 4b: Check if Top Flange yields (Transition to Case 3)
        if h_t_guess > 0
            % CASE 3 QUADRATIC SOLUTION
            Qa = -2*b;
            Qb = 2*b*(d + h_b_guess) - 2*a*(d - c) - b*c;
            Qc = (a - 0.5*b)*(d - c)^2 + a*h_b_guess^2 - 0.5*b*h_b_guess^2 - b*d*h_b_guess;
            
            delta = sqrt(Qb^2 - 4*Qa*Qc);
            y_NA_case3 = (-Qb - delta) / (2*Qa); 
            
            y_NA_guess = y_NA_case3;
            h_t_guess = d + h_b_guess - 2*y_NA_guess;
            currentCase = 3;
            
            % Step 4c: Check if Flange is FULLY yielded (Transition to Case 4)
            if h_t_guess > c
                y_NA_guess = (b*c + 2*a*(d - c)) / (4*a);
                h_t_guess = d + h_b_guess - 2*y_NA_guess;
                currentCase = 4;
            end
        end
        
        % Step 4d: Calculate Internal Moment Capacity for this guess
        M_calc = Moment(currentCase, y_NA_guess, h_b_guess, h_t_guess, a, b, c, d, sigma_Y);
        
        % Step 4e: Compare and Refine Range
        if M_calc < M_target
            low = h_b_guess; % Capacity too low, need more yielding
        else
            high = h_b_guess; % Capacity too high, need less yielding
        end
    end
    
    h_b = h_b_guess;
    y_NA = y_NA_guess;
    h_t = max(0, d + h_b - 2*y_NA);
    Case = currentCase;
    
    if h_t <= 1e-6
        Case = 2; h_t = 0;
    elseif h_t <= c
        Case = 3;
    else
        Case = 4;
    end
    
    % Calculate Percentage Yielding X_Y
    A_yield_bottom = 2 * a * h_b;
    A_yield_top = 0;
    
    if Case == 3
        A_yield_top = b * h_t;
    elseif Case == 4
        A_yield_top = (b * c) + (2 * a * (h_t - c));
    end
    
    X_Y = ((A_yield_bottom + A_yield_top) / A_total) * 100;
end

% STEP 5: CALCULATE YIELDED LENGTH (L_Y)

L_Y = 0;

if M_target > M_Y 
    % Condition: Yields if |M_B| > M_Y
    M_at_B = abs(Reaction_A * L_AB);
    L_yield_AB = 0;
    
    if M_at_B > M_Y
        % Yield starts where |Ra * x| = My  =>  x = My / |Ra|
        if abs(Reaction_A) > 1e-6
            x_yield_start = M_Y / abs(Reaction_A);
            L_yield_AB = max(0, L_AB - x_yield_start);
        end
    end
    
    % 2. CHECK SPAN CD (Quadratic: M = -w*z^2 / 2 from D)
    % Condition: Yields if |M_C| > M_Y
    % (Note: Moment at C from Right is same as from Left for continuity)
    M_at_C = abs(Reaction_A * (L_AB + L_BC) - (w/2)*(L_BC)^2); % Calculate M_C
    L_yield_CD = 0;
    
    if M_at_C > M_Y && w > 0
        % Yields where w*z^2/2 = My  =>  z = sqrt(2*My/w)
        z_safe = sqrt(2 * M_Y / w);
        L_yield_CD = max(0, L_CD - z_safe);
    elseif M_at_C > M_Y && w == 0
        % If load is point load or moment transfer (unlikely with this code input)
        L_yield_CD = L_CD; 
    end
    
    % 3. CHECK SPAN BC (General Quadratic)
    L_yield_BC = 0;
    
    QA = -w / 2;
    QB = Reaction_A + w * L_AB;
    QC_plus = -(w * L_AB^2)/2 - M_Y;  % Target +M_Y
    QC_minus = -(w * L_AB^2)/2 + M_Y; % Target -M_Y (i.e. - (-My))
    
    % Roots for Positive Yielding (+M_Y)
    delta_plus = QB^2 - 4*QA*QC_plus;
    roots_plus = [];
    if delta_plus >= 0
        roots_plus = [(-QB + sqrt(delta_plus))/(2*QA), (-QB - sqrt(delta_plus))/(2*QA)];
    end
    
    % Roots for Negative Yielding (-M_Y)
    delta_minus = QB^2 - 4*QA*QC_minus;
    roots_minus = [];
    if delta_minus >= 0
        roots_minus = [(-QB + sqrt(delta_minus))/(2*QA), (-QB - sqrt(delta_minus))/(2*QA)];
    end
    
    check_points = linspace(L_AB, L_AB + L_BC, 100);
    yielded_count = 0;
    
    for x = check_points
        % Calculate Moment at this specific point x
        Mx = Reaction_A * x - (w/2)*(x - L_AB)^2;
        if abs(Mx) > M_Y
            yielded_count = yielded_count + 1;
        end
    end
    
    L_yield_BC = (yielded_count / 100) * L_BC;
    L_Y = L_yield_AB + L_yield_BC + L_yield_CD;
end

% STEP 6: OUTPUT

disp(' ');
disp('=========================================================');
disp('                    RESULTS SUMMARY                      ');
disp('=========================================================');
fprintf('1. Shape Factor, k:                  %.4f\n', k);
disp('---------------------------------------------------------');
fprintf('2. Reaction Forces:\n');
fprintf('   Reaction A:                       %.2f kN\n', Reaction_A/1000);
fprintf('   Reaction C:                       %.2f kN\n', Reaction_C/1000);
disp('---------------------------------------------------------');
fprintf('3. Moment Values:\n');
fprintf('   Yield Onset Moment, M_Y:          %.2f kNm\n', M_Y/1000);
fprintf('   Plastic Moment, M_P:              %.2f kNm\n', M_P/1000);
fprintf('   Maximum Applied Moment, M_app:    %.2f kNm\n', M_app/1000);
disp('---------------------------------------------------------');
fprintf('4. Critical State Analysis:\n');
fprintf('   Bending Case:                     Case %d\n', Case);
fprintf('   Most Critical Location (x):       %.3f m (from A)\n', x_critical);
disp('---------------------------------------------------------');
fprintf('5. Detailed Properties at Critical Section:\n');
fprintf('   Current Neutral Axis (y_NA):      %.4f m (from bottom)\n', y_NA);
fprintf('   Plastic Zone Height (Bottom), hb: %.4f m\n', h_b);
fprintf('   Plastic Zone Height (Top), ht:    %.4f m\n', h_t);
disp('---------------------------------------------------------');
fprintf('6. Yielding Extent:\n');
fprintf('   Percentage of Yielding (X_Y):     %.2f %%\n', X_Y);
fprintf('   Yielded Length (L_Y):             %.4f m\n', L_Y);
disp('=========================================================');

% =========================================================================
% --- STEP 7: PLOTTING ---
% =========================================================================
figure('Color','w');

% Adaptive plotting points to ensure peaks are captured
x_key_points = [0, L_AB, L_AB+L_BC, L_Total]; 
x_dense = linspace(0, L_Total, 1000);
x_plot = unique(sort([x_key_points, x_dense])); 

M_plot = zeros(size(x_plot));
for i=1:length(x_plot)
    xp = x_plot(i);
    Mp = Reaction_A * xp;
    if xp > L_AB, Mp = Mp - (w/2)*(xp - L_AB)^2; end
    if xp > (L_AB + L_BC), Mp = Mp + Reaction_C * (xp - (L_AB + L_BC)); end
    M_plot(i) = Mp;
end

plot(x_plot, M_plot/1000, 'b-', 'LineWidth', 2); hold on;
yline(M_Y/1000, 'g--', 'M_Y (Yield)');
yline(-M_Y/1000, 'g--', '-M_Y (Yield)'); 
yline(M_P/1000, 'r--', 'M_P (Plastic)');
yline(-M_P/1000, 'r--', '-M_P (Plastic)');

plot(x_critical, M_app/1000, 'ro', 'MarkerFaceColor','r');
xlabel('Distance along beam (m)');
ylabel('Bending Moment (kNm)');
title('Bending Moment Diagram');
grid on; legend('Moment', 'Yield Limit', 'Yield Limit (-)', 'Plastic Limit', 'Plastic Limit (-)', 'Max Moment');

% LOCAL FUNCTIONS

function value = Input(prompt)
    while true
        value = input(prompt);
        if isempty(value) || ~isnumeric(value) || ~isscalar(value)
             fprintf(2, 'Error: Input must be a single number.\n');
        elseif value < 0
             fprintf(2, 'Error: Value must be positive.\n');
        else
            break; 
        end
    end
end

function M = Moment(Case, y_NA, h_b, h_t, a, b, c, d, sigma_Y)
    M = 0;
    % TENSION COMPONENTS
    M = M + (2*a*h_b*sigma_Y) * (y_NA - h_b/2);
    M = M + (2*a*(y_NA-h_b)*0.5*sigma_Y) * ((2/3)*(y_NA-h_b));
    
    % COMPRESSION COMPONENTS
    if Case == 2
        % Prevent Division by Zero for Case 5 limit
        denom = y_NA - h_b;
        if abs(denom) < 1e-9
             sigma_top = sigma_Y; 
        else
             sigma_top = sigma_Y * (d - y_NA)/denom;
        end
        
        sigma_at_flange_bottom = sigma_top * (d - c - y_NA) / (d - y_NA);
        h_web = d - c - y_NA;
        M = M + (2*a*h_web*0.5*sigma_at_flange_bottom) * (2/3 * h_web);
        M = M + (b*c*sigma_at_flange_bottom) * (h_web + c/2);
        M = M + (b*c*0.5*(sigma_top - sigma_at_flange_bottom)) * (h_web + (2/3)*c);
    elseif Case == 3
        M = M + (b*h_t*sigma_Y) * (d - h_t/2 - y_NA);
        
        denom = d - h_t - y_NA;
        if abs(denom) < 1e-9
            sigma_c = sigma_Y;
        else
            sigma_c = sigma_Y * (d - c - y_NA) / denom;
        end

        h_elastic_flange = c - h_t;
        base_y = d - c - y_NA;
        M = M + (b * h_elastic_flange * sigma_c) * (base_y + h_elastic_flange/2);
        M = M + (b * h_elastic_flange * 0.5 * (sigma_Y - sigma_c)) * (base_y + (2/3)*h_elastic_flange);
        h_elastic_web = d - c - y_NA;
        M = M + (2*a*h_elastic_web*0.5*sigma_c) * ((2/3)*h_elastic_web);
    elseif Case == 4
        M = M + (b*c*sigma_Y) * (d - c/2 - y_NA);
        h_plastic_web = h_t - c;
        if h_plastic_web > 0
             M = M + (2*a*h_plastic_web*sigma_Y) * (d - c - h_plastic_web/2 - y_NA);
        end
        h_elastic_web = (d - h_t) - y_NA;
        M = M + (2*a*h_elastic_web*0.5*sigma_Y) * ((2/3)*h_elastic_web);
    end
end