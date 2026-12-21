% =========================================================================
% CORNERSTONE PROJECT: MECHANICS OF SOLIDS II
% ELASTIC-PLASTIC U-BEAM ANALYSIS
% =========================================================================

clear; clc; close all;

% =========================================================================
% SECTION 1: USER INPUTS
% =========================================================================
disp('---------------------------------------------------------');
disp('            ELASTIC-PLASTIC U-BEAM ANALYSIS              ');
disp('---------------------------------------------------------');

% 1.1 Geometry Inputs
L_AB = Input('Enter beam length L_AB (m): ');
L_BC = Input('Enter beam length L_BC (m): ');
L_CD = Input('Enter beam length L_CD (m): ');

disp('--- Cross-section Dimensions ---');
b = Input('Enter flange width, b (m): ');
d = Input('Enter total depth, d (m): ');

while true
    c = Input('Enter flange thickness, c (m): ');
    if c >= d
        fprintf(2, 'Warning: Flange thickness (%.3f) must be less than Total Depth (%.3f).\n', c, d);
    else
        break;
    end
end

while true
    a = Input('Enter web thickness, a (m): ');
    if (2 * a) >= b
        fprintf(2, 'Warning: 2 * Web Thickness (%.3f) must be less than Width (%.3f).\n', 2*a, b);
    else
        break;
    end
end

% 1.2 Material & Load Inputs
disp('--- Material & Load ---');
sigma_Y_MPa = Input('Enter Yield Stress, sigma_Y (MPa): ');
sigma_Y = sigma_Y_MPa * 1e6; 

w_kN = Input('Enter Distributed Load Magnitude, w (kN/m): ');
w = w_kN * 1e3; 

% =========================================================================
% SECTION 2: GEOMETRIC PROPERTIES & LIMITS
% =========================================================================

% 2.1 Elastic Centroid (y_bar)
A1 = b * c; 
y1 = d - c/2;
A2 = 2 * a * (d - c);
y2 = (d - c) / 2;
A_total = A1 + A2;
y_bar = (A1*y1 + A2*y2) / A_total; 

% 2.2 Moment of Inertia (I)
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

% =========================================================================
% SECTION 3: STATICS & CRITICAL MOMENT
% =========================================================================

L_Total = L_AB + L_BC + L_CD;

% 3.1 Reaction Forces
Reaction_C = (w * (L_BC + L_CD) * (L_AB + (L_BC + L_CD)/2)) / (L_AB + L_BC);
Reaction_A = w * (L_BC + L_CD) - Reaction_C;

% 3.2 Max Moment Location
x_critical = L_AB + (Reaction_A / w);
M_app = Reaction_A * x_critical - (w/2) * (x_critical - L_AB)^2;

% =========================================================================
% SECTION 4: FORWARD SOLVER (h_b -> M)
% =========================================================================

Case = 0;
h_b = 0; h_t = 0; y_NA = 0; X_Y = 0;

if M_app <= M_Y
    % --- CASE 1: ELASTIC ---
    Case = 1;
    y_NA = y_bar;
    h_b = 0; h_t = 0; X_Y = 0;

elseif M_app >= M_P
    % --- CASE 5: FULLY PLASTIC ---
    Case = 5;
    y_NA = y_NA_plastic;
    h_b = y_NA_plastic;
    h_t = d - y_NA_plastic;
    X_Y = 100.0;

else
    low = 0; high = y_NA_plastic;
    tolerance = 1e-6; 
    
    while (high - low) > tolerance
        h_b_guess = (low + high) / 2;
        
        % --- STEP 1: ASSUME CASE 2 ---
        numerator = a * h_b_guess^2 + b*c*(d - c/2) + a*(d - c)^2;
        y_NA_guess = numerator / A_total;
        h_t_guess = d + h_b_guess - 2*y_NA_guess;
        
        currentCase = 2;
        
        % --- STEP 2: CHECK LIMITS (Case 2 -> 3) ---
        if h_t_guess > 0
            % Top yields. Must use Case 3 Equations.
            
            % --- CASE 3 QUADRATIC SOLUTION ---
            Qa = -2*b;
            Qb = 2*b*(d + h_b_guess) - 2*a*(d - c) - b*c;
            Qc = (a - 0.5*b)*(d - c)^2 + a*h_b_guess^2 - 0.5*b*h_b_guess^2 - b*d*h_b_guess;
            
            % Quadratic Formula
            delta = sqrt(Qb^2 - 4*Qa*Qc);
            y_NA_case3 = (-Qb - delta) / (2*Qa); % Use negative root for correct physical y_NA
            
            y_NA_guess = y_NA_case3;
            h_t_guess = d + h_b_guess - 2*y_NA_guess;
            currentCase = 3;
            
            % --- STEP 3: CHECK LIMITS (Case 3 -> 4) ---
            if h_t_guess > c
                % Flange fully yields. Must use Case 4 Equations.
                y_NA_guess = (b*c + 2*a*(d - c)) / (4*a);
                h_t_guess = d + h_b_guess - 2*y_NA_guess;
                currentCase = 4;
            end
        end
        
        % --- STEP 4: CALCULATE MOMENT ---
        M = Moment(currentCase, y_NA_guess, h_b_guess, h_t_guess, a, b, c, d, sigma_Y);
        
        if M < M_app
            low = h_b_guess;
        else
            high = h_b_guess;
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

% =========================================================================
% SECTION 5: YIELDED LENGTH (L_Y)
% =========================================================================
L_Y = 0;
if M_app > M_Y
    % Solving M(x) = M_Y using Quadratic Formula
    QA = -w / 2;
    QB = Reaction_A + w * L_AB;
    QC = -(w * L_AB^2)/2 - Reaction_A * L_AB - M_Y;
    delta = sqrt(QB^2 - 4*QA*QC);
    x1 = (-QB + delta) / (2*QA);
    x2 = (-QB - delta) / (2*QA);
    L_Y = abs(x2 - x1);
end

% =========================================================================
% SECTION 6: RESULTS OUTPUT
% =========================================================================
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
% SECTION 7: PLOTTING
% =========================================================================
figure('Color','w');
x_plot = linspace(0, L_Total, 500);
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
yline(M_P/1000, 'r--', 'M_P (Plastic)');
plot(x_critical, M_app/1000, 'ro', 'MarkerFaceColor','r');
xlabel('Distance along beam (m)');
ylabel('Bending Moment (kNm)');
title('Bending Moment Diagram');
grid on; legend('Moment', 'Yield Limit', 'Plastic Limit', 'Max Moment');

% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function value = Input(prompt)
    while true
        value = input(prompt);
        if isempty(value) || ~isnumeric(value) || ~isscalar(value)
             fprintf(2, 'Error: Input must be a single number.\n');
        elseif value <= 0
             fprintf(2, 'Error: Value must be strictly positive (> 0).\n');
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
        sigma_top = sigma_Y * (d - y_NA)/(y_NA - h_b);
        sigma_at_flange_bottom = sigma_top * (d - c - y_NA) / (d - y_NA);
        h_web = d - c - y_NA;
        M = M + (2*a*h_web*0.5*sigma_at_flange_bottom) * (2/3 * h_web);
        M = M + (b*c*sigma_at_flange_bottom) * (h_web + c/2);
        M = M + (b*c*0.5*(sigma_top - sigma_at_flange_bottom)) * (h_web + (2/3)*c);
    elseif Case == 3
        M = M + (b*h_t*sigma_Y) * (d - h_t/2 - y_NA);
        sigma_c = sigma_Y * (d - c - y_NA) / (d - h_t - y_NA);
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