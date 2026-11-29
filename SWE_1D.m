% ==================================================================================================================================================
% MAIN scripts of the exercise for one-dimensional shallow water model (ONEDSW)
% ==================================================================================================================================================
% GIVEN parameter settings:
params.idim = 99;
params.del_x = 10000; % m
params.del_t = 100; % s
params.U_mean = 10; % m s^-1, mean flow, only used in dH/dy = -f*U_mean/g
params.g = 9.81; % m s^-2
params.f = 0; % s^-1, Coriolis parameter is set to 0 in this case

% and the initial fields:
% h(x) = H + h_0*exp(-(x-x_0)^2/(2*sigma_x^2)), u(x) = v(x) = 0
H = 100; % m
h_0 = 0.1; % m
sigma_x = 50*1000; % 50 km

%% exercise 1. initial state of horizontal speed (u, v) and height
% initialize the grids on x-axis,
% for convenience, grid is centered at x_0 = 0
half_len = ((params.idim - 1) / 2) * params.del_x; % scalar
x_grid = linspace(-half_len, half_len, params.idim); % vector
h_init = H + h_0 * exp(-x_grid.^2 / (2 * sigma_x^2)); % vector operation
u_init = zeros(1, params.idim);
v_init = zeros(1, params.idim);

figure
plot_uvh(x_grid, u_init, v_init, h_init, 0); 

save_figure('sw_ex1')

%% exercise 2. run the model for 10000 time steps applying periodic b.c. and return a plot of the final state of (u, v, h).
params.ts = 10000; % total number of time steps
[u_tx, v_tx, h_tx] = shallow_water_model(u_init, v_init, h_init, params, 'periodic'); 

figure
plot_uvh(x_grid, u_tx(end,:), v_tx(end,:), h_tx(end,:), params.ts);

save_figure('sw_ex2')

%% exercise 3. final state distribution of the right-hand terms of the h-equation
% ∂h/∂t = -u ∂h/∂x - v ∂H/∂y - h ∂u/∂x
% all terms are evaluated at the final state (last row of u_tx, v_tx, h_tx)
[~, ~, h_tend] = shallow_water_tendency(u_tx(end,:), v_tx(end,:), h_tx(end,:), params);
u_grad_x = central_difference_x(u_tx(end,:), params.del_x);
h_grad_x = central_difference_x(h_tx(end,:), params.del_x);
dHdy = -params.f / params.g * params.U_mean;

term_u_dhdx = -u_tx(end,2:end-1) .* h_grad_x; % -u ∂h/∂x，momentum
term_v_dHdy = -v_tx(end,2:end-1) * dHdy; % -v ∂H/∂y
term_h_dudx = -h_tx(end,2:end-1) .* u_grad_x; % -h ∂u/∂x

figure
subplot(2,2,1); plot_term(x_grid(2:end-1), h_tend, "$\frac{\partial{h}}{\partial{t}}$"); % function plot_term is defined at the end
subplot(2,2,2); plot_term(x_grid(2:end-1), term_u_dhdx, "$-u\frac{\partial{h}}{\partial{x}}$");
subplot(2,2,3); plot_term(x_grid(2:end-1), term_v_dHdy, "$-v\frac{\partial{H}}{\partial{y}}$");
subplot(2,2,4); plot_term(x_grid(2:end-1), term_h_dudx, "$-h\frac{\partial{u}}{\partial{x}}$");

save_figure('sw_ex3')

%% exercise 4. animate the time evolution of (u, v, h)
frame_step = 10; % one frame at every 10 time steps
frame_rows = 1:frame_step:params.ts; % rows of u_tx, v_tx, h_tx used as frames
frames(numel(frame_rows)) = struct('cdata',[],'colormap',[]);

figure('Visible','off')
handles = plot_uvh(x_grid, u_tx(1,:), v_tx(1,:), h_tx(1,:), 0); % use the same axis and others
for k = 1:numel(frame_rows) % update values in figure
    row = frame_rows(k);
    handles(1).YData = h_tx(row,:);
    handles(2).YData = u_tx(row,:);
    handles(3).YData = v_tx(row,:);
    handles(4).String = sprintf('t = %05d Δt', row-1);
    frames(k) = getframe(gcf);
end

figure
movie(frames, 1, 100); % play once at 100 frames per second

video = VideoWriter('ONEDSW.mp4', 'MPEG-4'); % create a video
open(video);
writeVideo(video, frames);
close(video);

%% exercise 5. is the total volume (mass) of the fluid conserved?
volume_t = params.del_x * trapz(h_tx, 2); % volume at all time steps
volume_init = volume_t(1)
volume_final = volume_t(end)

figure
plot(0:params.ts, volume_t);
title("volume of the fluid");
xlabel("time step");
ylabel("volume (m^2)");
xlim([0 params.ts]);

save_figure('sw_ex5')

%% exercise 6. Hovmöller diagram of height
% first 1000 time steps
figure
plot_hovmoller(x_grid, (0:1000)*params.del_t, h_tx(1:1001,:));
save_figure('sw_ex6')

%% exercise 7. propagation speed of the wave packets and Courant number
% The height maximum is at center at initial time. Average group speed can be obtained by dividing distance between center and boundary by the the time when the wave crest first reaches the boundary from the center.
% from the first 1000 time step Hovmöller diagram, We can have preliminarily conclusion that wave crest firstly reaches left boundary within 20000s, i.e. 200Δt
[~, row_idx] = max(h_tx(1:200+1, 1)); % row index of the crest at the left boundary
wave_speed = (0 - x_grid(1)) / ((row_idx - 1) * params.del_t)

Cu = wave_speed * params.del_t / params.del_x % Courant number

%% exercise 8. the length of time step for which ONEDSW seems to become unstable
params_test = params;
del_t_test = params.del_t;
while true
    params_test.del_t = del_t_test;
    [u_test, v_test, h_test] = shallow_water_model(u_init, v_init, h_init, params_test, 'periodic');
    if any(isnan(u_test),'all') || any(isnan(v_test),'all') || any(isnan(h_test),'all')
        break
    end
    del_t_test = del_t_test + 10; % increment of the time step is set to 10 s
end
del_t_test % first time step that gives NaN
% output 320

% the model is already unstable shortly before NaN appears, look at del_t = 319 s
params_test.del_t = 319;
[u_test, v_test, h_test] = shallow_water_model(u_init, v_init, h_init, params_test, 'periodic');

figure
plot_uvh(x_grid, u_test(end,:), v_test(end,:), h_test(end,:), params_test.ts);
save_figure('sw_ex8')

% Cu is set to 1 when the model crashes, so wave speed = Cu * del_x / del_t
wave_speed_cu1 = 1 * params.del_x / params_test.del_t

%% =================================================================================================================================================
% FUNCTIONS: 
% ∂u/∂t + u ∂u/∂x - f v + g ∂h/∂x = 0
% ∂v/∂t + u ∂v/∂x + f u + g ∂H/∂y = 0
% ∂h/∂t + u ∂h/∂x + v ∂H/∂y + h ∂u/∂x = 0
% ∂H/∂y = -f/g U_const
% ==================================================================================================================================================
% gradient on x-axis at interior points, central difference
function var_grad_x = central_difference_x(var_t, del_x) 
    % var_grad_x : gradient of variable a on x-axis, size 1 x (idim-2)
    % var_t : variable a at t time step, size 1 x idim
    % del_x : grid spacing on x-axis

    % ∂a/∂x ≈ (a(x + Δx) - a(x - Δx)) / (2 * Δx), vector operation
    var_grad_x = (var_t(3:end) - var_t(1:end-2)) / (2 * del_x);
end

% [u,v,h] tendency at time t
function [u_tend, v_tend, h_tend] = shallow_water_tendency(u_t, v_t, h_t, params)
    % u_tend, v_tend, h_tend : tendencies at interior points, size 1 x (idim-2)
    % u_t, v_t, h_t : u, v, h distribution at t time step
    % params : parameters, struct
    % params.del_x : grid spacing
    % params.g : gravitational acceleration
    % params.f : coriolis parameter
    % params.U_mean : mean flow, used in dH/dy

    u_grad_x = central_difference_x(u_t, params.del_x);
    v_grad_x = central_difference_x(v_t, params.del_x);
    h_grad_x = central_difference_x(h_t, params.del_x);

    dHdy = -params.f / params.g * params.U_mean;
    u_tend = -u_t(2:end-1) .* u_grad_x + params.f * v_t(2:end-1) - params.g * h_grad_x;
    v_tend = -u_t(2:end-1) .* v_grad_x - params.f * u_t(2:end-1) - params.g * dHdy;
    h_tend = -u_t(2:end-1) .* h_grad_x - v_t(2:end-1) .* dHdy - h_t(2:end-1) .* u_grad_x;
end

% time extrapolation
% time extrapolation
function var_next = time_extrapolation(var_t, var_prev, var_tend, del_t, method)
    % var_next : variable distribution at t+1 time step
    % var_t : variable distribution at t time step
    % var_prev : variable distribution at t-1 time step
    % var_tend : variable tendency at time t
    % del_t : time step
    % method : time extrapolation methods, string, 'forward_euler'||'leap_frog'

    switch lower(method)
        % convert 'text' to lower case

        case 'forward_euler'
            % forward Euler: var(t+1) = var(t) + del_t * var_tend
            var_next = var_t(2:end-1) + del_t * var_tend;

        case 'leap_frog'
            % leap-frog: var(t+1) = var(t-1) + 2 * del_t * var_tend
            var_next = var_prev(2:end-1) + 2 * del_t * var_tend;
    end
end

% boundary conditions
function var_t = apply_boundary_condition(var_init, var_t, bc_type)
    % var_t : variable distribution at t time step, boundary values are updated in this function
    % var_init : variable distribution at initial time step
    % bc_type : boundary condition types, string, 'constant'||'periodic'
    % constant b.c. : the variable values at the boundary are fixed
    % periodic b.c. : the boundary values are updated using the penultimate points

    switch lower(bc_type)
        % convert 'text' to lower case

        case 'constant'
            % constant b.c.
            var_t(1)   = var_init(1);
            var_t(end) = var_init(end);

        case 'periodic'
            % periodic b.c.
            % var(1) = var(end-1)
            % var(end) = var(2)
            var_t(1)   = var_t(end-1);
            var_t(end) = var_t(2);
    end
end

% one-dimensional shallow water model
function [u_tx, v_tx, h_tx] = shallow_water_model(u_init, v_init, h_init, params, bc_type)
    % u_tx, v_tx, h_tx : u, v, h (time step, x-axis), array, size (ts+1) x idim
    % u_init, v_init, h_init : distributions at initial time step
    % params : parameters, struct
    % params.idim : number of grid points
    % params.del_x : grid spacing
    % params.del_t : time step
    % params.g : gravitational acceleration
    % params.f : coriolis parameter
    % params.U_mean : mean flow, used in dH/dy
    % params.ts : total number of time steps
    % bc_type : boundary condition types, string, 'constant'||'periodic'

    % 1. preallocate
    u_tx = zeros(params.ts + 1, params.idim); % 1-based index in MATLAB
    v_tx = zeros(params.ts + 1, params.idim);
    h_tx = zeros(params.ts + 1, params.idim);
    u_tx(1, :) = u_init;
    v_tx(1, :) = v_init;
    h_tx(1, :) = h_init;

    % 2. first step (t = 0 -> 1): forward Euler
    % time extrapolation
    [u_tend, v_tend, h_tend] = shallow_water_tendency(u_tx(1, :), v_tx(1, :), h_tx(1, :), params);

    u_tx(2, 2:end-1) = time_extrapolation(u_tx(1, :), [], u_tend, params.del_t, 'forward_euler');
    v_tx(2, 2:end-1) = time_extrapolation(v_tx(1, :), [], v_tend, params.del_t, 'forward_euler');
    h_tx(2, 2:end-1) = time_extrapolation(h_tx(1, :), [], h_tend, params.del_t, 'forward_euler');

    % update boundary
    u_tx(2, :) = apply_boundary_condition(u_init, u_tx(2, :), bc_type);
    v_tx(2, :) = apply_boundary_condition(v_init, v_tx(2, :), bc_type);
    h_tx(2, :) = apply_boundary_condition(h_init, h_tx(2, :), bc_type);


    % 3. steps 2 and later: leap-frog
    for t = 2:params.ts
        % time extrapolation
        [u_tend, v_tend, h_tend] = shallow_water_tendency(u_tx(t, :), v_tx(t, :), h_tx(t, :), params);

        u_tx(t+1, 2:end-1) = time_extrapolation([], u_tx(t-1, :), u_tend, params.del_t, 'leap_frog');
        v_tx(t+1, 2:end-1) = time_extrapolation([], v_tx(t-1, :), v_tend, params.del_t, 'leap_frog');
        h_tx(t+1, 2:end-1) = time_extrapolation([], h_tx(t-1, :), h_tend, params.del_t, 'leap_frog');

        % update boundary
        u_tx(t+1, :) = apply_boundary_condition(u_init, u_tx(t+1, :), bc_type);
        v_tx(t+1, :) = apply_boundary_condition(v_init, v_tx(t+1, :), bc_type);
        h_tx(t+1, :) = apply_boundary_condition(h_init, h_tx(t+1, :), bc_type);
    end
end

% plot h (left axis) and u, v (right axis) at one time step
function handles = plot_uvh(x_grid, u_x, v_x, h_x, time_step)
    % handles : [h line; u line; v line; time text], used to update the figure in animation
    % u_x, v_x, h_x : u, v, h distribution at one time step
    % time_step : time step number shown in the figure

    yyaxis left
    h_line = plot(x_grid, h_x);
    ylim([99.8 100.2]);
    title("height and wind distribution");
    xlabel("x (m)");
    ylabel("h (m)");
    time_text = text(-4.5*10^5, 100.15, sprintf('t = %05d Δt', time_step));

    hold on

    yyaxis right
    uv_lines = plot(x_grid, u_x, x_grid, v_x);
    ylim([-0.02 0.02]);
    ylabel("horizontal wind speed (m/s)");
    legend("h", "u", "v");

    handles = [h_line; uv_lines; time_text];
end

% plot one term of the h-equation at interior points
function plot_term(x_interior, term, latex_label)
    % latex_label : latex string of the term, used as title and y-axis label

    plot(x_interior, term, 'LineWidth', 2);
    title(latex_label, 'Interpreter', 'latex');
    xlabel("$x$ (m)", 'Interpreter', 'latex');
    ylabel(latex_label + " (m s$^{-1}$)", 'Interpreter', 'latex');
    set(gca, 'FontSize', 15, 'LineWidth', 1.5);
    grid on
    grid minor
end

% Hovmöller diagram of height
function plot_hovmoller(x_grid, time_s, h_tx)
    % time_s : time in seconds of each row of h_tx

    [x_mesh, t_mesh] = meshgrid(x_grid, time_s); % x for x-axis, time for y-axis
    contourf(x_mesh, t_mesh, h_tx, 'LineColor', 'none');
    title("Hovmöller diagram of height");
    xlabel("distance-x (m)");
    ylabel("time-t (s)");
    c = colorbar;
    c.Label.String = 'height (m)';
end

% Save current figure 
function save_figure(file_name)
    fig = gcf; % get current figure
    set(fig, 'Units', 'inches', 'Position', [1, 1, 10, 5]);
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0, 0, 10, 5]);
    
    print(fig, file_name, '-dpng', '-r192'); % ., ., format, resolution
end
