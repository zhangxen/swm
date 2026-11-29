% ==================================================================================================================================================
% MAIN scripts of the exercise for two-dimensional shallow water model (TWODSW)
% ==================================================================================================================================================
% GIVEN parameter settings:
params.idim = 99; % number of grid points on x-axis and on y-axis (square grid)
params.del_x = 10000; % m
params.del_y = 10000; % m
params.del_t = 50; % s
params.g = 9.81; % m s^-2
params.f = 0; % s^-1, Coriolis parameter is set to 0 in this case

% and the initial fields:
% h(x,y) = H + h_0*exp(-((x-x_0)^2/(2*sigma_x^2) + (y-y_0)^2/(2*sigma_y^2))), u = v = 0
H = 100; % m
h_0 = 0.1; % m
sigma_x = 50*1000; % 50 km
sigma_y = 50*1000; % 50 km

% color range and z range used in all plots of the same variable
uv_color_range = [-4e-3 4e-3]; % m s^-1
uv_z_range = [-5e-3 5e-3];
h_color_range = [99.97 100.03]; % m
h_z_range = [99.95 100.1];

%% exercise 4.1 a) plot initial state, and run the model for 250 time steps, plot final state of (u, v, h)
% initialize the grids, for convenience, grid is centered at x_0 = y_0 = 0
half_len_x = ((params.idim - 1) / 2) * params.del_x; % scalar
half_len_y = ((params.idim - 1) / 2) * params.del_y; % scalar
x_grid = linspace(-half_len_x, half_len_x, params.idim); % vector, west -> east
y_grid = linspace(-half_len_y, half_len_y, params.idim); % vector, south -> north
[x_mesh, y_mesh] = meshgrid(x_grid, y_grid); % 2D arrays, x varies along columns, y varies along rows

h_init = H + h_0 * exp(-(x_mesh.^2 / (2 * sigma_x^2) + y_mesh.^2 / (2 * sigma_y^2))); % array operation
u_init = zeros(params.idim, params.idim);
v_init = zeros(params.idim, params.idim);

% initial state
figure
plot_field(x_mesh, y_mesh, h_init, "h", "m", h_color_range, h_z_range, 0); % function plot_field is defined at the end
save_figure('sw2d_ex1')

% run the model, periodic b.c.
params.ts = 250; % total number of time steps
[u_yxt, v_yxt, h_yxt] = shallow_water_model(u_init, v_init, h_init, params, 'periodic'); % function shallow_water_model is defined at the end
% u_yxt, v_yxt, h_yxt : (y-axis, x-axis, time step), size idim x idim x (ts+1)

% final state
figure
plot_field(x_mesh, y_mesh, u_yxt(:,:,end), "u", "m/s", uv_color_range, uv_z_range, params.ts);
save_figure('sw2d_ex2-u')

figure
plot_field(x_mesh, y_mesh, v_yxt(:,:,end), "v", "m/s", uv_color_range, uv_z_range, params.ts);
save_figure('sw2d_ex2-v')

figure
plot_field(x_mesh, y_mesh, h_yxt(:,:,end), "h", "m", h_color_range, h_z_range, params.ts);
save_figure('sw2d_ex2-h')

%% exercise 4.1 b) height field animation of 250 time steps
frames(params.ts + 1) = struct('cdata',[],'colormap',[]);

figure('Visible','on')
surface_handle = plot_field(x_mesh, y_mesh, h_yxt(:,:,1), "h", "m", h_color_range, h_z_range, 0); % use the same axis and others
ax = surface_handle.Parent;
for t = 1:params.ts + 1 % update values in figure
    surface_handle.ZData = h_yxt(:,:,t);
    ax.Subtitle.String = sprintf('t = %03d Δt', t-1);
    frames(t) = getframe(gcf);
end

figure
movie(frames, 1, 10); % play once at 10 frames per second

video = VideoWriter('TWODSW.mp4', 'MPEG-4'); % create a video
open(video);
writeVideo(video, frames);
close(video);

%% exercise 4.1 c) estimate wave propagation speed in the animation
% At the end of the animation, the wave crest is about to reach the edges. 
% Like what we did in estimating group speed in ONEDSW with the Hovmöller diagram, 
% the speed in TWODSW can also be calculated with distance divided by time. 
% Distance is the length from the center to the edge (490000 m) and time is 
% the duration the wave crest first reaches the edge, which is about 
% 250 Δt (250*50 = 12500 s), so speed is 490000/12500 = 39.2 m/s.

%% exercise 4.2 a) final state distribution of the right-hand terms of the h-equation
% ∂h/∂t = -u ∂h/∂x - v ∂h/∂y - h (∂u/∂x + ∂v/∂y)
% all terms are evaluated at the final state (last layer of u_yxt, v_yxt, h_yxt)
[~, ~, h_tend] = shallow_water_tendency(u_yxt(:,:,end), v_yxt(:,:,end), h_yxt(:,:,end), params);
[dudx, ~]    = central_difference(u_yxt(:,:,end), params.del_x, params.del_y);
[~, dvdy]    = central_difference(v_yxt(:,:,end), params.del_x, params.del_y);
[dhdx, dhdy] = central_difference(h_yxt(:,:,end), params.del_x, params.del_y);

term_u_dhdx = -u_yxt(2:end-1, 2:end-1, end) .* dhdx; % -u ∂h/∂x
term_v_dhdy = -v_yxt(2:end-1, 2:end-1, end) .* dhdy; % -v ∂h/∂y
term_h_div  = -h_yxt(2:end-1, 2:end-1, end) .* (dudx + dvdy); % -h (∂u/∂x + ∂v/∂y)

tend_color_range = [-1e-5 5e-6]; % m s^-1

figure
subplot(2,2,1); plot_tend_term(x_grid(2:end-1), y_grid(2:end-1), h_tend, term_u_dhdx, "∂h/∂t and -u∂h/∂x", 'y', tend_color_range); % function plot_tend_term is defined at the end
subplot(2,2,3); plot_tend_term(x_grid(2:end-1), y_grid(2:end-1), h_tend, term_v_dhdy, "∂h/∂t and -v∂h/∂y", 'y', tend_color_range);
subplot(2,2,[2,4]); plot_tend_term(x_grid(2:end-1), y_grid(2:end-1), h_tend, term_h_div, "∂h/∂t and -h(∂u/∂x+∂v/∂y)", 'r', tend_color_range);

save_figure('sw2d_ex3')

%% exercise 4.2 b) plot convergence (divergence) and height field
layer_div = params.ts + 1; % layer shown; the original code used the final layer, set to 51 for the 50th time step
u_t = u_yxt(:,:,layer_div);
v_t = v_yxt(:,:,layer_div);
h_t = h_yxt(:,:,layer_div);
[dudx, ~] = central_difference(u_t, params.del_x, params.del_y);
[~, dvdy] = central_difference(v_t, params.del_x, params.del_y);
divergence = dudx + dvdy; % ∂u/∂x + ∂v/∂y, interior points

figure
contourf(x_grid(2:end-1), y_grid(2:end-1), divergence, 'EdgeAlpha', 0);
c = colorbar;
colormap jet
clim([-6e-8 6e-8]);
c.Label.String = "divergence (s^{-1})";
hold on
[C, line_handle] = contour(x_mesh, y_mesh, (h_t - H) * 100, 'w', 'ShowText', 'on', 'LabelSpacing', 288);
clabel(C, line_handle, 'Color', 'w');
title("height deviation (isolines, 10^{-2} m) and divergence distribution");
xlabel("x (m)");
ylabel("y (m)");
xlim([x_grid(2) x_grid(end-1)]); % divergence only for interior points
ylim([y_grid(2) y_grid(end-1)]);

save_figure('sw2d_ex4')

%% =================================================================================================================================================
% FUNCTIONS: 
% ∂u/∂t + u ∂u/∂x + v ∂u/∂y - f v + g ∂h/∂x = 0
% ∂v/∂t + u ∂v/∂x + v ∂v/∂y + f u + g ∂h/∂y = 0
% ∂h/∂t + u ∂h/∂x + v ∂h/∂y + h (∂u/∂x + ∂v/∂y) = 0
% ==================================================================================================================================================
% gradient on x-axis and y-axis at interior points, central difference
function [var_grad_x, var_grad_y] = central_difference(var_t, del_x, del_y)
    % var_grad_x, var_grad_y : gradients of variable a, size (idim-2) x (idim-2)
    % var_t : variable a at t time step, size idim x idim, (y-axis, x-axis)
    % del_x, del_y : grid spacing on x-axis and y-axis

    % ∂a/∂x, x is the 2nd dimension
    var_grad_x = (var_t(2:end-1, 3:end) - var_t(2:end-1, 1:end-2)) / (2 * del_x);
    % ∂a/∂y, y is the 1st dimension and increases with row index
    var_grad_y = (var_t(3:end, 2:end-1) - var_t(1:end-2, 2:end-1)) / (2 * del_y);
end

% [u,v,h] tendency at time t
function [u_tend, v_tend, h_tend] = shallow_water_tendency(u_t, v_t, h_t, params)
    % u_tend, v_tend, h_tend : tendencies at interior points, size (idim-2) x (idim-2)
    % u_t, v_t, h_t : u, v, h distribution at t time step, size idim x idim
    % params : parameters, struct
    % params.del_x : grid spacing on x-axis
    % params.del_y : grid spacing on y-axis
    % params.g : gravitational acceleration
    % params.f : coriolis parameter

    [dudx, dudy] = central_difference(u_t, params.del_x, params.del_y);
    [dvdx, dvdy] = central_difference(v_t, params.del_x, params.del_y);
    [dhdx, dhdy] = central_difference(h_t, params.del_x, params.del_y);

    u_tend = -u_t(2:end-1, 2:end-1) .* dudx - v_t(2:end-1, 2:end-1) .* dudy + params.f * v_t(2:end-1, 2:end-1) - params.g * dhdx;
    v_tend = -u_t(2:end-1, 2:end-1) .* dvdx - v_t(2:end-1, 2:end-1) .* dvdy - params.f * u_t(2:end-1, 2:end-1) - params.g * dhdy;
    h_tend = -u_t(2:end-1, 2:end-1) .* dhdx - v_t(2:end-1, 2:end-1) .* dhdy - h_t(2:end-1, 2:end-1) .* (dudx + dvdy);
end

% time extrapolation
function var_next = time_extrapolation(var_t, var_prev, var_tend, del_t, method)
    % var_next : variable distribution at t+1 time step, interior points, size (idim-2) x (idim-2)
    % var_t : variable distribution at t time step, size idim x idim
    % var_prev : variable distribution at t-1 time step, size idim x idim
    % var_tend : variable tendency at time t, size (idim-2) x (idim-2)
    % del_t : time step
    % method : time extrapolation methods, string, 'forward_euler'||'leap_frog'

    switch lower(method)
        % convert 'text' to lower case

        case 'forward_euler'
            % forward Euler: var(t+1) = var(t) + del_t * var_tend
            var_next = var_t(2:end-1, 2:end-1) + del_t * var_tend;

        case 'leap_frog'
            % leap-frog: var(t+1) = var(t-1) + 2 * del_t * var_tend
            var_next = var_prev(2:end-1, 2:end-1) + 2 * del_t * var_tend;

        otherwise
            error('Unknown method: %s', method);
    end
end

% boundary conditions
function var_t = apply_boundary_condition(var_init, var_t, bc_type)
    % var_t : variable distribution at t time step, size idim x idim, boundary values are updated in this function
    % var_init : variable distribution at initial time step
    % bc_type : boundary condition types, string, 'constant'||'periodic'
    % constant b.c. : the variable values at the boundary are fixed
    % periodic b.c. : the boundary values are updated using the penultimate points

    switch lower(bc_type)
        % convert 'text' to lower case

        case 'constant'
            % constant b.c.
            var_t(:, [1 end]) = var_init(:, [1 end]); % line_1, line_idim
            var_t([1 end], :) = var_init([1 end], :); % row_1, row_idim

        case 'periodic'
            % periodic b.c.
            % line_1 = line_idim-1, line_idim = line_2
            % row_1 = row_idim-1, row_idim = row_2
            var_t(:, [1 end]) = var_t(:, [end-1 2]);
            var_t([1 end], :) = var_t([end-1 2], :);

        otherwise
            error('Unknown bc_type: %s', bc_type);
    end
end

% two-dimensional shallow water model
function [u_yxt, v_yxt, h_yxt] = shallow_water_model(u_init, v_init, h_init, params, bc_type)
    % u_yxt, v_yxt, h_yxt : u, v, h (y-axis, x-axis, time step), array, size idim x idim x (ts+1)
    % u_init, v_init, h_init : distributions at initial time step, size idim x idim
    % params : parameters, struct
    % params.idim : number of grid points on x-axis and y-axis
    % params.del_x : grid spacing on x-axis
    % params.del_y : grid spacing on y-axis
    % params.del_t : time step
    % params.g : gravitational acceleration
    % params.f : coriolis parameter
    % params.ts : total number of time steps
    % bc_type : boundary condition types, string, 'constant'||'periodic'

    % 1. preallocate
    u_yxt = zeros(params.idim, params.idim, params.ts + 1); % 1-based index in MATLAB
    v_yxt = zeros(params.idim, params.idim, params.ts + 1);
    h_yxt = zeros(params.idim, params.idim, params.ts + 1);
    u_yxt(:, :, 1) = u_init;
    v_yxt(:, :, 1) = v_init;
    h_yxt(:, :, 1) = h_init;

    % 2. first step (t = 0 -> 1): forward Euler
    % time extrapolation
    [u_tend, v_tend, h_tend] = shallow_water_tendency(u_yxt(:, :, 1), v_yxt(:, :, 1), h_yxt(:, :, 1), params);

    u_yxt(2:end-1, 2:end-1, 2) = time_extrapolation(u_yxt(:, :, 1), [], u_tend, params.del_t, 'forward_euler');
    v_yxt(2:end-1, 2:end-1, 2) = time_extrapolation(v_yxt(:, :, 1), [], v_tend, params.del_t, 'forward_euler');
    h_yxt(2:end-1, 2:end-1, 2) = time_extrapolation(h_yxt(:, :, 1), [], h_tend, params.del_t, 'forward_euler');

    % update boundary
    u_yxt(:, :, 2) = apply_boundary_condition(u_init, u_yxt(:, :, 2), bc_type);
    v_yxt(:, :, 2) = apply_boundary_condition(v_init, v_yxt(:, :, 2), bc_type);
    h_yxt(:, :, 2) = apply_boundary_condition(h_init, h_yxt(:, :, 2), bc_type);

    % 3. steps 2 and later: leap-frog
    for t = 2:params.ts
        % time extrapolation
        [u_tend, v_tend, h_tend] = shallow_water_tendency(u_yxt(:, :, t), v_yxt(:, :, t), h_yxt(:, :, t), params);

        u_yxt(2:end-1, 2:end-1, t+1) = time_extrapolation([], u_yxt(:, :, t-1), u_tend, params.del_t, 'leap_frog');
        v_yxt(2:end-1, 2:end-1, t+1) = time_extrapolation([], v_yxt(:, :, t-1), v_tend, params.del_t, 'leap_frog');
        h_yxt(2:end-1, 2:end-1, t+1) = time_extrapolation([], h_yxt(:, :, t-1), h_tend, params.del_t, 'leap_frog');

        % update boundary, on the same new layer (t+1)
        u_yxt(:, :, t+1) = apply_boundary_condition(u_init, u_yxt(:, :, t+1), bc_type);
        v_yxt(:, :, t+1) = apply_boundary_condition(v_init, v_yxt(:, :, t+1), bc_type);
        h_yxt(:, :, t+1) = apply_boundary_condition(h_init, h_yxt(:, :, t+1), bc_type);
    end
end

% plot one variable as a mesh surface at one time step
function surface_handle = plot_field(x_mesh, y_mesh, field, field_name, field_unit, color_range, z_range, time_step)
    % surface_handle : handle of the surface, used to update the figure in animation
    % field : variable distribution at one time step, size idim x idim
    % field_name, field_unit : strings, e.g. "h", "m"
    % color_range, z_range : [min max] of the color bar and of the z-axis
    % time_step : time step number shown in the figure

    surface_handle = mesh(x_mesh, y_mesh, field);
    colorbar;
    clim(color_range);
    title(field_name + " distribution");
    subtitle(sprintf('t = %03d Δt', time_step));
    xlabel("x (m)");
    ylabel("y (m)");
    zlabel(field_name + " (" + field_unit + ")");
    zlim(z_range);
end

% plot height tendency (filled) and one right-hand term (isolines) at interior points
function plot_tend_term(x_interior, y_interior, h_tend, term, panel_title, line_color, color_range)
    % h_tend : height tendency, size (idim-2) x (idim-2)
    % term : one right-hand term of the h-equation, same size, shown as isolines in 10^-6 m/s
    % line_color : color of the isolines, e.g. 'y', 'r'
    % color_range : [min max] of the color bar

    contourf(x_interior, y_interior, h_tend, 'EdgeAlpha', 0);
    c = colorbar;
    c.Label.String = "∂h/∂t (m/s)";
    clim(color_range);
    hold on
    [C, line_handle] = contour(x_interior, y_interior, term * 1e6, line_color, 'ShowText', 'on');
    clabel(C, line_handle, 'Color', line_color);
    title(panel_title + " (isolines, 10^{-6} m/s)");
    xlabel("x (m)");
    ylabel("y (m)");
    xlim([min(x_interior) max(x_interior)]);
    ylim([min(y_interior) max(y_interior)]);
end

% Save current figure 
function save_figure(file_name)
    fig = gcf; % get current figure
    set(fig, 'Units', 'inches', 'Position', [1, 1, 10, 5]);
    set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0, 0, 10, 5]);
    
    print(fig, file_name, '-dpng', '-r192'); % ., ., format, resolution
end