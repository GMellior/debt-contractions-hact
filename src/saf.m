
% This script builds a smooth nonuniform grid that hits all prescribed anchors exactly
% db steps are optimized for smoothness before the last anchor, then transition smoothly to a tail where db grows linearly with b
% The tail slope is chosen so the grid has the requested size and ends at bmax

anchors         = anchors(:).';
targets         = [bmin,anchors];
segment_lengths = diff(targets);
target_I        = I;

% How many db in each segment between anchors?
% The vector intervals_per_segment only works for the original anchors. A general implementation
% should calculate it automatically. If experimenting with other anchors, switch to exact_anchors = 0;
intervals_per_segment = [19:-1:8,4,2*ones(1, 6)];  

if numel(intervals_per_segment) ~= numel(segment_lengths)
    error('The interval-allocation vector has the wrong length.');
end

number_prefix_intervals = sum(intervals_per_segment);

%% Equality constraints: every target-to-target segment sums exactly
% A*db_prefix = segment_lengths.'
A      = zeros(numel(segment_lengths), number_prefix_intervals);
cursor = 1;
for row = 1:numel(intervals_per_segment)
    count                              = intervals_per_segment(row);
    A(row,cursor:(cursor + count - 1)) = 1;
    cursor                             = cursor + count;
end

%% Minimum-curvature prefix
% Penalize first and second differences of db while imposing exact anchor constraints. 
% Note: the small identity term makes the KKT system numerically well behaved without materially changing the solution.
E              = eye(number_prefix_intervals);
D1             = diff(E,1,1);
D2             = diff(E,2,1);
regularization = 1e-4;
Q              = D2.'*D2  + regularization*(D1.' * D1) + 1e-10*E;
endpoint_step  = 0.0125;

% Force the last and third-from-last prefix steps to equal 0.0125. Together
% with the dense-anchor sum constraints, this gives a flat handoff at the
% end of the anchor region
C                 = [A;E(end,:);E(end-2,:)];
constraint_values = [segment_lengths(:);endpoint_step;endpoint_step];
KKT               = [Q,C.';C,zeros(size(C,1))];
rhs 		      = [zeros(number_prefix_intervals,1);constraint_values];
solution          = KKT\rhs;
db_prefix         = solution(1:number_prefix_intervals).';

if any(~isfinite(db_prefix)) || any(db_prefix<=0)
    error('The optimized prefix contains an invalid or nonpositive step');
end

b_prefix          = bmin + [0,cumsum(db_prefix)];
anchor_indices    = 1 + cumsum(intervals_per_segment);
%% Linear tail
last_anchor       = anchors(end);

% Between last_anchor and linear_tail_start, the slope d(db)/db moves smoothly from zero to its final constant value
transition_width  = 0.6;
linear_tail_start = last_anchor + transition_width;
if target_I < numel(b_prefix)
    error(['target_I is too small. It must be at least %d for the chosen anchor allocation'], numel(b_prefix));
end
% Solve one scalar parameter so that point target_I lands at bmax.
endpoint_error = @(tail_slope) terminal_error(tail_slope,target_I,bmax,b_prefix,endpoint_step,last_anchor,transition_width,linear_tail_start);
lower          = 0;
upper          = 0.01;

while endpoint_error(upper)<0
    upper = 2*upper;
    if upper > 1
        error('Could not bracket a positive linear-tail slope');
    end
end

options      = optimset('TolX',1e-13,'Display','off');
tail_slope   = fzero(endpoint_error,[lower,upper],options);
b            = build_full_grid(target_I,tail_slope,b_prefix,endpoint_step,last_anchor,transition_width,linear_tail_start);
db           = diff(b);
%% Verification
anchor_error = b(anchor_indices)-anchors;

assert(all(isfinite(b)) && all(isfinite(db)), ...
    'The grid contains nonfinite values');
assert(all(db>0), ...
    'The grid is not strictly increasing');
assert(max(abs(anchor_error))<1e-11, ...
    'At least one anchor was not hit accurately');
assert(abs(b(end) - bmax)<1e-8, ...
    'The final grid point does not equal bmax accurately');

% Check that db is affine in b after the transition.
tail_mask     = b(1:end-1)>=linear_tail_start;
tail_b        = b(1:end-1);
tail_b        = tail_b(tail_mask);
tail_db       = db(tail_mask);
tail_fit      = polyfit(tail_b,tail_db,1);
tail_residual = tail_db-polyval(tail_fit, tail_b);
b             = b';

% fprintf('I = %d\n', numel(b));
% fprintf('Prefix intervals = %d\n',number_prefix_intervals);
% fprintf('Maximum anchor error = %.3e\n', max(abs(anchor_error)));
% fprintf('Endpoint error = %.3e\n', b(end) - bmax);
% fprintf('Maximum linear-tail residual = %.3e\n',max(abs(tail_residual)));
% fprintf('Tail slope d(db)/db = %.15g\n',tail_slope);
% fprintf('Minimum db = %.15g\n', min(db));
% fprintf('Maximum db = %.15g\n', max(db));
% 
% %% Plots
% % 1. Full step-size profile
% figure('Name','Full step-size profile');
% plot(b(1:end-1),db,'LineWidth', 1.25);
% hold on;
% xline(last_anchor,'--','Last anchor');
% xline(linear_tail_start,':','Exact linear tail starts');
% xlabel('b');
% ylabel('db');
% title('Smooth anchor-first grid: full step-size profile');
% grid on;
% 
% % 2. Detailed anchor region
% figure('Name','Anchor region');
% zoom_mask = b(1:end-1)<=1.5;
% plot(b(1:end-1),db,'-', 'LineWidth',1.1);
% hold on;
% 
% anchor_step_indices = min(anchor_indices,numel(db));
% scatter(b(anchor_indices),db(anchor_step_indices),34,'x','LineWidth',1.2);
% 
% xline(last_anchor, '--', 'Last anchor');
% xline(linear_tail_start, ':', 'Exact linear tail starts');
% xlim([bmin, 1.5]);
% 
% % Use the zoom mask to set a useful vertical range without changing data.
% zoom_db = db(zoom_mask);
% y_padding = 0.05 * (max(zoom_db) - min(zoom_db));
% ylim([min(zoom_db) - y_padding, max(zoom_db) + y_padding]);
% 
% xlabel('b');
% ylabel('db');
% title('Zoom: smooth prefix, dense anchors, and transition');
% legend('db', 'Exact anchor grid points', 'Location', 'best');
% grid on;
% 
% % 3. Slope of db with respect to b
% slope_db = diff(db) ./ diff(b(1:end-1));
% slope_b = b(2:end-1);
% 
% figure('Name', 'Slope of db');
% plot(slope_b, slope_db, 'LineWidth', 1.25);
% hold on;
% yline(tail_slope, '--', 'Solved linear-tail slope');
% xline(linear_tail_start, ':', 'Exact linear tail starts');
% xlim([bmin, 8]);
% xlabel('b');
% ylabel('\Delta db / \Delta b');
% title('After the transition, the db slope is constant');
% grid on;

%% Local functions
function value = integrated_smootherstep(u)
% Integral from zero to u of 6*s^5 - 15*s^4 + 10*s^3
    value = u.^6 - 3 .* u.^5 + 2.5 .* u.^4;
end

function step = post_anchor_step(b_left,tail_slope,endpoint_step,last_anchor,transition_width,linear_tail_start)
% Step size as a function of the left-hand grid point

    if b_left<linear_tail_start
        u    = (b_left-last_anchor)/transition_width;
        step = endpoint_step + tail_slope*transition_width*integrated_smootherstep(u);
    else
        step_at_linear_start = endpoint_step + 0.5*tail_slope*transition_width;
        % From this point onward, db is exactly affine in b
        step                 = step_at_linear_start + tail_slope*(b_left-linear_tail_start);
    end
end

function grid = build_full_grid(number_of_points,tail_slope,b_prefix,endpoint_step,last_anchor,transition_width,linear_tail_start)
% Append post-anchor points until the requested grid length is reached

    if number_of_points<numel(b_prefix)
        error('I is smaller than the anchor-first prefix.');
    end
    grid                  = zeros(1,number_of_points);
    prefix_length         = numel(b_prefix);
    grid(1:prefix_length) = b_prefix;

    for index = prefix_length:(number_of_points-1)
        grid(index+1) = grid(index) + post_anchor_step(grid(index),tail_slope,endpoint_step,last_anchor,transition_width,linear_tail_start);
    end
end

function error_value = terminal_error(tail_slope,number_of_points,bmax,b_prefix,endpoint_step,last_anchor,transition_width,linear_tail_start)
% Difference between the final generated point and bmax
    trial_grid  = build_full_grid(number_of_points,tail_slope,b_prefix,endpoint_step,last_anchor,transition_width,linear_tail_start);
    error_value = trial_grid(end) - bmax;
end
