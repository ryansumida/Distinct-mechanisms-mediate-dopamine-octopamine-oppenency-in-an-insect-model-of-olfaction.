close all; clc;

%  Loads LN intracellular data file from LN_raw_traces.mat
%  and plots raw voltage trace for each recording.

%% Figure 1
% November 19, 2024, LN 1
% November 14, 2024, LN 2
% October 24, 2024, LN 3
% November 20, 2024, LN 4
% September 27, 2024, LN 5
% November 4, 2024, LN 6

%% Figure 2
% November 13, 2024, LN 7
% November 21, 2024, LN 8
% September 30, 2024, LN 9
% November 12, 2024, LN 10

%% Figure 3
% November 19, 2024, LN 1
% October 16, 2024, LN 11
% October 3, 2024, LN 12
% October 18, 2024, LN 13

% load pre-extracted data
load('LN_raw_traces2.mat');

n_files = numel(traces_all);

%% first pass: labeled figures (axes, ticks, title)
for k = 1:n_files
    if ~valid_idx(k)
        continue;
    end

    t         = times_all{k};
    trace_raw = traces_all{k};

    fig = figure('Position',       [100, 100, 800, 1200], ...
                 'Color',          'none', ...
                 'InvertHardcopy', 'off');
    ax = axes('Position', [0.12, 0.18, 0.83, 0.72]);
    hold(ax, 'on');

    plot(ax, t, trace_raw, 'k', 'LineWidth', 1.5);

    xlim(ax, [time_start, time_end]);
    ylim(ax, [y_lo, y_hi]);
    xticks(ax, x_ticks);
    yticks(ax, y_ticks);

    grid(ax, 'off');
    box(ax, 'off');

    set(ax, 'Color',      'none', ...
            'TickDir',    'out', ...
            'TickLength', [0.015 0.015], ...
            'Layer',      'top', ...
            'FontSize',   12);

    xlabel(ax, 'Time (s)',     'FontSize', 13);
    ylabel(ax, 'Voltage (mV)', 'FontSize', 13);
    title(ax, titles{k}, 'FontSize', 14, 'FontWeight', 'bold');
end

%% second pass: trace-only figures (no axes, transparent)

% uncomment block to enable saving
% output_dir = 'C:\Users\r.a.sumida\Downloads';
% if ~exist(output_dir, 'dir'); mkdir(output_dir); end

for k = 1:n_files
    if ~valid_idx(k)
        continue;
    end

    t         = times_all{k};
    trace_raw = traces_all{k};

    fig = figure('Position',       [100, 100, 800, 1200], ...
                 'Color',          'none', ...
                 'InvertHardcopy', 'off', ...
                 'MenuBar',        'none', ...
                 'ToolBar',        'none', ...
                 'DockControls',   'off');

    ax = axes('Parent',   fig, ...
              'Position', [0 0 1 1], ...
              'Units',    'normalized');
    hold(ax, 'on');

    plot(ax, t, trace_raw, 'k', 'LineWidth', 1.5);

    xlim(ax, [time_start, time_end]);
    ylim(ax, [y_lo, y_hi]);

    axis(ax, 'off');
    set(ax, 'Color',  'none', ...
            'XColor', 'none', ...
            'YColor', 'none', ...
            'XTick',  [], ...
            'YTick',  [], ...
            'Box',    'off');

    % % Uncomment to save each trace-only figure as a transparent PNG 
    % safe_name = regexprep(titles{k}, '[^\w]+', '_');
    % fname     = sprintf('LN_trace_%02d_%s.png', k, safe_name);
    % exportgraphics(fig, fullfile(output_dir, fname), ...
    %     'BackgroundColor', 'none', ...
    %     'Resolution',      300);
    % fprintf('Saved %s\n', fname);
    % close(fig);
end