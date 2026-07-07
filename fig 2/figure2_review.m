close all
clear all; clc;

%% Figure 2

% load data
load('LN_all_data_mean_oct.mat');
LN_all_data_mean_oct = LN_all_data_mean;

load('LN_all_data_mean_dop.mat');
LN_all_data_mean_dop = LN_all_data_mean;

clear LN_all_data_mean

tmp = load('row_labels_oct.mat', 'row_labels');
row_labels_oct_raw = tmp.row_labels;

tmp = load('row_labels_dop.mat', 'row_labels');
row_labels_dop_raw = tmp.row_labels;

% combined control matrix (oct + dop only)
together = [LN_all_data_mean_oct; LN_all_data_mean_dop];
control  = together(1:2:end, :);

oct_ctrl_labels = row_labels_oct_raw(1:2:end);
dop_ctrl_labels = row_labels_dop_raw(1:2:end);
all_ctrl_labels = [oct_ctrl_labels, dop_ctrl_labels];

n_LN      = size(control,1) / 5;
ln_labels = all_ctrl_labels(1:5:end);

ln_display = cell(1, n_LN);
for k = 1:n_LN
    parts = strsplit(ln_labels{k}, ' | ');
    ln_display{k} = strtrim(parts{2});
end

% fixed LN# assignment by date
fixed_assignments = { ...
    'November 19, 2024',  1; ...
    'November 14, 2024',  2; ...
    'October 24, 2024',   3; ...
    'November 20, 2024',  4; ...
    'September 27, 2024', 5; ...
    'November 4, 2024',   6; ...
    'November 13, 2024',  7; ...
    'November 21, 2024',  8; ...
    'September 30, 2024', 9; ...
    'November 12, 2024',  10; ...
    'October 16, 2024',   11; ...
    'October 3, 2024',    12; ...
    'October 18, 2024',   13; ...
};

find_ln = @(str) find(cellfun(@(x) contains(x, str), ln_display), 1);

ln_number = zeros(1, n_LN);
unmatched_dates = {};
for i = 1:size(fixed_assignments,1)
    idx = find_ln(fixed_assignments{i,1});
    ln_number(idx) = fixed_assignments{i,2};
end

% Clustering (auto-assigns LN#s to unfixed LNs, matching original numbering)
CLUSTER_MODE = 'hexanol';

switch CLUSTER_MODE
    case 'hexanol'
        cluster_input = control(1:5:end, 200:280);
    case 'all_mean'
        n_LN_tmp      = size(control,1) / 5;
        cluster_input = zeros(n_LN_tmp, length(200:280));
        for kk = 1:n_LN_tmp
            rows_kk = (kk-1)*5+1 : (kk-1)*5+5;
            cluster_input(kk,:) = mean(control(rows_kk, 200:280), 1);
        end
end

c          = linkage(cluster_input, 'complete', 'correlation');
clustering = cluster(c, 2);

ln1_idx   = find(ln_number == 1, 1);
raw_c1_id = clustering(ln1_idx);
raw_c2_id = 3 - raw_c1_id;

idx_c1_raw = find(clustering == raw_c1_id);
idx_c2_raw = find(clustering == raw_c2_id);

[~, ~, outperm] = dendrogram(c, n_LN);
close(gcf);

assigned_mask_c1 = ln_number(idx_c1_raw) > 0;
fixed_c1   = idx_c1_raw(assigned_mask_c1);
unfixed_c1 = idx_c1_raw(~assigned_mask_c1);

assigned_mask_c2 = ln_number(idx_c2_raw) > 0;
fixed_c2   = idx_c2_raw(assigned_mask_c2);
unfixed_c2 = idx_c2_raw(~assigned_mask_c2);

[~, ord_unfix_c1] = ismember(unfixed_c1, outperm);
[~, idx_sort_c1]  = sort(ord_unfix_c1);
unfixed_c1_sorted = unfixed_c1(idx_sort_c1);

[~, ord_unfix_c2] = ismember(unfixed_c2, outperm);
[~, idx_sort_c2]  = sort(ord_unfix_c2);
unfixed_c2_sorted = unfixed_c2(idx_sort_c2);

next_ln = max(ln_number) + 1;
for k = 1:length(unfixed_c1_sorted)
    ln_number(unfixed_c1_sorted(k)) = next_ln;
    next_ln = next_ln + 1;
end
for k = 1:length(unfixed_c2_sorted)
    ln_number(unfixed_c2_sorted(k)) = next_ln;
    next_ln = next_ln + 1;
end

% colors per LN# (needed for Fig 8 sidebar and consistency through later pltos)
ln_nums_c1_tmp = ln_number(idx_c1_raw);
ln_nums_c2_tmp = ln_number(idx_c2_raw);

cmap_lookup = zeros(n_LN, 3);

if ~isempty(ln_nums_c1_tmp)
    [~, sortord1] = sort(ln_nums_c1_tmp);
    ln_nums_c1_sorted_tmp = ln_nums_c1_tmp(sortord1);
    if numel(ln_nums_c1_sorted_tmp) == 1
        cmap_lookup(ln_nums_c1_sorted_tmp,:) = [0.85 0.05 0.05];
    else
        ramp1 = interp1([1; numel(ln_nums_c1_sorted_tmp)], ...
                        [0.85 0.05 0.05; 0.05 0.70 0.05], ...
                        (1:numel(ln_nums_c1_sorted_tmp))', 'linear');
        for k = 1:numel(ln_nums_c1_sorted_tmp)
            cmap_lookup(ln_nums_c1_sorted_tmp(k), :) = ramp1(k, :);
        end
    end
end

if ~isempty(ln_nums_c2_tmp)
    [~, sortord2] = sort(ln_nums_c2_tmp);
    ln_nums_c2_sorted_tmp = ln_nums_c2_tmp(sortord2);
    if numel(ln_nums_c2_sorted_tmp) == 1
        cmap_lookup(ln_nums_c2_sorted_tmp,:) = [0.95 0.90 0.05];
    else
        ramp2 = interp1([1; numel(ln_nums_c2_sorted_tmp)], ...
                        [0.95 0.90 0.05; 0.05 0.15 0.80], ...
                        (1:numel(ln_nums_c2_sorted_tmp))', 'linear');
        for k = 1:numel(ln_nums_c2_sorted_tmp)
            cmap_lookup(ln_nums_c2_sorted_tmp(k), :) = ramp2(k, :);
        end
    end
end

% heatmap window: 8 s to 20 s (bins 160..400)
xlim_bins      = [160 400];
hm_xticks      = [41 141 241];   % 10, 15, 20 s
hm_xticklabels = {'10','15','20'};

odor_names  = {'Hexanol','Benzaldehyde','Linalool','Geraniol','Citral'};
odor_colors = {'#a1d99b','#9ecae1','#fc9272','#bcbddc','#feb24c'};

% color limits shared across heatmap figures 
% so clim matches the original script, which computes limits across all rows of l/m.
c1_rows_tmp = cell2mat(arrayfun(@(k) (k-1)*5+1 : k*5, idx_c1_raw(:)', 'UniformOutput', false));
c2_rows_tmp = cell2mat(arrayfun(@(k) (k-1)*5+1 : k*5, idx_c2_raw(:)', 'UniformOutput', false));
l_tmp = control(c1_rows_tmp, :);
m_tmp = control(c2_rows_tmp, :);
clim_min = min(min(l_tmp(:, xlim_bins(1):xlim_bins(2)), [], 'all'), ...
               min(m_tmp(:, xlim_bins(1):xlim_bins(2)), [], 'all'));
clim_max = max(max(l_tmp(:, xlim_bins(1):xlim_bins(2)), [], 'all'), ...
               max(m_tmp(:, xlim_bins(1):xlim_bins(2)), [], 'all'));

% grab date for LN# lookup
ln_num_by_date = containers.Map();
for k = 1:n_LN
    ln_num_by_date(ln_display{k}) = ln_number(k);
end

parse_ln_nums = @(rlabels) parse_ln_nums_helper(rlabels, ln_num_by_date);

%% dop: split control vs drug groups + look up LN#'s
dop_ctrl_data  = LN_all_data_mean_dop(1:2:end, :);
dop_drug_data  = LN_all_data_mean_dop(2:2:end, :);
dop_ctrl_lbls  = row_labels_dop_raw(1:2:end);
n_LN_dop       = size(dop_ctrl_data, 1) / 5;
ln_nums_dop    = parse_ln_nums(dop_ctrl_lbls(1:5:end));

clim_dop = [min(min(dop_ctrl_data(:, xlim_bins(1):xlim_bins(2)), [], 'all'), ...
                min(dop_drug_data(:, xlim_bins(1):xlim_bins(2)), [], 'all')), ...
            max(max(dop_ctrl_data(:, xlim_bins(1):xlim_bins(2)), [], 'all'), ...
                max(dop_drug_data(:, xlim_bins(1):xlim_bins(2)), [], 'all'))];

%% Figure 9: Dopamine heatmap

draw_condition_figure(9, 'Dopamine: Control vs Drug', 'DA', ...
    dop_ctrl_data, dop_drug_data, ln_nums_dop, n_LN_dop, ...
    cmap_lookup, clim_dop, xlim_bins, hm_xticks, hm_xticklabels, clim_min, clim_max);


%%  Figure 10, Initial peak: max voltage in first 750 ms after odor onset

onset_bin  = 200;
early_bins = onset_bin : onset_bin + 14;  

ctrl_max = max(dop_ctrl_data(:, early_bins), [], 2);   % per LN-odor combo
drug_max = max(dop_drug_data(:, early_bins), [], 2);

n_above = sum(drug_max > ctrl_max);
n_total = numel(ctrl_max);

set(figure(10), 'Position', [10 400 320 550], 'Color', 'w')
plot(ctrl_max, drug_max, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', 'MarkerSize', 10)
hold on
lims = [min([ctrl_max; drug_max]), max([ctrl_max; drug_max])];
lims = lims + [-0.05 0.05] * diff(lims);
line(lims, lims, 'Color', 'k', 'LineWidth', 1.5, 'Clipping', 'off')
xlim(lims); ylim(lims); axis square; box on
xlabel('max Voltage (mV) Control')
ylabel('max Voltage (mV) DA')
t = text(0.1, 0.91, sprintf('n=%d', n_total), ...
         'Units', 'normalized', 'FontSize', 14, 'FontAngle', 'italic');
set(t, 'FontWeight', 'normal')

set(findall(figure(10), '-property', 'FontWeight'), 'FontWeight', 'bold')

objs = findall(figure(10), '-property', 'FontSize');
for k = 1:numel(objs)
    objs(k).FontSize = objs(k).FontSize + 6;
end

ax = gca;
ax.XLabel.FontSize = 18;
ax.YLabel.FontSize = 18;

%%  Figure 11, Per-LN odor traces for selected LNs
%  Rows: LN20, LN4, LN9.   Columns: Control vs Dopamine.

target_lns = [20 4 9];   % rows, top to bottom

fig11 = figure(11);
set(fig11, 'Position', [10 100 700 750], 'Color', 'w')

ax_all = gobjects(0);

for r = 1:numel(target_lns)
    ln  = target_lns(r);
    idx = find(ln_nums_dop == ln, 1);

    if isempty(idx)
        warning('LN %d not found in the dopamine cohort (ln_nums_dop). Skipping row.', ln);
        continue;
    end

    rows    = (idx-1)*5 + 1 : idx*5;     % the 5 odor rows for this LN
    ctrl_LN = dop_ctrl_data(rows, :);    % 5 x 799
    dop_LN  = dop_drug_data(rows, :);    % 5 x 799

    cond_data  = {ctrl_LN, dop_LN};
    cond_names = {'Control', 'DA'};

    for col = 1:2
        data = cond_data{col};
        ax = subplot(3, 2, (r-1)*2 + col); hold on
        ax_all(end+1) = ax;  
        for od = 1:5
            plot(data(od,:), 'LineWidth', 1.2, 'Color', odor_colors{od}, ...
                 'DisplayName', odor_names{od})
        end
        plot(mean(data,1), 'LineWidth', 2, 'Color', 'k', 'DisplayName', 'Mean')

        title(sprintf('LN %d, %s', ln, cond_names{col}))
        xlabel('Time (s)'); ylabel('Voltage (mV)')
        xlim([120 480]); xticks([120 200 280 480]); xticklabels({'6','10','14','24'})

        if r == 1 && col == 1
            legend('Location', 'northeast', 'FontSize', 7, 'NumColumns', 3)
        end
    end
end

yl = cell2mat(get(ax_all, 'YLim'));
common_yl = [min(yl(:,1)), max(yl(:,2))];
set(ax_all, 'YLim', common_yl)

hText = findall(fig11, '-property', 'FontSize');
for h = hText'
    set(h, 'FontSize', get(h, 'FontSize') + 3)
end

%%  Figure 12, Bar plot: mean max voltage (first 750 ms after odor onset) DA 

early_bins_bar = 200:214;
x1 = 1;
x2 = 1.75;

bar_colors = struct('ctrl_da', [188 189 220]/255, ...
                    'da',      [120 112 164]/255);

ctrl_data  = dop_ctrl_data;
drug_data  = dop_drug_data;
drug_label = 'DA';
bar_color  = bar_colors.da;
ctrl_color = bar_colors.ctrl_da;

n = size(ctrl_data, 1);
ctrl_max_bar = max(ctrl_data(:, early_bins_bar), [], 2);
drug_max_bar = max(drug_data(:, early_bins_bar), [], 2);

ctrl_mean = mean(ctrl_max_bar);
drug_mean = mean(drug_max_bar);
ctrl_sem  = std(ctrl_max_bar) / sqrt(n);
drug_sem  = std(drug_max_bar) / sqrt(n);

% paired t-test
[~, p] = ttest(ctrl_max_bar, drug_max_bar);
if p < 0.001,     sig_str = '***';
elseif p < 0.01,  sig_str = '**';
elseif p < 0.05,  sig_str = '*';
else,             sig_str = 'n.s.';
end 

fig17 = figure(12);
set(fig17, 'Position', [10 400 380 400], 'Color', 'w')
hold on

bar(x1, ctrl_mean, 0.6, 'FaceColor', ctrl_color, 'EdgeColor', 'k', ...
    'DisplayName', 'Control');
bar(x2, drug_mean, 0.6, 'FaceColor', bar_color,  'EdgeColor', 'k', ...
    'DisplayName', drug_label);

scatter(x1*ones(n,1),   ctrl_max_bar, 150, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', [0.5 0.5 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off')
scatter(x2*ones(n,1), drug_max_bar, 150, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', [0.5 0.5 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off')

errorbar(x1, ctrl_mean, ctrl_sem, 'k', 'LineWidth', 1.2, 'CapSize', 20, ...
         'LineStyle', 'none', 'HandleVisibility', 'off')
errorbar(x2, drug_mean, drug_sem, 'k', 'LineWidth', 1.2, 'CapSize', 20, ...
         'LineStyle', 'none', 'HandleVisibility', 'off')

xlim([0.3 2.7])
xticks([])
ylabel('mean max Voltage (mV)')
box off

lg = legend('Location', 'northeast', 'NumColumns', 1);
lg.FontSize = 24;

ax = gca;
ax.FontSize        = 18;
ax.YLabel.FontSize = 18;
ax.XColor          = 'none';

ylim([0 8])

% significance bracket
sig_y = max([ctrl_max_bar; drug_max_bar]) * 1.05;
cur_ylim = ylim;
if sig_y > cur_ylim(2) - 0.3
    ylim([cur_ylim(1), sig_y + 0.5]);
end
line([x1 x2], [sig_y sig_y], 'Color', 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off')
text(mean([x1 x2]), sig_y, sig_str, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'bottom', 'FontSize', 20, 'HandleVisibility', 'off')

set(findall(fig17, '-property', 'FontWeight'), 'FontWeight', 'bold')

% paired t-test
[~, p] = ttest(ctrl_max_bar, drug_max_bar);
fprintf('(max voltage, first 750 ms) paired t-test: p = %.4g\n', p);
if p < 0.001,     sig_str = '***';
elseif p < 0.01,  sig_str = '**';
elseif p < 0.05,  sig_str = '*';
else,             sig_str = 'n.s.';
end

%% Figure 13, Bar plot: mean min voltage (hyperpolarization, bins 200:280) DA 

min_bins = 200:280;

ctrl_min_bar = min(dop_ctrl_data(:, min_bins), [], 2);
drug_min_bar = min(dop_drug_data(:, min_bins), [], 2);

n2 = numel(ctrl_min_bar);

ctrl_min_mean = mean(ctrl_min_bar);
drug_min_mean = mean(drug_min_bar);
ctrl_min_sem  = std(ctrl_min_bar) / sqrt(n2);
drug_min_sem  = std(drug_min_bar) / sqrt(n2);

% paired t-test
[~, p_min] = ttest(ctrl_min_bar, drug_min_bar);
fprintf('(min voltage, bins 200:280) paired t-test: p = %.4g\n', p_min);
if p_min < 0.001,     sig_str_min = '***';
elseif p_min < 0.01,  sig_str_min = '**';
elseif p_min < 0.05,  sig_str_min = '*';
else,                 sig_str_min = 'n.s.';
end

fig13 = figure(13);
set(fig13, 'Position', [10 400 380 400], 'Color', 'w')
hold on

bar(x1, ctrl_min_mean, 0.6, 'FaceColor', ctrl_color, 'EdgeColor', 'k', ...
    'DisplayName', 'Control');
bar(x2, drug_min_mean, 0.6, 'FaceColor', bar_color,  'EdgeColor', 'k', ...
    'DisplayName', drug_label);

scatter(x1*ones(n2,1), ctrl_min_bar, 150, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', [0.5 0.5 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off')
scatter(x2*ones(n2,1), drug_min_bar, 150, 'MarkerFaceColor', 'none', ...
    'MarkerEdgeColor', [0.5 0.5 0.5], 'LineWidth', 0.5, 'HandleVisibility', 'off')

errorbar(x1, ctrl_min_mean, ctrl_min_sem, 'k', 'LineWidth', 1.2, 'CapSize', 20, ...
         'LineStyle', 'none', 'HandleVisibility', 'off')
errorbar(x2, drug_min_mean, drug_min_sem, 'k', 'LineWidth', 1.2, 'CapSize', 20, ...
         'LineStyle', 'none', 'HandleVisibility', 'off')

xlim([0.3 2.7])
xticks([])
ylabel('mean min Voltage (mV)')
box off

lg = legend('Location', 'northeast', 'NumColumns', 1);
lg.FontSize = 24;

ax = gca;
ax.FontSize        = 18;
ax.YLabel.FontSize = 18;
ax.XColor          = 'none';

yl_min = min([ctrl_min_bar; drug_min_bar]);
yl_max = max([ctrl_min_bar; drug_min_bar]);
pad    = 0.1 * (yl_max - yl_min);
ylim([min(0, yl_min - pad), max(0, yl_max + pad)])

% significance bracket 
sig_y = min([ctrl_min_bar; drug_min_bar]) - 0.15 * abs(yl_max - yl_min);
cur_ylim = ylim;
if sig_y < cur_ylim(1) + 0.3
    ylim([sig_y - 0.5, cur_ylim(2)]);
end
line([x1 x2], [sig_y sig_y], 'Color', 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off')
text(mean([x1 x2]), sig_y, sig_str_min, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'top', 'FontSize', 20, 'HandleVisibility', 'off')

set(findall(fig13, '-property', 'FontWeight'), 'FontWeight', 'bold')


%% Figure 14, Scatter: min voltage (bins 200:280), Control vs DA

set(figure(14), 'Position', [10 400 320 550], 'Color', 'w')
plot(ctrl_min_bar, drug_min_bar, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', 'MarkerSize', 10)
hold on
lims_min = [min([ctrl_min_bar; drug_min_bar]), max([ctrl_min_bar; drug_min_bar])];
lims_min = lims_min + [-0.05 0.05] * diff(lims_min);
line(lims_min, lims_min, 'Color', 'k', 'LineWidth', 1.5, 'Clipping', 'off')
xlim(lims_min); ylim(lims_min); axis square; box on
xlabel('min Voltage (mV) Control')
ylabel('min Voltage (mV) DA')
t14 = text(0.1, 0.91, sprintf('n=%d', n2), ...
           'Units', 'normalized', 'FontSize', 14, 'FontAngle', 'italic');
set(t14, 'FontWeight', 'normal')

set(findall(figure(14), '-property', 'FontWeight'), 'FontWeight', 'bold')

objs14 = findall(figure(14), '-property', 'FontSize');
for k = 1:numel(objs14)
    objs14(k).FontSize = objs14(k).FontSize + 6;
end

ax14 = gca;
ax14.XLabel.FontSize = 18;
ax14.YLabel.FontSize = 18;

%% Figure 15, PSTH: mean voltage trace, Control vs DA (8-20 s window)

psth_bins = 160:400;                 
psth_time = psth_bins / 20;         

ctrl_mean_trace = mean(dop_ctrl_data(:, psth_bins), 1);
drug_mean_trace = mean(dop_drug_data(:, psth_bins), 1);

fig15 = figure(15);
set(fig15, 'Position', [10 400 500 250], 'Color', 'w')
hold on

plot(psth_time, ctrl_mean_trace, 'LineWidth', 2, 'Color', ctrl_color, 'DisplayName', 'Control')
plot(psth_time, drug_mean_trace, 'LineWidth', 2, 'Color', bar_color,  'DisplayName', drug_label)

xlabel('Time (s)')
ylabel('mean Voltage (mV)')
xlim([psth_time(1) psth_time(end)])
box on

lg = legend('Location', 'northeast', 'NumColumns', 1);
lg.FontSize = 14;

ax = gca;
ax.FontSize        = 16;
ax.XLabel.FontSize = 18;
ax.YLabel.FontSize = 18;

set(findall(fig15, '-property', 'FontWeight'), 'FontWeight', 'bold')


%% helper functions
function ln_nums = parse_ln_nums_helper(per_ln_labels, ln_num_by_date)
    n = numel(per_ln_labels);
    ln_nums = zeros(1, n);
    for k = 1:n
        parts = strsplit(per_ln_labels{k}, ' | ');
        date_str = strtrim(parts{2});
        if isKey(ln_num_by_date, date_str)
            ln_nums(k) = ln_num_by_date(date_str);
        else
            warning('No LN# found for date "%s"', date_str);
        end
    end
end

function draw_condition_figure(fig_num, fig_title, drug_title, ...
                                ctrl_data, drug_data, ln_nums, n_LN_here, ...
                                cmap_lookup, clim_vals, xlim_bins, ...
                                hm_xticks, hm_xticklabels, clim_min, clim_max)
    fig = figure(fig_num);
    fig_pos = [10 200 1100 700];
    set(fig, 'Position', fig_pos, 'Color', 'w');

    heatmap_h = 0.72;
    heatmap_w = 0.55 * heatmap_h * (fig_pos(4) / fig_pos(3));
    block_w   = 0.04;
    bottom_y  = 0.10;

    ax_ctrl_left  = 0.07;
    ax_block_left = ax_ctrl_left + heatmap_w;
    ax_drug_left  = ax_block_left + block_w;

    % Control heatmap (left) 
    ax_ctrl = axes('Position', [ax_ctrl_left, bottom_y, heatmap_w, heatmap_h]);
    imagesc(ctrl_data(:, xlim_bins(1):xlim_bins(2)))
    clim([clim_min clim_max])
    xlabel('Time (s)', 'FontSize', 13)
    %ylabel('LN / Odor Combinations', 'FontSize', 13)
    title('Control', 'FontSize', 14, 'FontWeight', 'bold')
    xticks(hm_xticks); xticklabels(hm_xticklabels)
    set(ax_ctrl, 'FontSize', 12, 'YTickLabel', [])

    % LN# block column (middle)
    ax_block = axes('Position', [ax_block_left, bottom_y, block_w, heatmap_h]);
    hold(ax_block, 'on')
    for k = 1:n_LN_here
        rows   = (k-1)*5 + 1 : k*5;
        ln_num = ln_nums(k);
        if ln_num == 0
            label = 'LN ?';
        else
            label = sprintf('LN %d', ln_num);
        end
        fill(ax_block, [0 1 1 0], ...
            [min(rows)-0.5 min(rows)-0.5 max(rows)+0.5 max(rows)+0.5], ...
            [1 1 1], 'EdgeColor', 'k', 'LineWidth', 0.8)
        text(ax_block, 0.5, mean(rows), label, ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'FontSize', 10, 'Color', 'k', 'FontWeight', 'bold')
    end
    set(ax_block, 'YLim', [0.5, n_LN_here*5 + 0.5], 'YDir', 'reverse', ...
        'XTick', [], 'YTick', [], 'Box', 'off', ...
        'XColor', 'none', 'YColor', 'none')

    % Drug condition heatmap (right) 
    ax_drug = axes('Position', [ax_drug_left, bottom_y, heatmap_w, heatmap_h]);
    imagesc(drug_data(:, xlim_bins(1):xlim_bins(2)))
    clim([clim_min clim_max])
    xlabel('Time (s)', 'FontSize', 13)
    title(drug_title, 'FontSize', 14, 'FontWeight', 'bold')
    xticks(hm_xticks); xticklabels(hm_xticklabels)
    set(ax_drug, 'FontSize', 12, 'YTickLabel', [])

    % Colorbar (right of drug heatmap) 
    cb = colorbar(ax_drug, 'Position', ...
        [ax_drug_left + heatmap_w + 0.012, bottom_y, 0.018, heatmap_h]);
    cb.Label.String   = 'mV';
    cb.FontSize       = 12;
    cb.Label.FontSize = 13;

    set(findall(fig, '-property', 'FontWeight'), 'FontWeight', 'bold')

    hText = findall(fig, '-property', 'FontSize');
    for h = hText'
        set(h, 'FontSize', get(h, 'FontSize') + 3)
    end

    hBlock = findall(ax_block, 'Type', 'text');
    hAll   = findall(fig, '-property', 'FontSize');
    for h = hAll'
        if any(h == hBlock)
            continue;
        end
        set(h, 'FontSize', get(h, 'FontSize') + 5)
    end
end