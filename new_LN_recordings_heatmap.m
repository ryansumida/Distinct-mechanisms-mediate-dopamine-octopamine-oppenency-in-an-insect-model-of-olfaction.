close all
clear all; clc;

%% voltage heatmap figure for new LN intracellular recordings, rebuttal figure

% load data
load('LN_all_data_mean_new.mat');   

tmp = load('row_labels_new.mat');

row_labels = tmp.row_labels;


%  parse row_labels into a struct array 

n_rows = numel(row_labels);
n_LN   = n_rows / 5;   % always 5 rows per LN (some may be NaN)

% row fields
row_ln_num   = zeros(1, n_rows);   % LN index 
row_locust   = zeros(1, n_rows);   % Locust number extracted from label
row_sex      = cell(1,  n_rows);   % 'Male' or 'Female'
row_odor     = cell(1,  n_rows);   % hex / bza / lool / ger / cit
row_missing  = false(1, n_rows);   % true if MISSING

for r = 1:n_rows
    parts = strsplit(row_labels{r}, ' | ');
    % eg: 'LN01'
    row_ln_num(r) = str2double(regexp(parts{1}, '\d+', 'match', 'once'));
    % eg: 'April 1, 2026 (Locust 5, Female, LN 8)'
    date_str = parts{2};
    loc_tok  = regexp(date_str, 'Locust\s+(\d+)', 'tokens', 'once');
    if ~isempty(loc_tok)
        row_locust(r) = str2double(loc_tok{1});
    end
    if contains(date_str, 'Female', 'IgnoreCase', true)
        row_sex{r} = 'Female';
    elseif contains(date_str, 'Male', 'IgnoreCase', true)
        row_sex{r} = 'Male';
    else
        row_sex{r} = 'Unknown';
    end
    % eg: odor
    row_odor{r} = strtrim(parts{3});
    % eg: control / control (MISSING)
    row_missing(r) = contains(parts{4}, 'MISSING', 'IgnoreCase', true);
end

% Per-LN summary (first row of each LN block)
ln_locust = row_locust(1:5:end);   % 1 x n_LN
ln_sex    = row_sex(1:5:end);      % 1 x n_LN
ln_ln_num = row_ln_num(1:5:end);   % 1 x n_LN  (LN counter, 1..n_LN)

%  Cluster assignments, by recording date

cluster1_dates = { ...
    'April 1, 2026 (Locust 5, Female, LN 8)'; ...
    'April 1, 2026 (Locust 6, Female LN 9)'; ...
    'April 3, 2026 (Locust 7, Female, LN 10)'; ...
    'March 16, 2026 (Locust 4, Female, LN 7)'; ...
    'April 5, 2026 (Locust 2, Male, LN 2)'; ...
    'April 5, 2026 (Locust 10, Male, LN 15)'; ...
    'April 6, 2026 (Locust 3, Male, LN 3)'; ...
    'March 10, 2026 (Locust 1, Male, LN 1)'; ...
};

% parse date/description string from each LN's first row label
% format: 'LN01 | April 1, 2026 (Locust 5, Female, LN 8) | hex | control'
ln_date_str = cell(1, n_LN);
for k = 1:n_LN
    parts = strsplit(row_labels{(k-1)*5+1}, ' | ');
    ln_date_str{k} = strtrim(parts{2});
end

% assign each LN to cluster 1 or 2
clustering = 2 * ones(n_LN, 1);   % default: 2
for k = 1:n_LN
    for d = 1:numel(cluster1_dates)
        if strcmp(ln_date_str{k}, cluster1_dates{d})
            clustering(k) = 1;
            break
        end
    end
end

% Report any unmatched dates 
fprintf('Cluster 1: %d LNs, Cluster 2: %d LNs\n', sum(clustering==1), sum(clustering==2));

idx_c1 = find(clustering == 1);
idx_c2 = find(clustering == 2);


%  Locust # color palette  (up to 10 locusts)
max_locust = 10;
locust_colors = [
    0.894  0.102  0.110;   % Locust 1  — red
    0.216  0.494  0.722;   % Locust 2  — blue
    0.302  0.686  0.290;   % Locust 3  — green
    0.596  0.306  0.639;   % Locust 4  — purple
    1.000  0.498  0.000;   % Locust 5  — orange
    0.651  0.337  0.157;   % Locust 6  — brown
    0.969  0.506  0.749;   % Locust 7  — pink
    0.600  0.600  0.600;   % Locust 8  — grey
    0.400  0.761  0.647;   % Locust 9  — teal
    1.000  1.000  0.200;   % Locust 10 — yellow
];

get_locust_color = @(loc_num) locust_colors(min(loc_num, max_locust), :);


%  Heatmap parameters
xlim_bins      = [160 400];   % 8-20 s
hm_xticks      = [41 141 241];
hm_xticklabels = {'10','15','20'};

%  per-sex figures
sex_list = {'Female', 'Male'};
fig_nums = [10, 11];

for sx = 1:2
    this_sex = sex_list{sx};

    % LN indices belonging to this sex
    sex_mask_c1 = idx_c1(strcmp(ln_sex(idx_c1), this_sex));
    sex_mask_c2 = idx_c2(strcmp(ln_sex(idx_c2), this_sex));

    if isempty(sex_mask_c1) && isempty(sex_mask_c2)
        fprintf('No %s LNs found, skipping figure.\n', this_sex);
        continue
    end

    % sort each cluster by Locust # then LN counter for consistent ordering
    [~, o1] = sortrows([ln_locust(sex_mask_c1)', ln_ln_num(sex_mask_c1)']);
    [~, o2] = sortrows([ln_locust(sex_mask_c2)', ln_ln_num(sex_mask_c2)']);
    c1_idx  = sex_mask_c1(o1);   % LN indices for cluster 1, this sex
    c2_idx  = sex_mask_c2(o2);

    n_c1_sex = numel(c1_idx);
    n_c2_sex = numel(c2_idx);

    % assemble heatmap matrices, variable rows per LN 
    [mat_c1, blocks_c1] = build_heatmap_matrix(LN_all_data_mean, c1_idx, row_missing, ln_locust);
    [mat_c2, blocks_c2] = build_heatmap_matrix(LN_all_data_mean, c2_idx, row_missing, ln_locust);

    % color limits computed per figure from this sex's data only
    fig_data = [];
    if ~isempty(mat_c1), fig_data = [fig_data; mat_c1(:, xlim_bins(1):xlim_bins(2))]; end
    if ~isempty(mat_c2), fig_data = [fig_data; mat_c2(:, xlim_bins(1):xlim_bins(2))]; end
    clim_min = min(fig_data(:), [], 'omitnan');
    clim_max = max(fig_data(:), [], 'omitnan');

    %% Figure plotting
    fig = figure(fig_nums(sx));
    fig_pos = [10 100 1100 700];
    set(fig, 'Position', fig_pos, 'Color', 'w');

    heatmap_h = 0.72;
    heatmap_w = 0.55 * heatmap_h * (fig_pos(4) / fig_pos(3));
    block_w   = 0.04;
    bottom_y  = 0.10;

    ax_c1_left    = 0.07;
    ax_blk1_left  = ax_c1_left + heatmap_w;
    ax_c2_left    = ax_blk1_left + block_w + 0.07;
    ax_blk2_left  = ax_c2_left + heatmap_w;

    % Cluster 1 heatmap 
    ax1 = axes('Position', [ax_c1_left, bottom_y, heatmap_w, heatmap_h]);
    if ~isempty(mat_c1)
        imagesc(mat_c1(:, xlim_bins(1):xlim_bins(2)))
        clim([clim_min clim_max])
    else
        axis off; text(0.5,0.5,'No data','HorizontalAlignment','center')
    end
    xlabel('Time (s)', 'FontSize',20, 'FontWeight','bold')
    ylabel('LN / Odor', 'FontSize',20, 'FontWeight','bold')
    title(sprintf('Cluster 1, %s', this_sex), 'FontSize',23, 'FontWeight','bold')
    xticks(hm_xticks); xticklabels(hm_xticklabels)
    set(ax1, 'FontSize',19, 'FontWeight','bold')

    % Cluster 1 Locust# sidebar 
    ax_blk1 = axes('Position', [ax_blk1_left, bottom_y, block_w, heatmap_h]);
    draw_locust_sidebar(ax_blk1, blocks_c1, get_locust_color);

    % Cluster 2 heatmap 
    ax2 = axes('Position', [ax_c2_left, bottom_y, heatmap_w, heatmap_h]);
    if ~isempty(mat_c2)
        imagesc(mat_c2(:, xlim_bins(1):xlim_bins(2)))
        clim([clim_min clim_max])
    else
        axis off; text(0.5,0.5,'No data','HorizontalAlignment','center')
    end
    xlabel('Time (s)', 'FontSize',20, 'FontWeight','bold')
    ylabel('LN / Odor', 'FontSize',20, 'FontWeight','bold')
    title(sprintf('Cluster 2, %s', this_sex), 'FontSize',23, 'FontWeight','bold')
    xticks(hm_xticks); xticklabels(hm_xticklabels)
    set(ax2, 'FontSize',19, 'FontWeight','bold')

    % Colorbar 
    cb = colorbar(ax2, 'Position', ...
        [ax_blk2_left + block_w + 0.01, bottom_y, 0.018, heatmap_h]);
    cb.Label.String     = 'mV';
    cb.FontSize         = 19;
    cb.Label.FontSize   = 20;
    cb.Label.FontWeight = 'bold';

    % Cluster 2 Locust# sidebar 
    ax_blk2 = axes('Position', [ax_blk2_left, bottom_y, block_w, heatmap_h]);
    draw_locust_sidebar(ax_blk2, blocks_c2, get_locust_color);

    % Locust legend (below cluster 1) 
    all_locusts = unique([ln_locust(c1_idx), ln_locust(c2_idx)]);
    axes(ax1);
    patch_h = gobjects(numel(all_locusts), 1);
    for p = 1:numel(all_locusts)
        patch_h(p) = patch(ax1, NaN, NaN, get_locust_color(all_locusts(p)), ...
            'DisplayName', sprintf('Locust %d', all_locusts(p)));
    end
    leg = legend(ax1, patch_h, 'Location','southoutside', ...
        'FontSize',10, 'NumColumns',5, 'Box','on');
    leg.Title.String     = sprintf('%s Locust #', this_sex);
    leg.Title.FontSize   = 11;
    leg.Title.FontWeight = 'bold';

    %
end


%% helper functions
function [mat, blocks] = build_heatmap_matrix(LN_all_data_mean, ln_indices, row_missing, ln_locust)
% blocks(k).n_rows    = number of valid odor rows for LN k
% blocks(k).locust    = locust number
% blocks(k).start_row = first row index in mat for this LN
    mat    = [];
    blocks = struct('n_rows', {}, 'locust', {}, 'ln_num', {}, 'start_row', {});
    current_row = 0;
    for k = 1:numel(ln_indices)
        ln_idx  = ln_indices(k);
        rows    = (ln_idx-1)*5+1 : (ln_idx-1)*5+5;
        keep    = ~row_missing(rows);
        sub     = LN_all_data_mean(rows(keep), :);
        n_valid = sum(keep);
        if n_valid == 0
            continue   % skip LN with no odors at all
        end
        blocks(end+1).n_rows    = n_valid;
        blocks(end).locust      = ln_locust(ln_idx);
        blocks(end).ln_idx      = ln_idx;
        blocks(end).start_row   = current_row + 1;
        current_row             = current_row + n_valid;
        mat = [mat; sub];
    end
end

function draw_locust_sidebar(ax, blocks, get_locust_color)
% blocks is the struct array from build_heatmap_matrix.
% locust numbers must be set by the caller 
    if isempty(blocks)
        set(ax, 'Visible','off'); return
    end
    total_rows = blocks(end).start_row + blocks(end).n_rows - 1;
    hold(ax, 'on')
    for k = 1:numel(blocks)
        r1  = blocks(k).start_row;
        r2  = r1 + blocks(k).n_rows - 1;
        loc = blocks(k).locust;
        if loc == 0
            fc  = [0.8 0.8 0.8];
            lbl = '?';
        else
            fc  = get_locust_color(loc);
            lbl = sprintf('%d', loc);
        end
        fill(ax, [0 1 1 0], ...
            [r1-0.5, r1-0.5, r2+0.5, r2+0.5], ...
            fc, 'EdgeColor','k', 'LineWidth',0.8)
        text(ax, 0.5, (r1+r2)/2, lbl, ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'FontSize',16, 'FontWeight','bold', 'Color','w')
    end
    set(ax, 'YLim',[0.5, total_rows+0.5], 'YDir','reverse', ...
        'XTick',[], 'YTick',[], 'Box','off', 'XColor','none', 'YColor','none')
end