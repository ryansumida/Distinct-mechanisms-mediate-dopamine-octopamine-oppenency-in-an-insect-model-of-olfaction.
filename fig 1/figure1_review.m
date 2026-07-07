close all
clear all; clc;

%%  Figure 1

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

% combined control matrix (oct + dop)
together = [LN_all_data_mean_oct; LN_all_data_mean_dop];
control  = together(1:2:end, :);

% source labels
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

%  fixed LN # assignments by date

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

% clustering
CLUSTER_MODE = 'hexanol';   % 'hexanol' or 'all_mean' to compare

switch CLUSTER_MODE
    case 'hexanol'
        cluster_input = control(1:5:end, 200:280);
        fprintf('Clustering on: hexanol response only\n');

    case 'all_mean'
        n_LN_tmp      = size(control,1) / 5;
        cluster_input = zeros(n_LN_tmp, length(200:280));
        for kk = 1:n_LN_tmp
            rows_kk = (kk-1)*5+1 : (kk-1)*5+5;
            cluster_input(kk,:) = mean(control(rows_kk, 200:280), 1);
        end
        fprintf('Clustering on: mean across all 5 odors\n');
end

c = linkage(cluster_input, 'complete', 'correlation');
clustering = cluster(c, 2);

% decide which cluster is "Cluster 1", use the one with LN#1
ln1_idx   = find(ln_number == 1, 1);
raw_c1_id = clustering(ln1_idx);
raw_c2_id = 3 - raw_c1_id;

idx_c1_raw = find(clustering == raw_c1_id);
idx_c2_raw = find(clustering == raw_c2_id);

% get dendrogram leaf order
[~, ~, outperm] = dendrogram(c, n_LN);
close(gcf);

% cluster ordering: fixed-LN# first (sorted), then unassigned in dendro order
n_fixed = nnz(ln_number);  % how many LNs have a fixed number (based on raw trace plots)

assigned_mask_c1 = ln_number(idx_c1_raw) > 0;
fixed_c1   = idx_c1_raw(assigned_mask_c1);
unfixed_c1 = idx_c1_raw(~assigned_mask_c1);

assigned_mask_c2 = ln_number(idx_c2_raw) > 0;
fixed_c2   = idx_c2_raw(assigned_mask_c2);
unfixed_c2 = idx_c2_raw(~assigned_mask_c2);

% sort fixed LNs in each cluster by their assigned LN#
[~, ord_fixed_c1] = sort(ln_number(fixed_c1));
fixed_c1_sorted   = fixed_c1(ord_fixed_c1);

[~, ord_fixed_c2] = sort(ln_number(fixed_c2));
fixed_c2_sorted   = fixed_c2(ord_fixed_c2);

% sort unfixed LNs in each cluster by their dendrogram leaf position
[~, ord_unfix_c1] = ismember(unfixed_c1, outperm);
[~, idx_sort_c1]  = sort(ord_unfix_c1);
unfixed_c1_sorted = unfixed_c1(idx_sort_c1);

[~, ord_unfix_c2] = ismember(unfixed_c2, outperm);
[~, idx_sort_c2]  = sort(ord_unfix_c2);
unfixed_c2_sorted = unfixed_c2(idx_sort_c2);

% final cluster order: fixed first, then unfixed
c1_ordered = [fixed_c1_sorted(:)', unfixed_c1_sorted(:)'];
c2_ordered = [fixed_c2_sorted(:)', unfixed_c2_sorted(:)'];

% autto assign LN#s to the previously unassigned LNs
next_ln = max(ln_number) + 1;
for k = 1:length(unfixed_c1_sorted)
    ln_number(unfixed_c1_sorted(k)) = next_ln;
    next_ln = next_ln + 1;
end
for k = 1:length(unfixed_c2_sorted)
    ln_number(unfixed_c2_sorted(k)) = next_ln;
    next_ln = next_ln + 1;
end

% reorder control matrix
reorder_ln   = [c1_ordered, c2_ordered];
reorder_rows = [];
for k = 1:length(reorder_ln)
    orig = reorder_ln(k);
    reorder_rows = [reorder_rows, (orig-1)*5+1 : (orig-1)*5+5];
end
control_sorted = control(reorder_rows, :);

% rreconstruct per-cluster matrices
n_c1 = length(c1_ordered);
n_c2 = length(c2_ordered);

l = control_sorted(1 : n_c1*5, :);
m = control_sorted(n_c1*5+1 : end, :);

lm = zeros(n_c1, 799);
ml = zeros(n_c2, 799);
for i = 1:n_c1
    lm(i,:) = mean(l((i-1)*5+1:(i-1)*5+5, :), 1);
end
for j = 1:n_c2
    ml(j,:) = mean(m((j-1)*5+1:(j-1)*5+5, :), 1);
end

% LN# vectors for each cluster (in plotted order, top -> bottom)
ln_nums_c1 = ln_number(c1_ordered);
ln_nums_c2 = ln_number(c2_ordered);

% LN# to recording date (from the clustering)
all_idx   = [c1_ordered, c2_ordered];
all_lnnum = ln_number(all_idx);
all_clust = [ones(1, n_c1), 2*ones(1, n_c2)];
all_dates = ln_display(all_idx);

[~, ord] = sort(all_lnnum);

LN_date_table = table(all_lnnum(ord)', all_clust(ord)', string(all_dates(ord))', ...
    'VariableNames', {'LN', 'Cluster', 'RecordingDate'});
disp(LN_date_table)
% writetable(LN_date_table, 'LN_date_lookup.csv');   % uncomment to save a CSV

% colors: assign one color per LN#, indexed by LN# (1..n_LN)
cmap_lookup = zeros(n_LN, 3);

if ~isempty(ln_nums_c1)
    if numel(ln_nums_c1) == 1
        cmap_lookup(ln_nums_c1,:) = [0.85 0.05 0.05];
    else
        ramp1 = interp1([1; numel(ln_nums_c1)], ...
                        [0.85 0.05 0.05; 0.05 0.70 0.05], ...
                        (1:numel(ln_nums_c1))', 'linear');
        for k = 1:numel(ln_nums_c1)
            cmap_lookup(ln_nums_c1(k), :) = ramp1(k, :);
        end
    end
end

if ~isempty(ln_nums_c2)
    if numel(ln_nums_c2) == 1
        cmap_lookup(ln_nums_c2,:) = [0.95 0.90 0.05];
    else
        ramp2 = interp1([1; numel(ln_nums_c2)], ...
                        [0.95 0.90 0.05; 0.05 0.15 0.80], ...
                        (1:numel(ln_nums_c2))', 'linear');
        for k = 1:numel(ln_nums_c2)
            cmap_lookup(ln_nums_c2(k), :) = ramp2(k, :);
        end
    end
end

% heatmap window: 8 s to 20 s (bins 160..400)
xlim_bins = [160 400];

odor_names  = {'Hexanol','Benzaldehyde','Linalool','Geraniol','Citral'};
odor_colors = {'#a1d99b','#9ecae1','#fc9272','#bcbddc','#feb24c'};

%% Figure 1, Dendrogram
c_sorted = linkage(control_sorted(1:5:end, 200:280), 'complete', 'correlation');

set(figure(1), 'Position', [10 400 800 400])
[~, ~, outperm2] = dendrogram(c_sorted, n_LN, 'ColorThreshold', 'default');

% all dendrogram lines
hLines = findobj(gca, 'Type', 'Line');
set(hLines, 'LineWidth', 2.5);

%title('Hierarchical Clustering of LN Response Profiles', 'FontSize', 15, 'FontWeight', 'bold')
ylabel('Distance (a.u.)', 'FontSize', 13)
xlabel('LN #', 'FontSize', 13)
ax_dend = gca;
ax_dend.XTick = 1:n_LN;

% x-tick labels: convert each leaf to its LN#
ln_nums_sorted = [ln_nums_c1, ln_nums_c2];
ax_dend.XTickLabel = arrayfun(@(x) sprintf('%d', ln_nums_sorted(x)), ...
                              outperm2, 'UniformOutput', false);
ax_dend.XTickLabelRotation = 45;
ax_dend.FontSize = 12;

%% Figure 2, Odor traces per cluster
set(figure(2), 'Position', [10 400 700 300])
subplot(1,2,1); hold on
for od = 1:5
    plot(mean(l(od:5:end,:)), 'LineWidth',1.2, 'Color',odor_colors{od}, 'DisplayName',odor_names{od})
end
plot(mean(l), 'LineWidth',2, 'Color','k', 'DisplayName','Mean')
xlabel('Time (s)'); ylabel('mean Voltage (mV)'); title('Cluster 1')
legend('Location','northeast','FontSize',7)
xlim([120 480]); xticks([120 200 280 480]); xticklabels({'6','10','14','24'})

subplot(1,2,2); hold on
for od = 1:5
    plot(mean(m(od:5:end,:)), 'LineWidth',1.2, 'Color',odor_colors{od}, 'DisplayName',odor_names{od})
end
plot(mean(m), 'LineWidth',2, 'Color','k', 'DisplayName','Mean')
xlabel('Time (s)'); ylabel('mean Voltage (mV)'); title('Cluster 2')
legend('Location','northeast','FontSize',7)
xlim([120 480]); xticks([120 200 280 480]); xticklabels({'6','10','14','24'})

%% Figure 3, Heatmaps with sidebar (labeled LN# blocks)
clim_min = min(min(l(:, xlim_bins(1):xlim_bins(2)), [], 'all'), ...
               min(m(:, xlim_bins(1):xlim_bins(2)), [], 'all'));
clim_max = max(max(l(:, xlim_bins(1):xlim_bins(2)), [], 'all'), ...
               max(m(:, xlim_bins(1):xlim_bins(2)), [], 'all'));

fig2 = figure(3);
fig2_pos = [10 400 1000 600];
set(fig2, 'Position', fig2_pos)

sidebar_w = 0.0375;
heatmap_h = 0.52;
heatmap_w = 0.55 * heatmap_h * (fig2_pos(4) / fig2_pos(3));
bottom_y  = 0.38;

hm_xticks      = [41 141 241];   % 10, 15, 20 s (column 1 = 8 s)
hm_xticklabels = {'10','15','20'};

% Cluster 1
ax1 = axes('Position', [0.07, bottom_y, heatmap_w, heatmap_h]);
imagesc(l(:, xlim_bins(1):xlim_bins(2)))
clim([clim_min clim_max])
xlabel('Time (s)', 'FontSize', 13)
ylabel('LN / Odor Combinations', 'FontSize', 13)
title('Cluster 1', 'FontSize', 14, 'FontWeight', 'bold')
xticks(hm_xticks); xticklabels(hm_xticklabels)
set(ax1, 'FontSize', 12)

ax_side1 = axes('Position', [0.07+heatmap_w, bottom_y, sidebar_w, heatmap_h]);
hold(ax_side1, 'on')
for i = 1:n_c1
    rows   = (i-1)*5+1 : i*5;
    ln_num = ln_nums_c1(i);
    fill(ax_side1, [0 1 1 0], ...
        [min(rows)-0.5 min(rows)-0.5 max(rows)+0.5 max(rows)+0.5], ...
        [1 1 1], 'EdgeColor', 'k', 'LineWidth', 0.8)
    text(ax_side1, 0.5, mean(rows), sprintf('LN %d', ln_num), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontSize',9,'Color','k')
end
set(ax_side1, 'YLim',[0.5, n_c1*5+0.5], 'YDir','reverse', ...
    'XTick',[], 'YTick',[], 'Box','off', 'XColor','none')

% Cluster 2
ax2_left = 0.07 + heatmap_w + sidebar_w + 0.07;
ax2 = axes('Position', [ax2_left, bottom_y, heatmap_w, heatmap_h]);
imagesc(m(:, xlim_bins(1):xlim_bins(2)))
clim([clim_min clim_max])
xlabel('Time (s)', 'FontSize', 13)
ylabel('LN / Odor Combinations', 'FontSize', 13)
title('Cluster 2', 'FontSize', 14, 'FontWeight', 'bold')
xticks(hm_xticks); xticklabels(hm_xticklabels)
set(ax2, 'FontSize', 12)

ax_side2 = axes('Position', [ax2_left+heatmap_w, bottom_y, sidebar_w, heatmap_h]);
hold(ax_side2, 'on')
for j = 1:n_c2
    rows   = (j-1)*5+1 : j*5;
    ln_num = ln_nums_c2(j);
    fill(ax_side2, [0 1 1 0], ...
        [min(rows)-0.5 min(rows)-0.5 max(rows)+0.5 max(rows)+0.5], ...
        [1 1 1], 'EdgeColor', 'k', 'LineWidth', 0.8)
    text(ax_side2, 0.5, mean(rows), sprintf('LN %d', ln_num), ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'FontSize',9,'Color','k')
end
set(ax_side2, 'YLim',[0.5, n_c2*5+0.5], 'YDir','reverse', ...
    'XTick',[], 'YTick',[], 'Box','off', 'XColor','none')

cb2 = colorbar(ax2, 'Position', [ax2_left+heatmap_w+sidebar_w+0.008, bottom_y, 0.015, heatmap_h]);
cb2.Label.String   = 'mV';
cb2.FontSize       = 12;
cb2.Label.FontSize = 13;

set(findall(fig2, '-property', 'FontWeight'), 'FontWeight', 'bold')

%% Figure 4, Correlation matrices
set(figure(4), 'Position', [10 400 700 300])
clim_min4 = min(min(corrcoef([lm; ml]'), [], 'all'), ...
                min(corrcoef([lm(:,200:360); ml(:,200:360)]'), [], 'all'));
clim_max4 = max(max(corrcoef([lm; ml]'), [], 'all'), ...
                max(corrcoef([lm(:,200:360); ml(:,200:360)]'), [], 'all'));

subplot(1,2,1)
imagesc(corrcoef([lm; ml]')); clim([clim_min4 clim_max4])
title('Overall Correlation'); xlabel('LN'); ylabel('LN')
ax3 = gca; ax3.DataAspectRatio = [1 1 1];

subplot(1,2,2)
imagesc(corrcoef([lm(:,200:360); ml(:,200:360)]')); clim([clim_min4 clim_max4])
cb4 = colorbar; cb4.Label.String = 'r';
title('Odor Evoked Response Correlation'); xlabel('LN'); ylabel('LN')
ax4 = gca; ax4.DataAspectRatio = [1 1 1];
ax3.Position(3) = 0.32; ax4.Position(3) = 0.32;
ax3.Position(1) = 0.08; ax4.Position(1) = 0.46;

%% Figure 5, Mean PSTH with SEM
set(figure(5), 'Position', [10 400 500 300])
hold on
mean_lm = mean(lm,1); sem_lm = std(lm,0,1)/sqrt(n_c1);
fill([1:799,fliplr(1:799)],[mean_lm+sem_lm,fliplr(mean_lm-sem_lm)], ...
    [1.0 0.80 0.70],'FaceAlpha',0.4,'EdgeColor','none','HandleVisibility','off')
plot(mean_lm,'LineWidth',2,'Color','#d94701','DisplayName','Cluster 1')
mean_ml = mean(ml,1); sem_ml = std(ml,0,1)/sqrt(n_c2);
fill([1:799,fliplr(1:799)],[mean_ml+sem_ml,fliplr(mean_ml-sem_ml)], ...
    [0.66 0.83 0.90],'FaceAlpha',0.4,'EdgeColor','none','HandleVisibility','off')
plot(mean_ml,'LineWidth',2,'Color','#1c9099','DisplayName','Cluster 2')
xlabel('Time (s)'); ylabel('mean Voltage (mV)'); title('Mean PSTH by Cluster')
legend('Location','northeast','FontSize',8)
xlim([120 480]); xticks([120 200 280 480]); xticklabels({'6','10','14','24'})

%% Figure 6, Within-LN correlation between the 5 responses, by cluster
corr_bins = [200 360];   % odor-evoked window only (10-14 s)

corr_c1 = [];
for i = 1:n_c1
    rows = (i-1)*5+1 : i*5;
    R    = corrcoef(l(rows, corr_bins(1):corr_bins(2))');  
    corr_c1 = [corr_c1; R(triu(true(5),1))];                %10 unique pairwise r
end

corr_c2 = [];
for j = 1:n_c2
    rows = (j-1)*5+1 : j*5;
    R    = corrcoef(m(rows, corr_bins(1):corr_bins(2))');
    corr_c2 = [corr_c2; R(triu(true(5),1))];
end

set(figure(6), 'Position', [10 400 850 350], 'Color', 'w')
edges = -1:0.1:1;

subplot(1,2,1)
histogram(corr_c1, edges, 'FaceColor', '#d94701', 'EdgeColor', 'w')
xlabel('Pairwise correlation (r)'); ylabel('Count'); xlim([-1 1])
title(sprintf('Cluster 1  (n = %d LNs, %d pairs)', n_c1, numel(corr_c1)))
box off

subplot(1,2,2)
histogram(corr_c2, edges, 'FaceColor', '#1c9099', 'EdgeColor', 'w')
xlabel('Pairwise correlation (r)'); ylabel('Count'); xlim([-1 1])
title(sprintf('Cluster 2  (n = %d LNs, %d pairs)', n_c2, numel(corr_c2)))
box off

%sgtitle('Within-LN correlation across the 5 responses', 'FontWeight', 'bold')

%% Figure 7, Mean PSTH with SEM: full trial (40s) 
set(figure(7), 'Position', [10 400 500 350])
 
mean_lm = mean(lm,1); sem_lm = std(lm,0,1)/sqrt(n_c1);
mean_ml = mean(ml,1); sem_ml = std(ml,0,1)/sqrt(n_c2);
 
hold on;
fill([1:799,fliplr(1:799)],[mean_lm+sem_lm,fliplr(mean_lm-sem_lm)], ...
    [1.0 0.80 0.70],'FaceAlpha',0.4,'EdgeColor','none','HandleVisibility','off')
plot(mean_lm,'LineWidth',2,'Color','#d94701','DisplayName','Cluster 1')
fill([1:799,fliplr(1:799)],[mean_ml+sem_ml,fliplr(mean_ml-sem_ml)], ...
    [0.66 0.83 0.90],'FaceAlpha',0.4,'EdgeColor','none','HandleVisibility','off')
plot(mean_ml,'LineWidth',2,'Color','#1c9099','DisplayName','Cluster 2')
xlabel('Time (s)'); ylabel('mean Voltage (mV)'); title('Mean PSTH by Cluster (full trial)')
legend('Location','northeast','FontSize',8)
xlim([1 799]); xticks([1 200 280 799]); xticklabels({'0','10','14','40'})
 
%% Figure 8, Mean PSTH with SEM: zoomed (8-16 s)
set(figure(8), 'Position', [10 400 500 350])
hold on;
fill([1:799,fliplr(1:799)],[mean_lm+sem_lm,fliplr(mean_lm-sem_lm)], ...
    [1.0 0.80 0.70],'FaceAlpha',0.4,'EdgeColor','none','HandleVisibility','off')
plot(mean_lm,'LineWidth',2,'Color','#d94701','DisplayName','Cluster 1')
fill([1:799,fliplr(1:799)],[mean_ml+sem_ml,fliplr(mean_ml-sem_ml)], ...
    [0.66 0.83 0.90],'FaceAlpha',0.4,'EdgeColor','none','HandleVisibility','off')
plot(mean_ml,'LineWidth',2,'Color','#1c9099','DisplayName','Cluster 2')
xlabel('Time (s)'); ylabel('mean Voltage (mV)'); title('Mean PSTH by Cluster (8-16 s)')
legend('Location','northeast','FontSize',8)
xlim([160 320]); xticks([160 200 280 320]); xticklabels({'8','10','14','16'})
xlim(xlim_bins); xticks([120 200 280 480]); xticklabels({'6','10','14','24'})