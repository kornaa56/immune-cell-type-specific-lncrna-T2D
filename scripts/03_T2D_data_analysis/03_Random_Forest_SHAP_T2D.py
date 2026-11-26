# Random Forest classification of T2D vs normal pseudobulk samples and assessment of marker lncRNA
# expression importance for T2D prediction:
#   1. Load pseudobulk metadata and normalized lncRNA expression; attach cell type, disease, donor, batch
#   2. Split donors 80/20 into train/test ensuring no donor/batch overlap
#   3. One-hot encode cell type; drop highly correlated lncRNAs as features
#   4. Feature selection with Boruta (RF)
#   5. Tune RF hyperparameters (max_depth, min_samples_split, min_samples_leaf) via GroupKFold(5) on batch
#   6. Train final RF model
#   7. Evaluate: ROC/AUC (train/test), classification report, accuracy per cell type and per donor
#   8. Assess importance of marker lncRNA expression for T2D prediction using:
#      a. Gini importance and permutation importance (train/test)
#      b. SHAP values — global mean|SHAP| ranking, beeswarm/dependence plots, per-cell-type mean|SHAP| heatmap

# 1. Load libraries and create folders
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import random as random
import re
from boruta import BorutaPy
import os
import shap # 0.47.2


from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import OneHotEncoder
from sklearn.model_selection import GroupKFold
from sklearn.model_selection import GridSearchCV
from sklearn.metrics import classification_report, make_scorer, roc_auc_score, balanced_accuracy_score, precision_score, recall_score, f1_score,  roc_curve, auc
from sklearn.inspection import permutation_importance

directory = "T2D_dataset/RF"

os.makedirs(directory, exist_ok=True)

# 2. Load and preprocessing data
metadata = pd.read_csv('T2D_dataset/Data/Pseudobulk/pseudo_data_20_metadata.csv')
data = pd.read_csv('T2D_dataset/Data/Pseudobulk/pseudo_data_norm_20_filt_lnc.csv')

data = data.rename(columns={"Unnamed: 0": "sample_name"})
data['cell_type'] = metadata.Annotation_Level3
data['disease'] = metadata.disease
data['donor_id'] = metadata.donor_id
data['disease'] = data['disease'].map({'T2D': 1, 'normal': 0})
data['batch'] = metadata.batch

# 3. Get train and test subsets (80% - train, 20% - test)
train_size_t2d_target = 27
train_size_norm_target = 34

batch_t2d = data.loc[data["disease"] == 1, "batch"].drop_duplicates().to_list()
batch_norm = data.loc[data["disease"] == 0, "batch"].drop_duplicates().to_list()
unique_donors = data[['donor_id', 'batch']].drop_duplicates()
batch_sizes = unique_donors.groupby('batch').size().sort_values(ascending=False)

train_donors = []
test_donors = []
cur_size_t2d=0
cur_size_norm=0
for batch, size in batch_sizes.items():
    batch_donors = unique_donors[unique_donors['batch'] == batch]['donor_id'].tolist()
    if batch in batch_t2d:
        if (cur_size_t2d + size) <= train_size_t2d_target:
            cur_size_t2d += size
            train_donors.extend(batch_donors)
        else:
            test_donors.extend(batch_donors)
    else:
         if (cur_size_norm + size) <= train_size_norm_target:
            cur_size_norm += size
            train_donors.extend(batch_donors)
         else:
            test_donors.extend(batch_donors)

print(f"Donors from train: {len(train_donors)} ({len(train_donors)/len(unique_donors)*100:.1f}%)")
print(f"Donors from test: {len(test_donors)} ({len(test_donors)/len(unique_donors)*100:.1f}%)")


train_mask = data['donor_id'].isin(train_donors)
test_mask = data['donor_id'].isin(test_donors)
data_train = data[train_mask]
data_test = data[test_mask]

if not set(data_train.donor_id).isdisjoint(set(data_test.donor_id)):
    print("There are overlapping donors between the train and test datasets")
else:
    print("There are no overlapping donors between the train and test datasets")

if not set(data_train.batch).isdisjoint(set(data_test.batch)):
    print("There are overlapping batches between the train and test datasets")
else:
    print("There are no overlapping batches between the train and test datasets")

batch_train =  np.array(data_train['batch'])
batch_test =  np.array(data_test['batch'])
# Separate labels and features
X_train =  data_train.drop(columns=['sample_name', 'disease', "donor_id", "batch"])
y_train = np.array(data_train["disease"])
donors_train = np.array(data_train['donor_id'])

X_test = data_test.drop(columns=['sample_name', 'disease', "donor_id", "batch"])
y_test = np.array(data_test["disease"])
donors_test = np.array(data_test['donor_id'])

print(f"Shape of X_train before ohe: {X_train.shape}")

print(f"Shape of X_test before ohe: {X_test.shape}")

# Coding cell type and add to X_train
encoder = OneHotEncoder(sparse_output=False)
encoded_cell_type = encoder.fit_transform(X_train[['cell_type']])
encoded_df = pd.DataFrame(
    encoded_cell_type,
    columns=encoder.get_feature_names_out(['cell_type']),
    index=X_train.index
)
X_train = pd.concat([X_train.drop('cell_type', axis=1), encoded_df], axis=1)

# 4. Feature selection

# Exclude high correlated features to improve Boruta results
lncRNA = [x for x in X_train.columns.to_list() if  not re.match("cell_type_*", x)]
corr_matrix = X_train[lncRNA].corr(method="spearman").values
features = X_train[lncRNA].columns

idx = np.where(np.triu(corr_matrix, k=1) >= 0.7)

high_corr_pairs = []
for i, j in zip(idx[0], idx[1]):
    high_corr_pairs.append({
        'feature1': features[i],
        'feature2': features[j],
        'correlation': corr_matrix[i, j]
    })

high_corr_df = pd.DataFrame(high_corr_pairs).sort_values('correlation', ascending=False)
high_corr_df.to_csv("feature_corr_df.csv")

feature1 = high_corr_df.feature1
feature2 = high_corr_df.feature2
pairs = [(f1, f2) for f1, f2 in zip(feature1, feature2)]

fig, axes = plt.subplots(5, 3, figsize=(15, 25))
axes_flat = axes.flatten()

for i, (f1, f2) in enumerate(pairs):
    ax = axes_flat[i]
    ax.scatter(np.log1p(X_train[f1]), np.log1p(X_train[f2]), alpha=0.5)
    ax.set_xlabel(f1)
    ax.set_ylabel(f2)
    ax.set_title(f'{f1} vs {f2}')

plt.tight_layout()
plt.savefig("features_cor.pdf")
plt.close()

# Exclude highly correlated features (Spearman |r| ≥ 0.7) based on features_cor.pdf
exclude_lncRNA = ["SNHG8", "SNHG29", "SNHG32", "SNHG1", "PCED1B-AS1", "MIR23AHG"]
X_train =  X_train.drop(columns=exclude_lncRNA)

# Use Boruta
boruta_rf = RandomForestClassifier(
    n_estimators=500,
    max_depth=5,
    min_samples_split=5,
    min_samples_leaf=3,
    random_state=42)

boruta = BorutaPy(
    estimator=boruta_rf,
    n_estimators='auto',
    perc=100,
    two_step=True)
boruta.fit(X_train.values, y_train)

sel_mask = boruta.support_
weak_mask = boruta.support_weak_
rejected_mask = ~(sel_mask | weak_mask)
sel_feat = X_train.columns[sel_mask]
print(f"Selected features: {sel_feat}")
print(f"Weak features: {X_train.columns[weak_mask]}")
print(f"Rejected features: {X_train.columns[rejected_mask]}")

X_train= X_train.loc[:, sel_feat]
print(f"Number of features after selection: {X_train.shape[1]}")

# 5. Tune RF hyperparameters via GroupKFold (by batch)

gkf = GroupKFold(n_splits=5)

for i, (train_index, test_index) in enumerate(gkf.split(X_train, y_train, batch_train)):
    t2d_train = y_train[train_index].sum()
    t2d_test = y_train[test_index].sum()

    print(f"Fold {i}:")
    print(f"  Train: sum_t2d={ t2d_train}, sum_healthy= {len(y_train[train_index]) - t2d_train }")
    print(f"  Test:  sum_t2d={ t2d_test}, sum_healthy = {(len(y_train[test_index]) - t2d_test)}")

gkf_iter = list(gkf.split(X_train, y_train, batch_train))

rf = RandomForestClassifier(random_state=42, n_estimators = 700)

grid = {
    'max_depth': [ 5, 6, 8, 10],
    'min_samples_split': [2, 5, 10],
    'min_samples_leaf': [ 2, 5, 10],
}
score = {
    'auc': make_scorer(roc_auc_score),
    'balanced_accuracy': make_scorer(balanced_accuracy_score),
    'precision': make_scorer(precision_score),
    'recall': make_scorer(recall_score),
    'f1': make_scorer(f1_score)
}

grid_search = GridSearchCV(
    estimator = rf,
    param_grid = grid,
    scoring = score,
    cv = gkf_iter,
    refit = "auc",
    return_train_score=True,
    verbose = 3)

grid_search.fit(X_train, y_train)
grid_results = pd.DataFrame(grid_search.cv_results_)

col = ['param_max_depth', 'param_min_samples_leaf', 'param_min_samples_split',
        'mean_train_auc', 'mean_test_auc', 'std_test_auc', 'mean_train_f1', 
        'mean_test_f1', 'std_test_f1', 'mean_test_precision', 'mean_test_recall']
filt_grid_res = grid_results[(grid_results["mean_train_auc"] < 0.99)]
top10_auc = filt_grid_res.sort_values('mean_test_auc', ascending=False).head(10)
print('The best hypoparameters')
print(top10_auc[col])

# 6. Train the model
rf_tuned = RandomForestClassifier(random_state=42,
                                  n_estimators = 700,
                                  max_depth = 8,
                                  min_samples_leaf = 10,
                                  min_samples_split = 5)
rf_tuned.fit(X_train, y_train)

# 7. Test and evaluate the model
y_train_pred = rf_tuned.predict_proba(X_train)[:, 1]
y_test_pred= rf_tuned.predict_proba(X_test)[:, 1]

fpr_train, tpr_train, _ = roc_curve(y_train, y_train_pred)
fpr_test, tpr_test, _ = roc_curve(y_test, y_test_pred)

auc_train = auc(fpr_train, tpr_train)
auc_test = auc(fpr_test, tpr_test)

plt.figure(figsize=(8, 6))
plt.plot(fpr_train, tpr_train, label=f'Train (AUC = {auc_train:.3f})')
plt.plot(fpr_test, tpr_test, label=f'Test (AUC = {auc_test:.3f})', color='darkorange')
plt.plot([0, 1], [0, 1], 'k--', label='Random')
plt.xlabel('False Positive Rate')
plt.ylabel('True Positive Rate')
plt.title('ROC Curve: Train and Test', fontsize=14, fontweight='bold')
plt.legend(loc='lower right')
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('auc_plot.png', dpi=300, bbox_inches='tight')
plt.close()

# Check precision, recall, f1-score
y_test_binary_pred = (y_test_pred >= 0.5).astype(int)
print(classification_report(y_test, y_test_binary_pred))

# Check accuracy across cell types
data2 = {'type' : data_test["cell_type"].to_list(),
        'predictions': y_test_binary_pred,
        'true_labels': y_test}
df2 = pd.DataFrame(data2)
df2['correct'] = (df2['predictions'] == df2['true_labels']).astype(int)
acc_type = df2.groupby('type')['correct'].agg(['mean', 'count']).reset_index()
acc_type.columns = ['type', 'accuracy', 'n_samples']
acc_type.sort_values(by='accuracy', ascending=False).to_csv('T2D_dataset/RF/accuracy_df_types.csv')

# Check accuracy across donors
data= {'batch' : batch_test,
        'donors':donors_test,
        'predictions': y_test_binary_pred,
        'true_labels': y_test}
df = pd.DataFrame(data)
df['correct'] = (df['predictions'] == df['true_labels']).astype(int)
acc_donor = df.groupby(['batch', 'donors'])['correct'].agg(['mean', 'count']).reset_index()
acc_donor.columns = ['batch', 'donors', 'accuracy', 'n_samples']
acc_donor.to_csv('T2D_dataset/RF/accuracy_df_donors.csv')

# Plot features Gini Importances
importances = pd.Series(rf_tuned.feature_importances_, index=X_train.columns)
tree_importance_sorted_idx = np.argsort(rf_tuned.feature_importances_)
fig, ax = plt.subplots(figsize=(10, 8))
bars = importances.sort_values().plot.barh(ax=ax)
ax.set_xlabel('Gini Importance', fontsize= 18)
ax.set_ylabel('Features', fontsize= 18)
ax.tick_params(axis='both', labelsize=16)
max_importance = importances.max()
ax.set_xticks(np.arange(0, max_importance + 0.065, 0.05))
ax.bar_label(bars.containers[0], fmt='%.2f', padding=0.5, fontsize=12.5)
fig.savefig('T2D_dataset/RF/gini_importances.png', dpi=300, bbox_inches='tight', facecolor='white')
plt.close(fig)

# Plot features Permutation Importances
result_train = permutation_importance(rf_tuned, X_train, y_train, n_repeats=50, random_state=42)
perm_sorted_idx_train = result_train.importances_mean.argsort()

result_test = permutation_importance(rf_tuned, X_test, y_test, n_repeats=50, random_state=42)
perm_sorted_idx_test = result_test.importances_mean.argsort()

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 8))
ax1.boxplot(result_train.importances[perm_sorted_idx_train].T, vert=False, labels=X_train.columns[perm_sorted_idx_train])
ax1.set_xlabel("Permutation importances (train set)")
ax2.boxplot(result_test.importances[perm_sorted_idx_test].T, vert=False, labels=X_test.columns[perm_sorted_idx_test])
ax2.set_xlabel("Permutation importances (test set)")
fig.tight_layout()
fig.savefig('T2D_dataset/RF/perm_importances_eng.png', dpi=300, bbox_inches='tight', facecolor='white')
plt.close(fig)

# 8. SHAP
# Get SHAP values for features using test dataset
explainer = shap.TreeExplainer(
    rf_tuned,
    feature_perturbation="tree_path_dependent"
)

explanation =explainer(X_test)
shap_values = explainer.shap_values(X_test)
shap_values_class1 = shap_values[:, :, 1]


# Plot Top 10 most important features according to SHAP
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8))

# Bar plot
shap.plots.bar(explanation[:, :, 1], max_display=11, show=False, ax=ax1)
ax1.set_title('A', loc='left', fontsize=16, fontweight='bold',  x=-0.2)
for bar in ax1.patches:
    bar.set_facecolor('darkblue')
    bar.set_edgecolor('navy')
    bar.set_linewidth(1.5)

# Summary plot
shap.plots.beeswarm(
    explanation[:, :, 1],
    show=False, max_display=11, color=plt.get_cmap("viridis"), ax=ax2, plot_size=None
)
ax2.set_title('B', loc='left', fontsize=16, fontweight='bold',  x=-0.2)

fig.suptitle("Top 10 most important features according to SHAP", fontsize=18, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig('shap_combined.png', dpi=400, bbox_inches='tight')
plt.close()

# Heatmap with mean |SHAP| across cell types
mean_shap = np.abs(shap_values_class1).mean(axis=0)
top_features = X_test.columns[np.argsort(mean_shap)[::-1][:10]]

importance_matrix = []
for cell_type in data_test['cell_type'].unique():
    mask = data_test['cell_type'] == cell_type
    shap_type = np.abs(shap_values_class1[mask]).mean(axis=0)
    importance_matrix.append(shap_type)

importance_df = pd.DataFrame(importance_matrix,
                             index=data_test['cell_type'].unique(),
                             columns=X_test.columns)
importance_df.index = importance_df.index.str.replace('_', ' ')
importance_df = importance_df[top_features]

plt.figure(figsize=(12, 8))
heatmap = sns.heatmap(importance_df, annot=True, fmt='.2f', cmap='YlOrRd',
             annot_kws={'size': 12})

cbar = heatmap.collections[0].colorbar
cbar.set_label(label ='mean |SHAP value|', fontsize=14)  
cbar.ax.tick_params(labelsize=12)  # размер цифр на color bar

plt.xticks(rotation=45, ha='right', fontsize=11)
plt.yticks(fontsize=12)
plt.title('Feature Importance across cell types (SHAP)', fontsize = 18)
plt.xlabel('Features', fontsize = 16)
plt.ylabel('Cell type', fontsize = 16)
plt.tight_layout()
plt.savefig('shap_importance_by_celltype_eng.png', dpi=300, bbox_inches='tight')
plt.close()

