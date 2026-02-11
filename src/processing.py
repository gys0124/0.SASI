import numpy as np
import scanpy as sc
import seaborn as sns
from scipy.stats import median_abs_deviation
import os

sc.settings.verbosity = 0
sc.settings.set_figure_params(
    dpi=80,
    facecolor="white",
    frameon=False,
)
base_dir = r"D:\Project\xxx"
alcohol_cirrhosis_files = [
    os.path.join(base_dir,"GSM8097071_S1_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097072_S2_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097073_S3_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097074_S4_CB_raw_feature_bc_matrix_filtered.h5"),
]

alcohol_hepatitis_files = [
    os.path.join(base_dir,"GSM8097075_S5_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097076_S6_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097077_S7_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097078_S8_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097079_S9_CB_raw_feature_bc_matrix_filtered.h5"),
]

masld_f0_files = [
    os.path.join(base_dir,"GSM8097087_S19_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097088_S20_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097089_S21_CB_raw_feature_bc_matrix_filtered.h5"),
]

mash_fibrosisF2toF3_files = [
    os.path.join(base_dir,"GSM8097093_S33_CB_raw_feature_bc_matrix_filtered.h5"),
]

mash_fibrosisF3_files = [
    os.path.join(base_dir,"GSM8097094_S35_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097095_S36_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097096_S38_CB_raw_feature_bc_matrix_filtered.h5"),
]

mash_cirrhosis_files = [
    os.path.join(base_dir,"GSM8097083_S15_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097084_S16_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097085_S17_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097086_S18_CB_raw_feature_bc_matrix_filtered.h5"),
]

healthy_files = [
    os.path.join(base_dir,"GSM8097080_S12_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097081_S13_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097082_S14_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097090_S23_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097091_S27_CB_raw_feature_bc_matrix_filtered.h5"),
    os.path.join(base_dir,"GSM8097092_S28_CB_raw_feature_bc_matrix_filtered.h5"),
]

groups = {
    "Alcohol_Cirrhosis": {
        "files": alcohol_cirrhosis_files,
        "etiology": "ALD",
        "fibrosis_stage_clinical": "F4",
    },
    "Alcohol_Hepatitis": {
        "files": alcohol_hepatitis_files,
        "etiology": "ALD",
        "fibrosis_stage_clinical": "Unknown",
    },
    "MASLD_F0": {
        "files": masld_f0_files,
        "etiology": "MASLD",
        "fibrosis_stage_clinical": "F0",
    },
    "MASH_Fibrosis(F2-F3)": {
        "files": mash_fibrosisF2toF3_files,
        "etiology": "MASH",
        "fibrosis_stage_clinical": "F2-F3",
    },
    "MASH_Fibrosis(F3)": {
        "files": mash_fibrosisF3_files,
        "etiology": "MASH",
        "fibrosis_stage_clinical": "F3",
    },
    "MASH_Cirrhosis": {
        "files": mash_cirrhosis_files,
        "etiology": "MASH",
        "fibrosis_stage_clinical": "F4",
    },
    "Healthy": {
        "files": healthy_files,
        "etiology": "Healthy",
        "fibrosis_stage_clinical": "None",
    },
}


def load_one_case(h5_path, etiology, fibrosis_stage_clinical, group_label, case_id):

    adata = sc.read_10x_h5(h5_path)

    adata.var_names_make_unique()

    adata.obs["etiology"] = etiology
    adata.obs["fibrosis_stage_clinical"] = fibrosis_stage_clinical
    adata.obs["group_label"] = group_label
    adata.obs["case_id"] = case_id
    adata.obs["file_name"] = os.path.basename(h5_path)

    return adata


adatas_dict = {}

for group_label, info in groups.items():
    files = info["files"]
    etiology = info["etiology"]
    fibrosis_stage = info["fibrosis_stage_clinical"]

    for i, h5_path in enumerate(files, start=1):
        case_id = f"{group_label}_case{i}"

        ad = load_one_case(
            h5_path=h5_path,
            etiology=etiology,
            fibrosis_stage_clinical=fibrosis_stage,
            group_label=group_label,
            case_id=case_id,
        )

        adatas_dict[case_id] = ad


adata = sc.concat(
    adatas_dict,
    join="outer",
    label="case_id",
)

adata

#****************************************************************************
#***********************02_Filtering low quality cells***********************
# mitochondrial genes
adata.var["mt"] = adata.var_names.str.startswith("MT-")
# ribosomal genes
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
# hemoglobin genes.
adata.var["hb"] = adata.var_names.str.contains("^HB[^(P)]")
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=[20], log1p=True
)
adata
p1 = sns.displot(adata.obs["total_counts"], bins=100, kde=False)
# sc.pl.violin(adata, 'total_counts')
p2 = sc.pl.violin(adata, "pct_counts_mt")
p3 = sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt")

def is_outlier(adata, metric: str, nmads: int):
    M = adata.obs[metric]
    outlier = (M < np.median(M) - nmads * median_abs_deviation(M)) | (
        np.median(M) + nmads * median_abs_deviation(M) < M
    )
    return outlier

adata.obs["outlier"] = (
    is_outlier(adata, "log1p_total_counts", 5)
    | is_outlier(adata, "log1p_n_genes_by_counts", 5)
    | is_outlier(adata, "pct_counts_in_top_20_genes", 5)
)
print(adata.obs["outlier"].value_counts())

adata.obs["mt_outlier"] = is_outlier(adata, "pct_counts_mt", 3) | (adata.obs["pct_counts_mt"] > 8)
print(adata.obs["mt_outlier"].value_counts())

print(f"Total number of cells: {adata.n_obs}")
adata = adata[(~adata.obs["outlier"]) & (~adata.obs["mt_outlier"])].copy()
print(f"Number of cells after filtering of low quality cells: {adata.n_obs}")
p1 = sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt")