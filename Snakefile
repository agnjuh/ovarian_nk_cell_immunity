configfile: "config/config.yaml"

shell.executable("/bin/bash")
shell.prefix("set -euo pipefail; ")


SAMPLES = config["dataset"]["samples"]

RAW_DIR = config["dataset"]["raw_dir"]
PROCESSED_DIR = config["dataset"]["processed_dir"]
METADATA_DIR = config["dataset"]["metadata_dir"]

RAW_MATRIX_FILES = expand(
    f"{RAW_DIR}/{{sample}}/matrix.mtx.gz",
    sample=SAMPLES,
)

RAW_BARCODE_FILES = expand(
    f"{RAW_DIR}/{{sample}}/barcodes.tsv.gz",
    sample=SAMPLES,
)

RAW_FEATURE_FILES = expand(
    f"{RAW_DIR}/{{sample}}/features.tsv.gz",
    sample=SAMPLES,
)


include: "workflow/rules/all.smk"
include: "workflow/rules/data_preparation.smk"
include: "workflow/rules/preprocessing.smk"
include: "workflow/rules/integration.smk"
include: "workflow/rules/diagnostics.smk"
include: "workflow/rules/markers.smk"
include: "workflow/rules/annotation.smk"
include: "workflow/rules/annotation_validation.smk"
include: "workflow/rules/lymphoid.smk"
include: "workflow/rules/endometriosis.smk"
include: "workflow/rules/cross_dataset.smk"
