MAJOR_CELL_MARKERS = {
    "T_cells": ["CD3D", "CD3E", "TRAC"],
    "NK_cells": ["NKG7", "GNLY", "KLRD1", "PRF1"],
    "B_cells": ["MS4A1", "CD79A"],
    "Plasma_cells": ["MZB1", "JCHAIN"],
    "Myeloid_cells": ["LYZ", "LST1", "S100A8"],
    "Fibroblasts": ["COL1A1", "COL1A2", "DCN"],
    "Endothelial_cells": ["PECAM1", "VWF"],
    "Epithelial_tumour_cells": ["EPCAM", "KRT8", "KRT18", "MUC16"],
}

NK_GENE_SETS = {
    "cytotoxicity": ["NKG7", "PRF1", "GZMB", "GNLY", "GZMA"],
    "interferon_response": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1"],
    "tissue_residency": ["ITGAE", "CXCR6", "CD69", "XCL1", "XCL2"],
    "inhibitory_receptors": ["KLRC1", "TIGIT", "LAG3", "HAVCR2"],
    "adaptive_nk": ["KLRC2", "FCER1G", "ZBTB16", "PRDM1", "STAT2"],
}
