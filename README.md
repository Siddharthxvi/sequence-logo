# Cis-Regulatory Spacer Sequence Analysis Pipeline

[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A robust, automated Python pipeline designed to analyze and visualize the spatial and sequence conservation of cis-regulatory elements across multiple plant genomes. 

This repository provides tools to transform complex, threshold-filtered genomic alignments into biologically interpretable, publication-ready sequence logos and structural flexibility tracks.

## 🧬 Biological Context & Methodology

Transcription factors (TFs) often bind to DNA in pairs or complexes. The functional interaction between these proteins is heavily influenced by the **spacer region**—the DNA sequence separating their respective binding motifs (e.g., `ACGT` and `AAAG`). 

The spacer region controls two critical aspects of TF cooperation:
1. **Sequence Specificity:** The exact nucleotides present may influence DNA shape or directly interact with the TF complex.
2. **Structural Flexibility:** The physical distance between motifs (measured in base pairs) dictates helical phrasing. Insertions or deletions (indels) in this region indicate structural plasticity.

This pipeline reads aligned motif occurrences across multiple genomes and conservation thresholds. It computes the **Shannon Information Content** (in bits) for nucleotide conservation and evaluates **gap frequencies** to quantify structural flexibility. By isolating specific spacer lengths, the pipeline prevents the mixing of distinct topological configurations, allowing researchers to discover optimal spacing requirements for cooperative TF binding.

## ✨ Features

- **Multi-Crop Analysis:** Automatically detects and processes data for multiple species (e.g., Chickpea, Pigeon pea, Sorghum, Arabidopsis) from a single Excel file.
- **Dual-Panel Visualizations:** Generates comprehensive PDF reports featuring:
  - **Sequence Logos (Top):** Representing nucleotide conservation (Information Content).
  - **Gap Frequency Tracks (Bottom):** Highlighting hotspots for insertions/deletions and structural flexibility.
- **Conservation Threshold Filtering:** Compares structural requirements across different evolutionary constraint tiers (e.g., 50%, 70%, 90% conservation).
- **Summary Analytics:** Automatically produces a global summary heatmap and a consolidated CSV statistics file for quick cross-species and cross-motif comparisons.
- **Robust Error Handling:** Elegantly handles fully gapped columns without failing mathematical transformations.

## 🛠 Prerequisites & Installation

This pipeline requires Python 3.9 or higher. We recommend running the script within a Virtual Environment to avoid dependency conflicts.

```bash
# 1. Clone the repository
git clone https://github.com/yourusername/cis-element-analysis.git
cd cis-element-analysis

# 2. Create and activate a virtual environment
python3 -m venv .venv
source .venv/bin/activate  # On Windows use: .venv\Scripts\activate

# 3. Install dependencies
pip install pandas logomaker matplotlib openpyxl numpy
```

## 🚀 Usage

Ensure your input data is named `conservation.xlsx` and placed in the root directory (or update the `FILE_PATH` configuration variable in the script).

Execute the pipeline:

```bash
python sequence_logo_pipeline.py
```

All generated visualizations and statistics will be saved in the `outputs/` directory.

## 📊 Input Data Format

The pipeline expects an Excel file (`.xlsx`) structured with specific metadata headers indicating the Crop and Conservation Threshold.

- **Section Headers:** Rows containing `Crop : [Name]` and `Threshold = [XX]%`.
- **Column Headers:** The row immediately following the section headers must contain motif pair identifiers (e.g., `ACGT-ACGT`, `ACGT-AAAG`).
- **Data Cells:** Individual cells contain newline-separated sequence alignments containing standard DNA bases (`A`, `C`, `G`, `T`) and gaps (`-`).

*Note: The script dynamically detects motif columns by searching for headers containing a hyphen (`-`).*

## 📈 Understanding the Outputs

The pipeline generates the following files in the `outputs/` directory:

1. **`[crop_name]_sequence_logos.pdf`**: A comprehensive multi-page PDF for each crop.
   - **Pages:** Each page represents a distinct spacer length.
   - **Rows & Columns:** The grid displays motif pairs across columns and conservation thresholds down the rows.
2. **`summary_heatmap.pdf`**: A global visualization aggregating the average information content and gap frequencies across all crops, motifs, and thresholds.
3. **`summary_statistics.csv`**: A raw data file containing sequence counts, average/max information content, and average gap frequencies for downstream statistical analysis.

### Biological Interpretation

- **High Sequence Logo + Low Gap Bar (Rigid & Specific):** The TF complex requires a highly specific spacer sequence at an exact physical distance. Indels are not tolerated.
- **Low Sequence Logo + High Gap Bar (Relaxed & Flexible):** The interaction between the TFs is highly plastic. The complex can likely accommodate DNA looping or varying spatial arrangements.
- **Cross-Threshold Comparison:** Scanning down the PDF rows (from 50% to 90%) reveals the "core" functional architecture by filtering out evolutionary noise.

## 🧮 Mathematical Basis

The Y-axis of the sequence logos represents **Information Content** ($R_i$), measured in bits. This is derived from Shannon Entropy ($H_i$).

1. **Entropy Calculation:**
   $$H_i = - \sum_{b \in \{A,C,G,T\}} p_{b} \log_2(p_{b})$$
   *(Where $p_b$ is the observed frequency of a specific nucleotide at position $i$)*

2. **Maximum Entropy:** For DNA (4 possible states), the maximum uncertainty is:
   $$H_{max} = \log_2(4) = 2 \text{ bits}$$

3. **Information Content:** The final height of the logo stack is the reduction in uncertainty:
   $$R_i = H_{max} - H_i = 2 - H_i$$

A stack height of 2 bits indicates perfect conservation (zero uncertainty), while a height of 0 bits indicates a completely random, non-conserved position.

## 📄 License & Citation

This project is licensed under the MIT License. 

If you utilize this pipeline in an academic publication, please link to this repository and acknowledge the methodology provided herein.
