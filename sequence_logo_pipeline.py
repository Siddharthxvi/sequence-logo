"""
Sequence Logo Pipeline — Compact Multi-Panel Visualization
===========================================================
Generates one PDF per crop species showing sequence logos and gap frequency
tracks organized by motif pair (columns) × conservation threshold (rows).

Also produces a summary statistics CSV for quick reference.

Excel layout expected:
  - Rows with "Crop : X" and "Threshold = Y%" as section headers
  - Next row has "Chr number", then motif columns (ACGT-ACGT, etc.)
  - Data rows follow with chromosome labels and sequence cells
  - 3 threshold groups per crop (cols 0-5, 6-11, 12-17)
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.backends.backend_pdf import PdfPages
import logomaker
import numpy as np
from collections import Counter, OrderedDict
import os
import warnings

warnings.filterwarnings("ignore", category=UserWarning)

# ==============================
# CONFIG
# ==============================

FILE_PATH = "./conservation.xlsx"
OUTPUT_DIR = "outputs"
MIN_SEQUENCES = 3          # minimum sequences to include a spacer length
REPRESENTATIVE_LENGTHS = None  # set to e.g. [10,15,20] to filter, or None for auto-select

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ==============================
# STEP 1: Parse Excel Structure
# ==============================

def extract_sequences_from_cell(cell):
    """Parse a cell containing newline-separated sequences with gaps."""
    if pd.isna(cell):
        return []
    text = str(cell)
    lines = text.split("\n")
    sequences = []
    for line in lines:
        seq = line.strip().replace(" ", "")
        if len(seq) > 0 and all(c in "ACGT-" for c in seq):
            sequences.append(seq)
    return sequences


def parse_excel(file_path):
    """
    Parse the multi-crop, multi-threshold Excel file into a structured dict.
    
    Returns:
        data[crop][threshold][motif] = {spacer_length: [sequences]}
    """
    df = pd.read_excel(file_path, header=None)
    print(f"\n[INFO] Loaded: {os.path.abspath(file_path)}")
    print(f"[INFO] Shape: {df.shape[0]} rows × {df.shape[1]} columns\n")

    # The 3 threshold column groups (each has: blank, chr, motif1, motif2, motif3, motif4)
    MOTIF_NAMES = ["ACGT-ACGT", "ACGT-AAAG", "AAAG-AAAG", "AAAG-ACGT"]
    THRESHOLD_GROUPS = [
        {"threshold_col": 2, "chr_col": 1, "motif_cols": [2, 3, 4, 5]},
        {"threshold_col": 8, "chr_col": 7, "motif_cols": [8, 9, 10, 11]},
        {"threshold_col": 14, "chr_col": 13, "motif_cols": [14, 15, 16, 17]},
    ]

    data = OrderedDict()

    # Find crop section boundaries
    crop_rows = []
    for i in range(len(df)):
        val = str(df.iloc[i, 1])
        if val.startswith("Crop"):
            crop_name = val.replace("Crop : ", "").replace("Crop: ", "").strip()
            crop_rows.append((i, crop_name))

    # Add sentinel for end
    crop_rows.append((len(df), None))

    for idx in range(len(crop_rows) - 1):
        crop_start, crop_name = crop_rows[idx]
        crop_end = crop_rows[idx + 1][0]
        header_row = crop_start + 1  # the "Chr number" row
        data_start = header_row + 1

        print(f"  📌 {crop_name}: rows {data_start}–{crop_end - 1}")

        if crop_name not in data:
            data[crop_name] = OrderedDict()

        for grp in THRESHOLD_GROUPS:
            # Read threshold value from the metadata row
            thresh_val = str(df.iloc[crop_start, grp["threshold_col"]])
            # Extract the percentage number
            thresh_pct = thresh_val.replace("Threshold", "").replace("=", "").replace("%", "").strip()
            threshold_label = f"{thresh_pct}%"

            if threshold_label not in data[crop_name]:
                data[crop_name][threshold_label] = OrderedDict()

            for motif_idx, motif_col in enumerate(grp["motif_cols"]):
                motif_name = MOTIF_NAMES[motif_idx]

                all_sequences = []
                for row_i in range(data_start, crop_end):
                    # Skip rows that are separators / next crop headers
                    chr_val = df.iloc[row_i, grp["chr_col"]]
                    if pd.isna(chr_val) or "Crop" in str(chr_val) or "Chr number" in str(chr_val):
                        continue

                    cell = df.iloc[row_i, motif_col]
                    seqs = extract_sequences_from_cell(cell)
                    all_sequences.extend(seqs)

                # Group by spacer length
                length_groups = {}
                for seq in all_sequences:
                    length_groups.setdefault(len(seq), []).append(seq)

                data[crop_name][threshold_label][motif_name] = length_groups

    return data


# ==============================
# STEP 2: Compute frequencies
# ==============================

def compute_freq_and_gap(sequences):
    """Compute nucleotide frequency matrix and gap frequency vector."""
    seq_length = len(sequences[0])
    freq_matrix = []
    gap_freq = []

    for i in range(seq_length):
        column = [seq[i] for seq in sequences]
        counter = Counter(column)
        total = len(column)
        gap_count = counter.get('-', 0)
        gap_freq.append(gap_count / total)
        non_gap_total = total - gap_count

        if non_gap_total == 0:
            freq = {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25}
        else:
            freq = {
                'A': counter.get('A', 0) / non_gap_total,
                'C': counter.get('C', 0) / non_gap_total,
                'G': counter.get('G', 0) / non_gap_total,
                'T': counter.get('T', 0) / non_gap_total,
            }
        freq_matrix.append(freq)

    return pd.DataFrame(freq_matrix), gap_freq


def pick_representative_lengths(length_groups):
    """
    Pick all valid spacer lengths that have the minimum number of sequences.
    Returns sorted list of lengths.
    """
    # Filter by minimum sequence count
    valid = {k: v for k, v in length_groups.items()
             if len(v) >= MIN_SEQUENCES and len(set(len(s) for s in v)) == 1}

    if not valid:
        return []

    if REPRESENTATIVE_LENGTHS is not None:
        return sorted([l for l in REPRESENTATIVE_LENGTHS if l in valid])

    return sorted(valid.keys())


# ==============================
# STEP 3: Compact Multi-Panel PDF
# ==============================

MOTIF_COLORS = {
    "ACGT-ACGT": "#2ecc71",
    "ACGT-AAAG": "#3498db",
    "AAAG-AAAG": "#e74c3c",
    "AAAG-ACGT": "#f39c12",
}

THRESHOLD_BG = {
    "50%": "#f0faf0",
    "70%": "#f0f0fa",
    "90%": "#faf0f0",
}


def generate_crop_pdf(crop_name, crop_data, output_dir):
    """
    Generate a single multi-page PDF for one crop.
    
    Layout per page:
      - One page per representative spacer length
      - Grid: rows = thresholds (50/70/90%), columns = motif pairs (4)
      - Each cell: sequence logo (top) + gap bar (bottom)
    """
    thresholds = list(crop_data.keys())
    motifs = ["ACGT-ACGT", "ACGT-AAAG", "AAAG-AAAG", "AAAG-ACGT"]

    # Determine which spacer lengths to display
    # Union of representative lengths across all thresholds × motifs
    all_rep_lengths = set()
    for thresh in thresholds:
        for motif in motifs:
            if motif in crop_data[thresh]:
                lengths = pick_representative_lengths(crop_data[thresh][motif])
                all_rep_lengths.update(lengths)

    all_rep_lengths = sorted(all_rep_lengths)

    if not all_rep_lengths:
        print(f"  ⚠  {crop_name}: No data with ≥{MIN_SEQUENCES} sequences. Skipping.")
        return

    safe_name = crop_name.replace(" ", "_").lower()
    pdf_path = os.path.join(output_dir, f"{safe_name}_sequence_logos.pdf")

    stats_rows = []

    with PdfPages(pdf_path) as pdf:
        for spacer_len in all_rep_lengths:
            n_rows = len(thresholds)
            n_cols = len(motifs)

            fig = plt.figure(figsize=(5 * n_cols, 3.5 * n_rows))
            fig.suptitle(
                f"{crop_name}  —  Spacer Length {spacer_len} nt",
                fontsize=18, fontweight='bold', y=0.98
            )

            # Main grid: each cell gets 2 sub-rows (logo + gap bar)
            outer_gs = gridspec.GridSpec(
                n_rows, n_cols,
                figure=fig,
                hspace=0.5, wspace=0.3,
                top=0.92, bottom=0.05, left=0.06, right=0.97
            )

            for row_idx, thresh in enumerate(thresholds):
                for col_idx, motif in enumerate(motifs):
                    inner_gs = outer_gs[row_idx, col_idx].subgridspec(
                        2, 1, height_ratios=[3, 1], hspace=0.15
                    )
                    ax_logo = fig.add_subplot(inner_gs[0])
                    ax_gap = fig.add_subplot(inner_gs[1])

                    length_groups = crop_data[thresh].get(motif, {})
                    sequences = length_groups.get(spacer_len, [])

                    # Filter to consistent-length sequences
                    if sequences and len(set(len(s) for s in sequences)) != 1:
                        sequences = []

                    if len(sequences) < MIN_SEQUENCES:
                        # Empty cell — no data
                        ax_logo.text(0.5, 0.5, "No data",
                                     ha='center', va='center',
                                     fontsize=10, color='#999',
                                     transform=ax_logo.transAxes)
                        ax_logo.set_xlim(0, 1)
                        ax_logo.set_ylim(0, 1)
                        ax_gap.set_xlim(0, 1)
                        ax_gap.set_ylim(0, 1)
                        for ax in [ax_logo, ax_gap]:
                            ax.set_xticks([])
                            ax.set_yticks([])
                            ax.spines['top'].set_visible(False)
                            ax.spines['right'].set_visible(False)
                    else:
                        freq_df, gap_freq = compute_freq_and_gap(sequences)

                        # Information content
                        info_df = logomaker.transform_matrix(
                            freq_df,
                            from_type='probability',
                            to_type='information'
                        )

                        # -- Sequence logo --
                        logomaker.Logo(info_df, ax=ax_logo,
                                       color_scheme='classic')
                        ax_logo.set_ylim(0, max(2, info_df.sum(axis=1).max() * 1.15))
                        ax_logo.set_xticks([])

                        # -- Gap frequency --
                        colors = ['#e74c3c' if g > 0.5 else '#f39c12' if g > 0.2 else '#95a5a6'
                                  for g in gap_freq]
                        ax_gap.bar(range(len(gap_freq)), gap_freq, color=colors, width=0.9)
                        ax_gap.set_ylim(0, 1.05)
                        ax_gap.set_xlabel("Position", fontsize=7)
                        ax_gap.axhline(y=0.5, color='#e74c3c', linewidth=0.5, linestyle='--', alpha=0.5)

                        # Collect stats
                        avg_info = info_df.sum(axis=1).mean()
                        max_info = info_df.sum(axis=1).max()
                        avg_gap = np.mean(gap_freq)
                        stats_rows.append({
                            'Crop': crop_name,
                            'Threshold': thresh,
                            'Motif Pair': motif,
                            'Spacer Length': spacer_len,
                            'N Sequences': len(sequences),
                            'Avg Info (bits)': round(avg_info, 3),
                            'Max Info (bits)': round(max_info, 3),
                            'Avg Gap Freq': round(avg_gap, 3),
                        })

                    # -- Labels --
                    if row_idx == 0:
                        ax_logo.set_title(motif, fontsize=12, fontweight='bold',
                                          color=MOTIF_COLORS.get(motif, '#333'),
                                          pad=8)
                    if col_idx == 0:
                        ax_logo.set_ylabel(f"{thresh}\n({len(sequences)} seq)",
                                           fontsize=9, fontweight='bold')
                    else:
                        ax_logo.set_ylabel("")

                    if col_idx == 0:
                        ax_gap.set_ylabel("Gap", fontsize=7)
                    else:
                        ax_gap.set_ylabel("")

            pdf.savefig(fig, dpi=150)
            plt.close(fig)

    print(f"  ✅ Saved PDF: {pdf_path}  ({len(all_rep_lengths)} pages)")
    return stats_rows


# ==============================
# STEP 4: Summary Heatmap
# ==============================

def generate_summary_heatmap(all_stats, output_dir):
    """
    Generate a single-page heatmap summarizing average information content
    across all crops × motifs × thresholds.
    """
    if not all_stats:
        return

    df = pd.DataFrame(all_stats)

    # Pivot: one heatmap for info content, one for gap frequency
    motifs = ["ACGT-ACGT", "ACGT-AAAG", "AAAG-AAAG", "AAAG-ACGT"]
    thresholds = sorted(df['Threshold'].unique(), key=lambda x: int(x.replace('%', '')))

    crops = df['Crop'].unique()

    fig, axes = plt.subplots(len(crops), 2, figsize=(14, 3.5 * len(crops)),
                              squeeze=False)
    fig.suptitle("Summary: Conservation & Gap Patterns Across All Crops",
                 fontsize=16, fontweight='bold', y=0.995)

    for crop_idx, crop in enumerate(crops):
        crop_df = df[df['Crop'] == crop]

        for panel_idx, (metric, cmap, title_suffix) in enumerate([
            ('Avg Info (bits)', 'YlOrRd', 'Avg Information Content (bits)'),
            ('Avg Gap Freq', 'Blues', 'Avg Gap Frequency'),
        ]):
            ax = axes[crop_idx][panel_idx]

            # Build matrix: threshold × motif (averaged over spacer lengths)
            matrix = np.full((len(thresholds), len(motifs)), np.nan)
            for t_idx, thresh in enumerate(thresholds):
                for m_idx, motif in enumerate(motifs):
                    subset = crop_df[(crop_df['Threshold'] == thresh) &
                                     (crop_df['Motif Pair'] == motif)]
                    if not subset.empty:
                        matrix[t_idx, m_idx] = subset[metric].mean()

            im = ax.imshow(matrix, cmap=cmap, aspect='auto', vmin=0)

            ax.set_xticks(range(len(motifs)))
            ax.set_xticklabels(motifs, fontsize=9, fontweight='bold')
            ax.set_yticks(range(len(thresholds)))
            ax.set_yticklabels(thresholds, fontsize=10)

            # Annotate cells
            for t_idx in range(len(thresholds)):
                for m_idx in range(len(motifs)):
                    val = matrix[t_idx, m_idx]
                    if not np.isnan(val):
                        ax.text(m_idx, t_idx, f"{val:.2f}",
                                ha='center', va='center', fontsize=9,
                                color='white' if val > (np.nanmax(matrix) * 0.6) else 'black')

            ax.set_title(f"{crop} — {title_suffix}", fontsize=11, fontweight='bold', pad=8)
            plt.colorbar(im, ax=ax, shrink=0.7)

    plt.tight_layout(rect=[0, 0, 1, 0.97])
    heatmap_path = os.path.join(output_dir, "summary_heatmap.pdf")
    plt.savefig(heatmap_path, dpi=150)
    plt.close()
    print(f"\n  ✅ Saved summary heatmap: {heatmap_path}")


# ==============================
# STEP 5: Run Pipeline
# ==============================

def main():
    data = parse_excel(FILE_PATH)

    all_stats = []

    for crop_name, crop_data in data.items():
        print(f"\n{'='*50}")
        print(f"  Generating visualizations for: {crop_name}")
        print(f"{'='*50}")
        stats = generate_crop_pdf(crop_name, crop_data, OUTPUT_DIR)
        if stats:
            all_stats.extend(stats)

    # Summary heatmap
    generate_summary_heatmap(all_stats, OUTPUT_DIR)

    # Save stats CSV
    if all_stats:
        stats_df = pd.DataFrame(all_stats)
        csv_path = os.path.join(OUTPUT_DIR, "summary_statistics.csv")
        stats_df.to_csv(csv_path, index=False)
        print(f"  ✅ Saved statistics: {csv_path}")

    print(f"\n{'='*50}")
    print(f"  🎉 Done! All outputs in: {os.path.abspath(OUTPUT_DIR)}/")
    print(f"{'='*50}\n")


if __name__ == "__main__":
    main()