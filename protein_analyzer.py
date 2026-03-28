# ============================================
# Protein Structure Analyzer
# Author: Padma Shree
# Phase 2 - Project 3
# Features: PDB download, amino acid analysis,
#            molecular weight, secondary structure,
#            visualization, save results
# ============================================

import os
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from datetime import datetime
from collections import Counter

try:
    from Bio import SeqIO, Entrez
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    BIOPYTHON = True
except ImportError:
    BIOPYTHON = False

try:
    import requests
    REQUESTS = True
except ImportError:
    REQUESTS = False

# ─────────────────────────────────────────────
# AMINO ACID PROPERTIES
# ─────────────────────────────────────────────

AA_NAMES = {
    "A": "Alanine",    "R": "Arginine",   "N": "Asparagine",
    "D": "Aspartate",  "C": "Cysteine",   "E": "Glutamate",
    "Q": "Glutamine",  "G": "Glycine",    "H": "Histidine",
    "I": "Isoleucine", "L": "Leucine",    "K": "Lysine",
    "M": "Methionine", "F": "Phenylalanine","P": "Proline",
    "S": "Serine",     "T": "Threonine",  "W": "Tryptophan",
    "Y": "Tyrosine",   "V": "Valine"
}

AA_WEIGHTS = {
    "A": 89.09,  "R": 174.20, "N": 132.12, "D": 133.10,
    "C": 121.16, "E": 147.13, "Q": 146.15, "G": 75.03,
    "H": 155.16, "I": 131.17, "L": 131.17, "K": 146.19,
    "M": 149.21, "F": 165.19, "P": 115.13, "S": 105.09,
    "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15
}

AA_HYDROPHOBICITY = {
    "A":  1.8,  "R": -4.5, "N": -3.5, "D": -3.5,
    "C":  2.5,  "E": -3.5, "Q": -3.5, "G": -0.4,
    "H": -3.2,  "I":  4.5, "L":  3.8, "K": -3.9,
    "M":  1.9,  "F":  2.8, "P": -1.6, "S": -0.8,
    "T": -0.7,  "W": -0.9, "Y": -1.3, "V":  4.2
}

AA_CHARGE = {
    "R": 1, "K": 1, "H": 0.1,
    "D": -1, "E": -1
}

AA_GROUPS = {
    "Hydrophobic" : set("AILMFPWV"),
    "Polar"       : set("STNQ"),
    "Charged+"    : set("RKH"),
    "Charged-"    : set("DE"),
    "Special"     : set("CGY")
}

# ─────────────────────────────────────────────
# DOWNLOAD FROM PDB
# ─────────────────────────────────────────────

def download_from_pdb(pdb_id):
    """Download protein sequence from RCSB PDB."""
    pdb_id = pdb_id.upper()
    url    = f"https://www.rcsb.org/fasta/entry/{pdb_id}"
    print(f"\n   Downloading {pdb_id} from RCSB PDB...")
    try:
        import urllib.request
        with urllib.request.urlopen(url, timeout=15) as response:
            content = response.read().decode("utf-8")
        filename = f"{pdb_id}.fasta"
        with open(filename, "w") as f:
            f.write(content)
        print(f"   Downloaded and saved as: {filename}")
        return filename
    except Exception as e:
        print(f"   Download failed: {e}")
        return None

def parse_fasta_protein(filepath):
    """Parse protein FASTA file."""
    sequences = []
    header    = None
    seq_lines = []
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    sequences.append((header, "".join(seq_lines)))
                header    = line[1:]
                seq_lines = []
            elif line:
                seq_lines.append(line.upper())
        if header is not None:
            sequences.append((header, "".join(seq_lines)))
    return sequences

# ─────────────────────────────────────────────
# ANALYSIS FUNCTIONS
# ─────────────────────────────────────────────

def analyze_amino_acids(sequence):
    """Count and categorize amino acids."""
    sequence = sequence.upper()
    counts   = Counter(aa for aa in sequence if aa in AA_NAMES)
    groups   = {grp: sum(counts.get(aa, 0) for aa in aas)
                for grp, aas in AA_GROUPS.items()}
    return counts, groups

def calculate_properties(sequence):
    """Calculate protein physicochemical properties."""
    sequence = sequence.upper()
    valid    = [aa for aa in sequence if aa in AA_WEIGHTS]

    mw       = sum(AA_WEIGHTS[aa] for aa in valid) - (len(valid)-1) * 18.02
    hydro    = sum(AA_HYDROPHOBICITY.get(aa, 0) for aa in valid) / max(len(valid), 1)
    charge   = sum(AA_CHARGE.get(aa, 0) for aa in valid)

    # Amino acid percentages
    total    = len(valid)
    aa_pct   = {aa: round((cnt/total)*100, 2)
                for aa, cnt in Counter(valid).items()}

    # Simple isoelectric point estimation
    pos = sum(1 for aa in valid if aa in "RKH")
    neg = sum(1 for aa in valid if aa in "DE")
    pi  = round(7.0 + (pos - neg) * 0.5, 2)
    pi  = max(1.0, min(14.0, pi))

    return {
        "length"        : total,
        "mol_weight"    : round(mw / 1000, 2),
        "hydrophobicity": round(hydro, 3),
        "net_charge"    : round(charge, 2),
        "isoelectric_pt": pi,
        "aa_percent"    : aa_pct
    }

def predict_secondary_structure(sequence):
    """Simple secondary structure prediction based on amino acid propensities."""
    helix_formers  = set("AELM")
    sheet_formers  = set("FYVIT")
    coil_formers   = set("GPDS")

    helix_count = sum(1 for aa in sequence if aa in helix_formers)
    sheet_count = sum(1 for aa in sequence if aa in sheet_formers)
    coil_count  = sum(1 for aa in sequence if aa in coil_formers)
    other_count = len(sequence) - helix_count - sheet_count - coil_count

    total = len(sequence)
    return {
        "helix" : round((helix_count / total) * 100, 2),
        "sheet" : round((sheet_count / total) * 100, 2),
        "coil"  : round((coil_count  / total) * 100, 2),
        "other" : round((other_count / total) * 100, 2)
    }

# ─────────────────────────────────────────────
# VISUALIZATION
# ─────────────────────────────────────────────

def visualize_protein(counts, groups, props, ss, label):
    """Generate 4 protein visualization charts."""
    fig = plt.figure(figsize=(16, 12))
    fig.suptitle(f"Protein Structure Analysis — {label}",
                fontsize=14, fontweight="bold")
    gs  = gridspec.GridSpec(2, 2, figure=fig)

    # Chart 1 — Top 10 amino acid composition
    ax1 = fig.add_subplot(gs[0, 0])
    top10 = sorted(counts.items(), key=lambda x: x[1], reverse=True)[:10]
    aas   = [f"{k}\n({AA_NAMES.get(k,'?')[:3]})" for k, v in top10]
    vals  = [v for k, v in top10]
    colors = plt.cm.Set3.colors[:10]
    bars  = ax1.bar(aas, vals, color=colors, edgecolor="black")
    for bar, val in zip(bars, vals):
        ax1.text(bar.get_x() + bar.get_width()/2,
                bar.get_height() + 0.3, str(val),
                ha="center", fontsize=8, fontweight="bold")
    ax1.set_title("Top 10 Amino Acids", fontweight="bold")
    ax1.set_ylabel("Count")
    ax1.tick_params(axis="x", labelsize=7)

    # Chart 2 — Amino acid groups pie
    ax2 = fig.add_subplot(gs[0, 1])
    grp_labels = list(groups.keys())
    grp_vals   = list(groups.values())
    grp_colors = ["#E91E63", "#2196F3", "#4CAF50", "#FF9800", "#9C27B0"]
    ax2.pie(grp_vals, labels=grp_labels, colors=grp_colors,
           autopct="%1.1f%%", startangle=90)
    ax2.set_title("Amino Acid Groups", fontweight="bold")

    # Chart 3 — Secondary structure prediction
    ax3 = fig.add_subplot(gs[1, 0])
    ss_labels = ["Alpha Helix", "Beta Sheet", "Coil", "Other"]
    ss_vals   = [ss["helix"], ss["sheet"], ss["coil"], ss["other"]]
    ss_colors = ["#E91E63", "#2196F3", "#4CAF50", "#9E9E9E"]
    bars3     = ax3.bar(ss_labels, ss_vals, color=ss_colors, edgecolor="black")
    for bar, val in zip(bars3, ss_vals):
        ax3.text(bar.get_x() + bar.get_width()/2,
                bar.get_height() + 0.3, f"{val}%",
                ha="center", fontsize=9, fontweight="bold")
    ax3.set_title("Secondary Structure Prediction", fontweight="bold")
    ax3.set_ylabel("Percentage (%)")
    ax3.set_ylim(0, max(ss_vals) + 10)

    # Chart 4 — Physicochemical properties
    ax4 = fig.add_subplot(gs[1, 1])
    prop_labels = ["Mol Weight\n(kDa)", "Hydrophobicity", "Net Charge", "pI"]
    prop_vals   = [props["mol_weight"],
                  props["hydrophobicity"],
                  props["net_charge"],
                  props["isoelectric_pt"]]
    prop_colors = ["#3F51B5", "#009688", "#FF5722", "#607D8B"]
    bars4 = ax4.bar(prop_labels, prop_vals, color=prop_colors, edgecolor="black")
    for bar, val in zip(bars4, prop_vals):
        ax4.text(bar.get_x() + bar.get_width()/2,
                bar.get_height() + 0.1, str(val),
                ha="center", fontsize=9, fontweight="bold")
    ax4.set_title("Physicochemical Properties", fontweight="bold")
    ax4.set_ylabel("Value")

    plt.tight_layout()
    filename = f"protein_{label.replace(' ', '_')}.png"
    plt.savefig(filename, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"\n   Chart saved as: {filename}")
    return filename

# ─────────────────────────────────────────────
# SAVE RESULTS
# ─────────────────────────────────────────────

def save_results(all_results):
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    filename  = f"protein_results_{timestamp}.txt"
    with open(filename, "w") as f:
        f.write("PROTEIN STRUCTURE ANALYZER — RESULTS\n")
        f.write(f"Generated: {datetime.now().strftime('%d-%m-%Y %H:%M:%S')}\n")
        f.write("="*60 + "\n\n")
        for r in all_results:
            f.write(f"Protein     : {r['label']}\n")
            f.write(f"Length      : {r['props']['length']} amino acids\n")
            f.write(f"Mol Weight  : {r['props']['mol_weight']} kDa\n")
            f.write(f"Hydrophob.  : {r['props']['hydrophobicity']}\n")
            f.write(f"Net Charge  : {r['props']['net_charge']}\n")
            f.write(f"pI          : {r['props']['isoelectric_pt']}\n")
            f.write(f"Alpha Helix : {r['ss']['helix']}%\n")
            f.write(f"Beta Sheet  : {r['ss']['sheet']}%\n")
            f.write(f"Coil        : {r['ss']['coil']}%\n")
            f.write("-"*60 + "\n\n")
    print(f"\n   Results saved to: {filename}")

# ─────────────────────────────────────────────
# DISPLAY RESULTS
# ─────────────────────────────────────────────

def display_results(label, sequence, counts, groups, props, ss):
    print("\n" + "="*60)
    print(f"  Protein: {label[:50]}")
    print("="*60)
    print(f"  Length              : {props['length']} amino acids")
    print(f"  Molecular weight    : {props['mol_weight']} kDa")
    print(f"  Hydrophobicity      : {props['hydrophobicity']}")
    print(f"  Net charge          : {props['net_charge']}")
    print(f"  Isoelectric point   : {props['isoelectric_pt']}")
    print(f"\n  Amino acid groups:")
    for grp, cnt in groups.items():
        pct = round((cnt / props['length']) * 100, 1)
        print(f"    {grp:<15} : {cnt:4d} ({pct}%)")
    print(f"\n  Secondary structure prediction:")
    print(f"    Alpha Helix : {ss['helix']}%")
    print(f"    Beta Sheet  : {ss['sheet']}%")
    print(f"    Coil        : {ss['coil']}%")
    print(f"\n  Top 5 amino acids:")
    top5 = sorted(counts.items(), key=lambda x: x[1], reverse=True)[:5]
    for aa, cnt in top5:
        pct = round((cnt / props['length']) * 100, 1)
        print(f"    {aa} ({AA_NAMES.get(aa,'?'):<15}) : {cnt:4d} ({pct}%)")
    print("="*60)

# ─────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────

if __name__ == "__main__":
    print("\n" + "="*60)
    print("    Protein Structure Analyzer")
    print("    Author: Padma Shree | Phase 2 - Project 3")
    print("="*60)

    print("\nOptions:")
    print("  1. Enter protein sequence manually")
    print("  2. Download from PDB database")
    print("  3. Use sample proteins")

    choice = input("\nEnter choice (1/2/3): ").strip()

    all_results = []

    if choice == "1":
        while True:
            print("\nEnter protein sequence (or 'done' to finish):")
            seq = input("Sequence >>> ").strip().upper()
            if seq == "DONE":
                break
            label  = input("Label     >>> ").strip()
            counts, groups = analyze_amino_acids(seq)
            props  = calculate_properties(seq)
            ss     = predict_secondary_structure(seq)
            display_results(label, seq, counts, groups, props, ss)
            visualize_protein(counts, groups, props, ss, label)
            all_results.append({"label": label, "props": props, "ss": ss})

    elif choice == "2":
        pdb_ids = input("Enter PDB ID(s) separated by comma (e.g. 1HHO,1TIM): ").strip()
        for pdb_id in pdb_ids.split(","):
            pdb_id   = pdb_id.strip()
            filepath = download_from_pdb(pdb_id)
            if filepath and os.path.exists(filepath):
                sequences = parse_fasta_protein(filepath)
                for header, seq in sequences[:1]:
                    counts, groups = analyze_amino_acids(seq)
                    props  = calculate_properties(seq)
                    ss     = predict_secondary_structure(seq)
                    display_results(pdb_id, seq, counts, groups, props, ss)
                    visualize_protein(counts, groups, props, ss, pdb_id)
                    all_results.append({"label": pdb_id, "props": props, "ss": ss})

    elif choice == "3":
        samples = {
            "Insulin": "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN",
            "Hemoglobin_A": "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR",
            "Lysozyme": "KVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRDVRQYVQGCGV"
        }
        for label, seq in samples.items():
            counts, groups = analyze_amino_acids(seq)
            props  = calculate_properties(seq)
            ss     = predict_secondary_structure(seq)
            display_results(label, seq, counts, groups, props, ss)
            visualize_protein(counts, groups, props, ss, label)
            all_results.append({"label": label, "props": props, "ss": ss})

    if all_results:
        save_results(all_results)
        print(f"\n  Total proteins analyzed: {len(all_results)}")
        print("  Great work, Paddu! 🧬")
    else:
        print("\n  No proteins analyzed.")