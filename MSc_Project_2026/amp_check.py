"""
amplification_check.py
-----------------------
Checks whether BLAST hits for a forward/reverse primer pair represent
credible off-target amplification risks in RPA.

Pipeline:
    1. Load forward and reverse BLAST CSVs
    2. Find shared accessions (same template molecule)
    3. For each shared accession, pair every fwd hit with every rev hit
    4. Apply convergent orientation check
    5. Apply amplicon distance check (<= max_amplicon_size)
    6. Apply 3' end stability check (if alignment string is available)
    7. Return flagged pairs as a DataFrame

Note on alignment:
    The 3' end check requires a multiline alignment string in the format:
        CAGAGGTCCAACAACGCGTGCATGAACC
        -||||||-||||||-|||||||||||-|--
        CTCTCCATGTTGTTCCGCACGTACTTTG
    If this is stored in your CSV, pass the column name via `alignment_col`.
    If it comes from elsewhere (e.g. SSIdentification), add it to the
    DataFrame before calling run_amplification_check(), or set
    alignment_col=None to skip the 3' check for now.
"""

from __future__ import annotations

import pandas as pd
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Optional


# ---------------------------------------------------------------------------
# Data structure
# ---------------------------------------------------------------------------

@dataclass
class BlastHit:
    seq_id: str
    pct_identity: float
    q_start: int
    q_end: int
    back_seq_start: int
    back_seq_end: int
    evalue: float
    num_gaps: int
    strand: str  # "plus" or "minus"
    alignment: Optional[str] = field(default=None)  # multiline alignment string


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def load_blast_csv(
    filepath: str,
    alignment_col: Optional[str] = None,
) -> dict[str, list[BlastHit]]:
    """
    Load a BLAST CSV and group hits by accession (Background_SeqID).

    Args:
        filepath:      Path to the BLAST output CSV.
        alignment_col: Column name holding the multiline alignment string,
                       if present. Pass None to skip.

    Returns:
        Dict mapping accession -> list of BlastHit objects.
    """
    df = pd.read_csv(filepath)
    hits_by_accession: dict[str, list[BlastHit]] = defaultdict(list)

    for _, row in df.iterrows():
        alignment = row.get(alignment_col) if alignment_col else None
        hit = BlastHit(
            seq_id=str(row["Background_SeqID"]),
            pct_identity=float(row["Percentage Identity"]),
            q_start=int(row["qStart"]),
            q_end=int(row["qEnd"]),
            back_seq_start=int(row["BackSeq_Start"]),
            back_seq_end=int(row["BackSeq_End"]),
            evalue=float(row["Evalue"]),
            num_gaps=int(row["Number Of Gaps"]),
            strand=str(row["Strand"]).strip().lower(),
            alignment=alignment if pd.notna(alignment) else None,
        )
        hits_by_accession[hit.seq_id].append(hit)

    return hits_by_accession


# ---------------------------------------------------------------------------
# 3' end stability check
# ---------------------------------------------------------------------------

def check_3prime_stability(
    alignment: str,
    n_bases: int = 5,
    max_mismatches: int = 1,
) -> dict:
    """
    Assess 3' end stability from a multiline BLAST alignment string.

    The 3' end of the primer corresponds to the rightmost positions of
    the match string regardless of strand, because BLAST always reports
    the query (primer) in 5'->3' orientation.

    Args:
        alignment:      Multiline string (query / match / subject).
        n_bases:        Number of 3' terminal bases to inspect.
        max_mismatches: Maximum tolerated mismatches in the 3' window
                        for the end to be considered stable.

    Returns:
        Dict with match count, mismatch count, stability flag, and
        the raw 3' window string for inspection.
    """
    lines = [l for l in alignment.strip().split("\n") if l.strip()]

    if len(lines) < 3:
        return {
            "match_count": None,
            "mismatch_count": None,
            "stable_3prime": None,
            "three_prime_window": None,
        }

    match_string = lines[1]
    three_prime_window = match_string[-n_bases:]

    match_count = three_prime_window.count("|")
    mismatch_count = n_bases - match_count  # gaps also counted as mismatches

    return {
        "match_count": match_count,
        "mismatch_count": mismatch_count,
        "stable_3prime": mismatch_count <= max_mismatches,
        "three_prime_window": three_prime_window,
    }


# ---------------------------------------------------------------------------
# Per-pair amplification risk check
# ---------------------------------------------------------------------------

def check_amplification_risk(
    fwd_hit: BlastHit,
    rev_hit: BlastHit,
    max_amplicon_size: int = 200,
    n_3prime_bases: int = 5,
    max_3prime_mismatches: int = 1,
) -> Optional[dict]:
    """
    Evaluate a single forward/reverse hit pair for off-target amplification risk.

    Convergent orientation rules (BLAST strand conventions):
        Case A: fwd=plus,  rev=minus -> fwd must be upstream (lower coord)
        Case B: fwd=minus, rev=plus  -> rev must be upstream (lower coord)

    Amplicon size is measured as the span from the start of the upstream
    primer to the end of the downstream primer on the background sequence.

    Args:
        fwd_hit:               BlastHit for the forward primer.
        rev_hit:               BlastHit for the reverse primer.
        max_amplicon_size:     Maximum credible RPA amplicon size (bp).
        n_3prime_bases:        Window size for 3' stability check.
        max_3prime_mismatches: Mismatch tolerance at 3' end.

    Returns:
        Dict of risk metrics if the pair passes all checks, else None.
    """
    convergent = False
    amplicon_size = None

    # Case A: fwd on plus strand, rev on minus strand
    if fwd_hit.strand == "plus" and rev_hit.strand == "minus":
        if fwd_hit.back_seq_start < rev_hit.back_seq_start:
            amplicon_size = rev_hit.back_seq_end - fwd_hit.back_seq_start
            convergent = amplicon_size <= max_amplicon_size

    # Case B: fwd on minus strand, rev on plus strand
    elif fwd_hit.strand == "minus" and rev_hit.strand == "plus":
        if rev_hit.back_seq_start < fwd_hit.back_seq_start:
            amplicon_size = fwd_hit.back_seq_end - rev_hit.back_seq_start
            convergent = amplicon_size <= max_amplicon_size

    if not convergent:
        return None

    result: dict = {
        "accession": fwd_hit.seq_id,
        "fwd_strand": fwd_hit.strand,
        "rev_strand": rev_hit.strand,
        "fwd_back_start": fwd_hit.back_seq_start,
        "fwd_back_end": fwd_hit.back_seq_end,
        "rev_back_start": rev_hit.back_seq_start,
        "rev_back_end": rev_hit.back_seq_end,
        "amplicon_size_bp": amplicon_size,
        "fwd_pct_identity": fwd_hit.pct_identity,
        "rev_pct_identity": rev_hit.pct_identity,
        "fwd_evalue": fwd_hit.evalue,
        "rev_evalue": rev_hit.evalue,
    }

    # 3' end stability (only if alignment data is available)
    for label, hit in [("fwd", fwd_hit), ("rev", rev_hit)]:
        if hit.alignment:
            stability = check_3prime_stability(
                hit.alignment,
                n_bases=n_3prime_bases,
                max_mismatches=max_3prime_mismatches,
            )
            result[f"{label}_3prime_matches"] = stability["match_count"]
            result[f"{label}_3prime_mismatches"] = stability["mismatch_count"]
            result[f"{label}_3prime_stable"] = stability["stable_3prime"]
            result[f"{label}_3prime_window"] = stability["three_prime_window"]
        else:
            result[f"{label}_3prime_stable"] = None  # data not available

    # Overall risk flag: passes orientation + distance, and 3' stable if checkable
    fwd_ok = result.get("fwd_3prime_stable")
    rev_ok = result.get("rev_3prime_stable")

    if fwd_ok is None and rev_ok is None:
        # No alignment data — flag as risk based on orientation + distance alone
        result["amplification_risk"] = True
        result["risk_basis"] = "orientation_and_distance_only"
    else:
        both_stable = bool(fwd_ok) and bool(rev_ok)
        result["amplification_risk"] = both_stable
        result["risk_basis"] = "orientation_distance_and_3prime"

    return result


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def run_amplification_check(
    fwd_csv: str,
    rev_csv: str,
    max_amplicon_size: int = 200,
    n_3prime_bases: int = 5,
    max_3prime_mismatches: int = 1,
    alignment_col: Optional[str] = None,
) -> pd.DataFrame:
    """
    Load BLAST CSVs for a forward/reverse primer pair and identify
    off-target amplification risks.

    Args:
        fwd_csv:               Path to forward primer BLAST CSV.
        rev_csv:               Path to reverse primer BLAST CSV.
        max_amplicon_size:     Max credible RPA amplicon size in bp.
        n_3prime_bases:        3' window size for stability check.
        max_3prime_mismatches: Max mismatches allowed in 3' window.
        alignment_col:         CSV column name for alignment string,
                               or None if not available.

    Returns:
        DataFrame of flagged hit pairs. Empty DataFrame if no risks found.
    """
    fwd_hits = load_blast_csv(fwd_csv, alignment_col=alignment_col)
    rev_hits = load_blast_csv(rev_csv, alignment_col=alignment_col)

    shared_accessions = set(fwd_hits.keys()) & set(rev_hits.keys())
    print(f"[INFO] Accessions in forward hits : {len(fwd_hits)}")
    print(f"[INFO] Accessions in reverse hits : {len(rev_hits)}")
    print(f"[INFO] Shared accessions          : {len(shared_accessions)}")

    all_pairs: list[dict] = []

    for accession in shared_accessions:
        for fwd_hit in fwd_hits[accession]:
            for rev_hit in rev_hits[accession]:
                result = check_amplification_risk(
                    fwd_hit,
                    rev_hit,
                    max_amplicon_size=max_amplicon_size,
                    n_3prime_bases=n_3prime_bases,
                    max_3prime_mismatches=max_3prime_mismatches,
                )
                if result:
                    all_pairs.append(result)

    if not all_pairs:
        print("[INFO] No convergent pairs found within amplicon size limit.")
        return pd.DataFrame()

    df = pd.DataFrame(all_pairs)
    risks = df[df["amplification_risk"] == True]

    print(f"\n[RESULT] Convergent pairs found      : {len(df)}")
    print(f"[RESULT] Off-target risks flagged    : {len(risks)}")
    print(f"[RESULT] Unique accessions at risk   : {risks['accession'].nunique()}")

    return df


# ---------------------------------------------------------------------------
# Example usage
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    results = run_amplification_check(
        fwd_csv="outputs/SmMIT/final/SmMIT_Forward_Advanced_Blastn_Output.csv",
        rev_csv="outputs/SmMIT/final/SmMIT_Reverse_Advanced_Blastn_Output.csv",
        max_amplicon_size=200,
        n_3prime_bases=5,
        max_3prime_mismatches=5,
        alignment_col="Advanced Cross Reactivity Percentage String",
    )

    if not results.empty:
        print("\n--- Flagged pairs ---")
        print(results.to_string(index=False))