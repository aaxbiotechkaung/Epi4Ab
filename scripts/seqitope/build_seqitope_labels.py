#!/usr/bin/env python3
"""
Build the real L2 Seqitope label (node_label_seqitope.parquet) from a Seqitoper
epitope-mapping result table.

This is the real-data L2 target for Epi4Ab: per-antigen-residue **raw Shannon ratio**
(unbounded, NOT squashed to [0,1] — see ROADMAP.md). The model regresses it with
output_activation=identity.

Input table (xlsx / tsv / csv) must have at least:
  - pos : 1-based position in the antigen sequence used by Seqitoper
  - aa  : wild-type amino acid (1-letter) at that position
  - <score column> : default 'Shannon_ratio'
Optional passthrough: 'Is_Epitope', and a weight column (e.g. 'P_adj_value').

Alignment: Seqitoper `pos` is sequence-indexed; node_feature.parquet `resId` is PDB
numbering. We align by the **amino-acid sequence** (Seqitoper `aa` string vs the
node_feature `resShort` string) so numbering offsets/gaps don't matter, then map the
score onto each `resId`. Output row count and `resId` order match node_feature exactly.

Usage:
  python scripts/seqitope/build_seqitope_labels.py \
    --seqitope_table Ty1_Epitope_Mapping_Results.xlsx \
    --nodes_edges_dir <OUT_BASE>/nodes_edges --pdb_id <pdb_id> \
    [--score_col Shannon_ratio] [--weight_col P_adj_value --weight_from neglog10p] \
    [--sheet Ty1] [--strict] [--min_coverage 0.9]
"""
import argparse
import difflib
import os
import sys

import numpy as np
import pandas as pd

THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q',
    'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
    'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W',
    'TYR': 'Y', 'VAL': 'V',
}


def log(*a):
    print(*a, file=sys.stderr)


def read_seqitope_table(path: str, sheet: str | None) -> pd.DataFrame:
    ext = os.path.splitext(path)[1].lower()
    if ext in ('.xlsx', '.xls'):
        return pd.read_excel(path, sheet_name=sheet if sheet else 0)
    sep = '\t' if ext in ('.tsv', '.txt') else ','
    return pd.read_csv(path, sep=sep)


def one_letter(series: pd.Series) -> list[str]:
    out = []
    for v in series.astype(str):
        v = v.strip()
        out.append(THREE_TO_ONE.get(v.upper(), v.upper()[:1]) if len(v) == 3 else v.upper()[:1])
    return out


def map_scores_by_alignment(node_seq: str, seq_seq: str, seq_scores: list[float]):
    """Map per-position seq_scores (aligned to seq_seq) onto each node_seq position.

    Returns a list of len(node_seq); unmapped positions are np.nan.
    Fast path for identical sequences; otherwise difflib matching blocks.
    """
    mapped = [np.nan] * len(node_seq)
    if node_seq == seq_seq:
        return list(seq_scores)
    sm = difflib.SequenceMatcher(a=node_seq, b=seq_seq, autojunk=False)
    for block in sm.get_matching_blocks():
        for k in range(block.size):
            ni, si = block.a + k, block.b + k
            if si < len(seq_scores):
                mapped[ni] = seq_scores[si]
    return mapped


def transform_weight(values: pd.Series, how: str) -> np.ndarray:
    v = pd.to_numeric(values, errors='coerce').to_numpy(dtype=float)
    if how == 'raw':
        return v
    if how == 'neglog10p':          # confidence from an (adjusted) p-value
        v = np.clip(v, 1e-300, 1.0)
        return -np.log10(v)
    if how == 'one_minus':          # e.g. 1 - P_adj
        return 1.0 - v
    raise ValueError(f'unknown --weight_from {how}')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--seqitope_table', required=True, help='xlsx/tsv/csv Seqitoper result table')
    ap.add_argument('--score_col', default='Shannon_ratio')
    ap.add_argument('--sheet', default=None, help='xlsx sheet name (default: first)')
    # locate node_feature + output
    ap.add_argument('--nodes_edges_dir', help='contains <pdb_id>/node_feature.parquet')
    ap.add_argument('--pdb_id')
    ap.add_argument('--node_feature', help='explicit path to node_feature.parquet (overrides dir/pdb_id)')
    ap.add_argument('--output', help='explicit output path (default: node_label_seqitope.parquet next to node_feature)')
    # optional extras
    ap.add_argument('--weight_col', default=None, help='column to carry as confidence weight (e.g. P_adj_value)')
    ap.add_argument('--weight_from', default='raw', choices=['raw', 'neglog10p', 'one_minus'])
    ap.add_argument('--epitope_col', default='Is_Epitope', help='optional binary flag to pass through if present')
    # behaviour
    ap.add_argument('--min_coverage', type=float, default=0.9,
                    help='min fraction of node residues that must receive a mapped score')
    ap.add_argument('--strict', action='store_true', help='exit non-zero if coverage < min_coverage')
    args = ap.parse_args()

    # ---- locate node_feature + output path ----
    if args.node_feature:
        nf_path = args.node_feature
        out_path = args.output or os.path.join(os.path.dirname(nf_path), 'node_label_seqitope.parquet')
    else:
        if not (args.nodes_edges_dir and args.pdb_id):
            ap.error('provide --node_feature, or both --nodes_edges_dir and --pdb_id')
        pdb_dir = os.path.join(args.nodes_edges_dir, args.pdb_id)
        nf_path = os.path.join(pdb_dir, 'node_feature.parquet')
        out_path = args.output or os.path.join(pdb_dir, 'node_label_seqitope.parquet')

    nf = pd.read_parquet(nf_path)
    for col in ('resId', 'resShort'):
        if col not in nf.columns:
            raise SystemExit(f'node_feature missing required column: {col}')
    node_seq = ''.join(one_letter(nf['resShort']))

    # ---- read + order seqitope table ----
    tbl = read_seqitope_table(args.seqitope_table, args.sheet)
    for col in ('pos', 'aa', args.score_col):
        if col not in tbl.columns:
            raise SystemExit(f'seqitope table missing required column: {col} (have {list(tbl.columns)})')
    tbl = tbl.drop_duplicates(subset='pos').sort_values('pos').reset_index(drop=True)
    seq_seq = ''.join(one_letter(tbl['aa']))
    seq_scores = pd.to_numeric(tbl[args.score_col], errors='coerce').tolist()

    # ---- align and map ----
    scores = map_scores_by_alignment(node_seq, seq_seq, seq_scores)
    scores = np.asarray(scores, dtype=float)

    out = pd.DataFrame({'resId': nf['resId'].astype(int).to_numpy(), 'score': scores})

    # optional weight + epitope passthrough, mapped the same way
    if args.weight_col and args.weight_col in tbl.columns:
        w_seq = transform_weight(tbl[args.weight_col], args.weight_from).tolist()
        out['weight'] = np.asarray(map_scores_by_alignment(node_seq, seq_seq, w_seq), dtype=float)
    if args.epitope_col in tbl.columns:
        e_seq = pd.to_numeric(tbl[args.epitope_col], errors='coerce').tolist()
        out['is_epitope'] = np.asarray(map_scores_by_alignment(node_seq, seq_seq, e_seq), dtype=float)

    # ---- coverage report ----
    n = len(out)
    n_mapped = int(np.isfinite(out['score']).sum())
    coverage = n_mapped / n if n else 0.0
    log(f'[{os.path.basename(nf_path)}] residues={n} mapped={n_mapped} '
        f'coverage={coverage:.3f} score_range=[{np.nanmin(scores):.3f},{np.nanmax(scores):.3f}]')
    if coverage < args.min_coverage:
        msg = f'coverage {coverage:.3f} < min_coverage {args.min_coverage}'
        if args.strict:
            raise SystemExit(f'ERROR: {msg}')
        log(f'WARNING: {msg}')

    # ---- write (parquet, CSV fallback) ----
    try:
        out.to_parquet(out_path, index=False)
        print('wrote', out_path)
    except Exception as e:  # pragma: no cover
        csv_path = out_path.replace('.parquet', '.csv')
        out.to_csv(csv_path, index=False)
        print(f'parquet failed ({e}); wrote CSV', csv_path)


if __name__ == '__main__':
    main()
