#!/usr/bin/env python3
"""
Build the multi-task AUXILIARY target (node_label_seqitope_profile.parquet) from a
Seqitoper per-amino-acid enrichment table (the "post vs pre" tab).

This is the *training-only* auxiliary label for Epi4Ab's multi-task head (--use_aux_head):
the full per-residue x per-amino-acid DMS profile. It is NOT used at inference. See ROADMAP.md.

Input table (xlsx / tsv / csv) must have:
  - pos : 1-based position in the antigen sequence
  - aa  : wild-type amino acid (1-letter)
  - one column per amino acid (default the 20 standard: A R N D C Q E G H I L K M F P S T W Y V)

Alignment mirrors build_seqitope_labels.py (by amino-acid sequence), so PDB-numbering
offsets/gaps are handled and output rows/resId match node_feature exactly. Residues with no
enrichment data are written as NaN (the aux loss masks them out — partial annotation is fine).

Usage:
  python scripts/seqitope/build_seqitope_aux_profile.py \
    --enrichment_table Ty1_..._amino_acid_mutations_enrichments.xlsx --sheet "14 post vs pre" \
    --nodes_edges_dir <OUT_BASE>/nodes_edges --pdb_id <pdb_id>
"""
import argparse
import difflib
import os

import numpy as np
import pandas as pd

AA20 = ['A', 'R', 'N', 'D', 'C', 'Q', 'E', 'G', 'H', 'I',
        'L', 'K', 'M', 'F', 'P', 'S', 'T', 'W', 'Y', 'V']
THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q',
    'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
    'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W',
    'TYR': 'Y', 'VAL': 'V',
}


def one_letter(series):
    out = []
    for v in series.astype(str):
        v = v.strip()
        out.append(THREE_TO_ONE.get(v.upper(), v.upper()[:1]) if len(v) == 3 else v.upper()[:1])
    return out


def read_table(path, sheet):
    ext = os.path.splitext(path)[1].lower()
    if ext in ('.xlsx', '.xls'):
        return pd.read_excel(path, sheet_name=sheet if sheet else 0)
    return pd.read_csv(path, sep='\t' if ext in ('.tsv', '.txt') else ',')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--enrichment_table', required=True)
    ap.add_argument('--sheet', default=None, help='xlsx sheet (e.g. "14 post vs pre")')
    ap.add_argument('--aa_columns', nargs='+', default=AA20, help='per-amino-acid column names')
    ap.add_argument('--nodes_edges_dir')
    ap.add_argument('--pdb_id')
    ap.add_argument('--node_feature')
    ap.add_argument('--output')
    ap.add_argument('--min_coverage', type=float, default=0.9)
    ap.add_argument('--strict', action='store_true')
    args = ap.parse_args()

    if args.node_feature:
        nf_path = args.node_feature
        out_path = args.output or os.path.join(os.path.dirname(nf_path), 'node_label_seqitope_profile.parquet')
    else:
        if not (args.nodes_edges_dir and args.pdb_id):
            ap.error('provide --node_feature, or both --nodes_edges_dir and --pdb_id')
        pdb_dir = os.path.join(args.nodes_edges_dir, args.pdb_id)
        nf_path = os.path.join(pdb_dir, 'node_feature.parquet')
        out_path = args.output or os.path.join(pdb_dir, 'node_label_seqitope_profile.parquet')

    nf = pd.read_parquet(nf_path)
    node_seq = ''.join(one_letter(nf['resShort']))

    tbl = read_table(args.enrichment_table, args.sheet)
    for col in ('pos', 'aa'):
        if col not in tbl.columns:
            raise SystemExit(f'enrichment table missing column: {col}')
    aa_cols = [c for c in args.aa_columns if c in tbl.columns]
    if not aa_cols:
        raise SystemExit(f'none of the amino-acid columns {args.aa_columns} found in table')
    tbl = tbl.drop_duplicates(subset='pos').sort_values('pos').reset_index(drop=True)
    seq_seq = ''.join(one_letter(tbl['aa']))
    mat = tbl[aa_cols].apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)  # (n_pos, K)

    # align seqitope positions onto node rows; unmapped rows stay NaN
    out_mat = np.full((len(node_seq), len(aa_cols)), np.nan, dtype=float)
    if node_seq == seq_seq:
        out_mat[:len(mat)] = mat[:len(node_seq)]
    else:
        sm = difflib.SequenceMatcher(a=node_seq, b=seq_seq, autojunk=False)
        for blk in sm.get_matching_blocks():
            for k in range(blk.size):
                ni, si = blk.a + k, blk.b + k
                if si < len(mat):
                    out_mat[ni] = mat[si]

    out = pd.DataFrame(out_mat, columns=aa_cols)
    out.insert(0, 'resId', nf['resId'].astype(int).to_numpy())

    n = len(out)
    n_mapped = int(np.isfinite(out_mat).any(axis=1).sum())
    coverage = n_mapped / n if n else 0.0
    print(f'[{os.path.basename(nf_path)}] residues={n} mapped={n_mapped} '
          f'coverage={coverage:.3f} aa_cols={len(aa_cols)}')
    if coverage < args.min_coverage:
        msg = f'coverage {coverage:.3f} < min_coverage {args.min_coverage}'
        if args.strict:
            raise SystemExit(f'ERROR: {msg}')
        print(f'WARNING: {msg}')

    try:
        out.to_parquet(out_path, index=False)
        print('wrote', out_path)
    except Exception as e:  # pragma: no cover
        csv_path = out_path.replace('.parquet', '.csv')
        out.to_csv(csv_path, index=False)
        print(f'parquet failed ({e}); wrote CSV', csv_path)


if __name__ == '__main__':
    main()
