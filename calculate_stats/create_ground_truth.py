import pandas as pd
import numpy as np
import re
import argparse
import json
import sys


def parseArgs():
    parser = argparse.ArgumentParser(description='Create ground truth lists')
    parser.add_argument('-i', '--input', type=str, required=True, help='(input) Required input gtf')
    parser.add_argument('-o', '--output', type=str, required=True, help='(output) Required output file path. Example: APOE_first_middle_last_graph.html. This will be appended to the name of the feature. For example, if the first feature is "Exon" the file path to the graph with that first feature will be "Exon_APOE_first_middle_last_graph.html"')
    parser.add_argument('-g', '--gene', type=str.upper, required=True, help='Gene to create ground truth for.')
    parser.add_argument('-f', '--features', action="extend", nargs="+", type=str, required=True, help='Feature(s) to create ground truth for.')
    args = parser.parse_args()
    return args

# Code from chatGPT
# --- Overlap filter: keep longest, per (gene, chrom, strand) ---
def keep_longest_non_overlapping(group: pd.DataFrame) -> pd.DataFrame:
    # longest first
    g = group.sort_values("length", ascending=False)
    kept = []
    for _, row in g.iterrows():
        start, end = int(row["start"]), int(row["end"])
        # reject if overlaps any kept exon
        if any(not (end <= keptStart or start >= keptEnd) for keptStart, keptEnd in kept):
            continue
        kept.append((start, end))
        yield row

def sort_group(g: pd.DataFrame) -> pd.DataFrame:
    gene, seqname, strand = g.name  # unpack the group key tuple
    return g.sort_values("start", ascending=(strand == "+"))

# Code from https://gist.github.com/rf-santos/22f521c62ca2f85ac9582bf0d91e4054
# modified for refseq gtf
def gtf2df(gtf: str) -> pd.DataFrame:
    """
    Convert a GTF file to a pandas DataFrame.
    Parameters
    ----------
    gtf : str
        Path to the GTF file.
    Returns
    -------
    df : pandas.DataFrame
    Examples
    --------
    .. highlight:: python
    .. code-block:: python
        df = gtf2df('refseq.gtf')
        df.head()
    """

    # read in the gtf
    df = pd.read_csv(gtf, sep='\t', header=None, comment='#')
    df.columns = ['seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame', 'attribute']

    # extract needed information from the attribute column
    fields = ['gene', 'transcript_id', 'gbkey']
    for field in fields:
        df[field] = df['attribute'].apply(lambda x: re.findall(rf'{field}=([^;]*);?', x)[0] if rf'{field}=' in x else '')

    # remove exact duplicate exons
    df = df.drop_duplicates(subset=['gene', 'seqname', 'strand', 'start', 'end'])

    # keep only the largest exon in the overlap (TODO: or should I merge the two?)
    df_exons = df[df["feature"] == "exon"].copy()
    df_exons["length"] = df_exons["end"] - df_exons["start"]
    df_other = df[df["feature"] != "exon"].copy()

    filtered_exons = (
            df_exons.groupby(["gene", "seqname", "strand"], group_keys=False)
            .apply(lambda g: pd.DataFrame(list(keep_longest_non_overlapping(g))))
            .reset_index(drop=True)
            )

    filtered_exons = filtered_exons.drop(columns=["length"])

    filtered_exons = (
            filtered_exons
            .groupby(["gene", "seqname", "strand"], group_keys=False)
            .apply(sort_group)
            .reset_index(drop=True)
            )            

    # combine the exons and other features back together
    out = pd.concat([df_other, filtered_exons], ignore_index=True)
#    out = out.sort_values(["seqname", "start", "end", "feature"], kind="mergesort")

    out.replace('', np.nan, inplace=True)

    out.drop('attribute', axis=1, inplace=True)
    
    return out

def create_ground_truth(gtf, feature):
    gene_gtf = gtf.loc[gtf["feature"] == 'gene'].reset_index(drop=True)
    gene_start = gene_gtf.loc[0, "start"]
    gene_end = gene_gtf.loc[0, "end"]
    gene_length = gene_end - gene_start

    truth_list = [0] * gene_length

    feature_gtf = gtf.loc[gtf['feature'] == feature, ['start', 'end']]

    print(feature_gtf)

    for row_tuple in feature_gtf.itertuples():
        print(row_tuple)
        slice_start = row_tuple.start - gene_start
        slice_end = row_tuple.end - gene_start + 1

        truth_list[slice_start:slice_end] = [1] * (slice_end - slice_start)

    return truth_list


def main():
    args=parseArgs()
    gtf = gtf2df(args.input)
    gene_gtf = gtf[gtf['gene'] == args.gene]

    with open(args.output, "w") as oFile:
        for feature in args.features:
            truth_list = create_ground_truth(gene_gtf, feature)
            oFile.write(f"{feature}={truth_list}\n")


if __name__ == '__main__':
    main()

