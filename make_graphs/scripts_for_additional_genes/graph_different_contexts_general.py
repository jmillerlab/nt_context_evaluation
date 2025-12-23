import plotly.express as px
#import plotly.graph_objects as go
import pandas as pd
import numpy as np
import re
import argparse
import json
import plotly.offline as pio
import plotly.io
import sys
import kaleido


def parseArgs():
    parser = argparse.ArgumentParser(description='Graph probabilities across inputted gene when predicting the first, middle, or last nucleotide')
    parser.add_argument('-i', '--input', type=str, required=True, help='(input) Required input json file containing a dictionary with key:value pairs of probabilities.')
    parser.add_argument('-e', '--exons', type=str, required=True, help='(exons) Required gtf file containing the gene and exon entries to use in plotting.')
    parser.add_argument('-o', '--output', type=str, required=True, help='(output) Required output file path. Example: APOE_first_middle_last_graph.html. This will be appended to the name of the feature. For example, if the first feature is "Exon" the file path to the graph with that first feature will be "Exon_APOE_first_middle_last_graph.html"')
    parser.add_argument('-g', '--gene', type=str.upper, required=True, help='gene used to draw exons on plot.')
    parser.add_argument('-p', '--positions', action="extend", nargs="+", type=str, help='add position dots to the graph (relative positions required, not absolute). example: -p 203 1368')
    parser.add_argument('-v', '--verbose', action="store_true", help='flag to print the split lists for each interval')
    parser.add_argument('-z', '--zscore', action="store_true", help='Optional normalization with z score')
    parser.add_argument('-s', '--svg', action="store_true", help='Optional Save SVG file with same name as html. Will save to Downloads directory')
    parser.add_argument('-t', '--graph_title', default=' Exon and Intron Predictions Using Difference Contexts', type=str, help='Change Graph Title')
    parser.add_argument('-m', '--markers', action="store_true", help='Draw the plot with the point markers visible')
    args = parser.parse_args()
    args.graph_title= args.gene.upper() + args.graph_title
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

def separate_on_interval(df: pd.DataFrame, interval: int) -> pd.DataFrame:
    df_split = pd.DataFrame()

    for i in range(interval):
        i_df = df.iloc[i::interval].rename(columns={"first": f"first_{i}", "middle": f"middle_{i}", "last": f"last_{i}"})
        df_split = pd.merge(df_split, i_df, right_index=True, left_index=True, how='outer')

    return df_split        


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


def addExon(fig,num,x_start,x_end):
        # Add Exon
        fig.add_shape(type='line',
                      x0=x_start,
                      y0=1.0,
                      x1=x_end,
                      y1=1.0,
                      line=dict(color='Black',),
                      name=str(x_start) +"-" +str(x_end),
                      xref='x',
                      yref='y')
       
        middle_annotate=x_start + int((x_end-x_start)/2)-3
        fig.add_annotation(
            x=middle_annotate, y=1.02,
            text="Exon " +str(num),
            showarrow=False,
            font=dict(size=14)
        )
        return fig

def addPos(fig, pos):
    fig.add_scatter(x=pos,
                    y=[1]*len(pos),
                    mode='markers',
                    marker=dict(
                        color='red',
                        size=5
                    ),
                    name='Selected positions')
    return fig


def drawGene(gene_gtf, fig, zscore, positions):

    gene_row = gene_gtf[gene_gtf['feature'] == 'gene'].reset_index(drop=True)
    gene_exons = gene_gtf[gene_gtf['feature'] == 'exon'].reset_index(drop=True)

    # check that there is only one gene entry
    assert len(gene_row) == 1, f"There are multiple gene entries for {gene_row.at[0, 'gene']}. Please ensure there is only one per gene."

    gene_start = gene_row.at[0,'start']
    gene_end = gene_row.at[0,'end']
    strand = 1 if gene_row.at[0,'strand'] == '+' else 0

    if not zscore:
        for i in gene_exons.index:
            fig = addExon(fig, i+1, gene_exons.at[i, 'start']-gene_start, gene_exons.at[i, 'end']-gene_start)
            
        if positions:
            fig = addPos(fig, positions)
    else:
        # add thin dotted line at 0
        print(gene_start)
        print(gene_end)
        fig.add_shape(type='line',
                      x0=0,
                      y0=0,
                      x1=gene_end - gene_start,
                      y1=0,
                      line=dict(color='Black', width=0.5, dash='dash'),
                      name=str(gene_start) +"-" +str(gene_end),
                      xref='x',
                      yref='y')

    
    fig.update_layout(xaxis=dict(range=[0,gene_end-gene_start+1]))
    return fig


def control(fig):
    #No exons need to be drawn
    fig.update_layout(xaxis=dict(range=[0,3613]))
    return fig

def formatFig(fig,graph_title,x_axis_title,feature,zscore):
    '''
    Change fig layout
    '''
    # Update layout to make it look prettier
    fig.update_layout(
        font_family="Arial",
        paper_bgcolor='rgba(0,0,0,0)',  # Set the paper background color to transparent
        plot_bgcolor='rgba(0,0,0,0)',
        title=graph_title,
        title_font_color='black',
        title_x=0.5,
        xaxis_title=x_axis_title,
        yaxis_title=f"Probability of {feature}{' (zscore)' if zscore else ''}",
        legend_title='Position of Predicted Nucleotide',
        xaxis=dict(
            tickformat=",",  # Use comma as thousands separator
            title_font_color="black",
            tickfont=dict(color="black"),
            color='black',  # Set x-axis color to black
            visible=True,  # Ensure the x-axis is visible
            ticks="outside",  # Add tick marks
            showline=True,
            linecolor='black',
            linewidth=2
        ),
        yaxis=dict(
            title_font_color="black",
            tickfont=dict(color="black"),
            showline=True,
            linewidth=2,
            linecolor='black',
            ticks="outside"  # Add tick marks
        ),
        legend=dict(font=dict(color='black'))
    )

    if zscore:
        all_y = []
        for trace in fig.data:
            if hasattr(trace, "y") and trace.y is not None:
                all_y.extend(trace.y)
        
        y_min = min(all_y)
        y_max = max(all_y)

        fig.update_layout(yaxis=dict(range=[y_min, y_max]))

    else:
        fig.update_layout(yaxis=dict(range=[0, 1.025])) #Makes y-axis start at 0. Reduces white space at bottom of graph
    
    fig.update_traces(line=dict(width=0.5)) #Makes line width thinner.
    fig.update_traces(connectgaps=True)
    return fig

def plotVals(args):
    with open(args.input) as inputF:
        allValues = json.loads(inputF.read())

    with open(args.exons) as exonF:
        exons = gtf2df(args.exons)
        gene_exons = exons[exons['gene'] == args.gene]

#    drawExon={'apoe':apoe,'egfr':egfr,'tnf':tnf,'vegfa':vegfa,'control':control,'tp53':tp53}
    
    for feature,fml_dict in allValues.items(): #fml_dict = first_middle_last_dict
        output_file = args.output
     
        df= pd.DataFrame(fml_dict)
        assert 'first' in fml_dict, 'input dictionary requires key word "first"'
        assert 'middle' in fml_dict, 'input dictionary requires key word "middle"'
        assert 'last' in fml_dict, 'input dictionary requires key word "last"'
        assert (len(fml_dict['first']) == len(fml_dict['middle'])) and (len(fml_dict['middle'])== len(fml_dict['last'])),"All lists must be the same length"
        
        #Optionally convert all probabilities to z scores
        if args.zscore:
            from scipy.stats import zscore
            df = df.apply(zscore)
            output_file += "_zscore"

        df = separate_on_interval(df, 6)
        
        #Make the figure
        fig = px.line(df,x=range(1,len(df)+1), y=df.columns.tolist(), log_y=False,markers=args.markers, render_mode="svg")
        gene=args.gene.upper() 
        graph_title=f'{gene} {feature} Predictions from Different Contexts'
        x_axis_title=f'{gene} Gene Sequence'

        if args.zscore:
            y_axis_title=f'Probability zscore'

        #Add Exon label to graph
        #fig = drawExon[args.gene](fig)
        fig = drawGene(gene_exons, fig, args.zscore, args.positions)

        #Format Fig
        fig =formatFig(fig,graph_title,x_axis_title,feature, args.zscore)
        #Write to output files
        output_file += f"_{feature}"
        fig.write_html(output_file +".html")
        if args.svg:
            #Save svg file too. Will save to Downloads.
            #pio.plot(fig,image_filename=output_file,image="svg")
            plotly.io.write_image(fig,f"{output_file}.svg",format="svg", width = 1200, height = 400)
        if args.verbose:
            print(f"Wrote {args.output}_{feature}.html") #tells the user where the output files were written

def main():
    args=parseArgs()
    plotVals(args)

if __name__ == '__main__':
    main()

