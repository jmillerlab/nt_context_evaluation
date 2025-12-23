import pandas as pd
import numpy as np
from scipy import stats
import plotly.express as px
import plotly.graph_objects as go
from itertools import combinations
import sys
import argparse

def parseArgs():
    parser = argparse.ArgumentParser(description='Graph probabilities in interval as boxplots')
    parser.add_argument('-i', '--input', type=str, required=True, help='')
    parser.add_argument('-o', '--output_prefix', type=str, required=True, help='')
    parser.add_argument('-n', '--interval', type=int, default=24, help='Interval size')
    parser.add_argument('-x', '--trim', type=int, default=200, help='Number to trim off both ends of the interval list.') #TODO: fix up the help on this

    return parser.parse_args()

def run_friedman(df):
    dfm = df.to_numpy()
    results = stats.friedmanchisquare(*[dfm[x, :] for x in np.arange(dfm.shape[0])])

    print(results.statistic)
    print(results.pvalue)
    dfp = pd.DataFrame({'Friedman statistic': results.statistic,
                       'pvalue': results.pvalue},
                       index = [0])

    return dfp

def run_wilcoxon(df, c1, c2):
    #results = stats.ttest_ind(df[c1], df[c2])
    results = stats.wilcoxon(df[c1], df[c2], zero_method='wilcox', alternative='two-sided')
    print(results)
    df = pd.DataFrame({'categ1': c1,
                       'categ2': c2,
                       'Ustat': results.statistic,
                       'pvalue': results.pvalue},
                       index = [0])
    return df

def graphIntervals(args):
    #boxplot_data1 = pd.read_csv("output_html/pos_html/TEST/position_plots_nav2-as5_pos_1613_exon_interval_24_data_for_boxplots.tsv", sep='\t')
    boxplot_data1 = pd.read_csv(args.input, sep='\t')
    boxplot_data1 = boxplot_data1.iloc[args.trim:len(boxplot_data1)-args.trim].reset_index(drop=True)

    df_friedman = run_friedman(boxplot_data1)
    df_stats_list = [run_wilcoxon(boxplot_data1, i, j) for i, j in combinations(boxplot_data1.columns.tolist(), 2)]
    df_melted1 = boxplot_data1.melt(value_vars=boxplot_data1.columns.tolist(), var_name='Variable', value_name = 'Value').reset_index(drop=True)
    #df_melted1['pos'] = 'pos_1613'

    #boxplot_data2 = pd.read_csv("output_html/pos_html/TEST/position_plots_nav2-as5_pos_1743_exon_interval_24_data_for_boxplots.tsv", sep='\t')

    #boxplot_data2 = boxplot_data2.iloc[100:len(boxplot_data2)-100].reset_index(drop=True)

    #df_melted2 = boxplot_data2.melt(value_vars=boxplot_data2.columns.tolist(), var_name='Variable', value_name = 'Value').reset_index(drop=True)
    #df_melted2['pos'] = 'pos_1743'

    #df_melted = pd.concat([df_melted1, df_melted2])
    df_melted = pd.concat([df_melted1])
    df_melted['Variable'] = df_melted['Variable'].astype("category")
    df_melted['Variable'] = df_melted['Variable'].cat.set_categories(boxplot_data1.columns.tolist())

    print(df_melted['Variable'].unique().tolist())
    print(combinations(df_melted['Variable'].unique().tolist(), 2))

    final_df = pd.concat(df_stats_list, ignore_index = True)
    final_df.to_csv(f"{args.output_prefix}_interval_{args.interval}_boxplots_wilcoxon_trim_{args.trim}.tsv", sep='\t', index=False)
    df_friedman.to_csv(f"{args.output_prefix}_interval_{args.interval}_boxplots_friedman_trim_{args.trim}.tsv", sep='\t', index=False)

    fig = px.box(df_melted, x='Variable', y='Value')
    #fig = px.box(df_melted, x='Variable', y='Value', color="pos")

    means = df_melted.groupby("Variable", as_index=False).mean(numeric_only=True)
    means.sort_values("Variable")

    fig.add_trace(go.Scatter(x=means['Variable'], y=means['Value'], mode='lines', name='means'))
    fig.update_yaxes(matches=None)

    fig.write_html(f"{args.output_prefix}_interval_{args.interval}_boxplots_trim_{args.trim}.html")

def main():
    args=parseArgs()
    graphIntervals(args)

if __name__ == '__main__':
    main()
