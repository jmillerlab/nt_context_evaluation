import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import argparse
import json
import plotly.offline as pio
import ast

def splitList(fig,interval,myList,exon_intron,header,datadict,markers,start,end):
    for x in range(interval):
        new_list = myList[x::interval]
        label= exon_intron + " "+str(x+1)
        datadict[label] =new_list
        header.append(label)
        x_vals=range(start,end,interval)
        if markers:
            fig.add_trace(go.Scatter(x=[x_vals[a]+x for a in range(len(x_vals))],y=new_list,mode='lines+markers',name=label))
        else:
            fig.add_trace(go.Scatter(x=[x_vals[a]+x for a in range(len(x_vals))],y=new_list,mode='lines',name=label))
    return fig,datadict,header

def parseArgs():
    parser = argparse.ArgumentParser(description='Graph the probabilities for a single nucleotide using different contexts')
    parser.add_argument('-i', '--input', type=str, required=True, help='(input) Required input file with probablilites on their own lines in the format: probability_type=[list of probabilities]')
    parser.add_argument('-o', '--output', type=str, required=True,help='(output) Required output file path prefix. Example: APOE_24')
    parser.add_argument('-n', '--interval', type=int, default=24, help='Interval size')
    parser.add_argument('-p', '--position', type=int, default=850, help='Position of nucleotide in gene')
    parser.add_argument('-s', '--start', type=int, default=0, help='Start of visualization window')
    parser.add_argument('-e', '--end', type=int, default=-1, help='End of visualization window')
    parser.add_argument('-v', '--verbose', action="store_true", help='flag to print the split lists for each interval')
    parser.add_argument('-z', '--zscore', action="store_true", help='Optional normalization with z score')
    parser.add_argument('-g', '--gene', type=str.upper, required=False, help='gene used in graph')
    parser.add_argument('-t', '--graph_title', default='Predictions at position 850 using Different Contexts and Window Start Sites',type=str,help='Change Graph Title')
    parser.add_argument('-c', '--combine_elements', action="extend", nargs="+", type=str, help='Graph all the elements listed to the same plot. Can be used with -a or -l and will plot the combined plot in addition to the other plots. Note: can only do one combined plot at a time. example: -c "protein_coding_gene" "exon" "splice_donor"')
    parser.add_argument('-m', '--markers', action="store_true", help='Draw the plot with the point markers visible')

    group = parser.add_mutually_exclusive_group()
    group.add_argument('-a', '--all_probabilities', action="store_true", help='Graph all probabilities in file SEPARATELY.')
    group.add_argument('-l', '--list_elements', action="extend", nargs="+", type=str, help='Graph all the elements listed to separate plots. example: -l "protein_coding_gene" "exon" "splice_donor"')

    args = parser.parse_args()
    #TODO will need to figure out how we are going to handle the plot title now... 
    if args.gene is not None:
        args.graph_title=args.graph_title.replace('850',str(args.position)) 
    return args

def formatFig(fig,end,graph_title):
    fig.update_layout(
        paper_bgcolor='rgba(0,0,0,0)',  # Set the paper background color to transparent
        plot_bgcolor='rgba(0,0,0,0)',
        title=dict(text=graph_title,font=dict(color="black")),
        title_x=0.5,
        legend_title='Feature'
    )
    fig.update_xaxes(title="Context of Predicted Nucleotide",title_font_color="black",tickfont=dict(color="black"),showline=True, linewidth=2, linecolor='black')
    fig.update_yaxes(title="Probability",title_font_color="black",tickfont=dict(color="black"),showline=True, linewidth=2, linecolor='black')
    fig.update_layout(legend=dict(font=dict(color='black')))
    #Add tick marks
    fig.update_xaxes(ticks="outside")
    fig.update_yaxes(ticks="outside")
    fig.update_layout(
        xaxis=dict(
            tickformat=","  # Use comma as thousands separator
        )
    )
    fig.update_layout(yaxis=dict(range=[0, 1.025])) #Makes y-axis start at 0. Reduces white space at bottom of graph
    fig.update_traces(line=dict(width=1)) #Makes line width thinner.
    #set x-axis to start at 0 and go to the end of the context size
    fig.update_layout(xaxis=dict(range=[0,end+1]))
    return fig

def makeHTML(elements_json,outputF,interval,z_score,graph_title,markers,start,end,gene):
    header=[]
    datadict = dict()
    fig=go.Figure()
    length = 0
    output_string = ""

    for key, value in elements_json.items():
        if end == -1:
            end=len(value)
        
        element = value
        element = element[start:end]

        if length == 0:
            length = len(element)

        #assert length == len(element), 'Length of the element lists does not match' # Ensures that all element lists plotted to the same graph are the same length

        fig, datadict, header = splitList(fig, interval, element, key, header, datadict, markers, start, end)
        print(datadict)
        output_string += f"_{key}"
        graph_title = f"{key} " + graph_title

#    df = pd.DataFrame(datadict)
    #TODO: figure out if we want it like this or the old way.
    df = pd.DataFrame.from_dict(datadict, orient='index').T
    df.to_csv(f"{outputF}{output_string}_interval_{interval}_data_for_boxplots.tsv", sep="\t", index=False)

    output_string = f"{outputF}{output_string}_interval_{interval}_start_{start}_end_{end}"
    graph_title = f"{gene}: " + graph_title

    #Optional Z score normalization
    if z_score:
        from scipy.stats import zscore
        df = df.apply(zscore)
        fig.update_layout(
                yaxis_title='Probability Z score'
        )
        output_string += "_zscore"

    fig =formatFig(fig,end,graph_title) #Format Fig
    fig.write_html(output_string + ".html")
    pio.plot(fig,image_filename=output_string,image="svg")
    return datadict


def verbosePrint(datadict):
    print("Verbose: interval dictionaries")
    for key,value in datadict.items():
        print(key, value[int(len(value)/2)])
    print()

def prepare_plots(args):

    if args.combine_elements:
        # create an empty dict we will fill up
        comb_elements = {}

    with open(args.input) as input_file:

        for line in input_file:
            if "=" in line:
                element_json = {}
                key, value = line.strip().split("=", 1)
                if args.combine_elements and key in args.combine_elements:
                    comb_elements[key] = ast.literal_eval(value)
                if args.all_probabilities or args.list_elements and key in args.list_elements:
                    # create the graph
                    element_json[key] = ast.literal_eval(value)
                    datadict = makeHTML(element_json, args.output, args.interval, args.zscore, args.graph_title, args.markers, args.start, args.end, args.gene)
                    if args.verbose:
                        verbosePrint(datadict)

    
    if args.combine_elements:
        # create the combined graph
        datadict = makeHTML(comb_elements, args.output, args.interval, args.zscore, args.graph_title, args.markers, args.start, args.end, args.gene)
        if args.verbose:
            verbosePrint(datadict)


def main():
    args=parseArgs()
    prepare_plots(args)

if __name__ == '__main__':
    main()
