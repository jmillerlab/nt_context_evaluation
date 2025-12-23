import pandas as pd
import argparse
import math
import json
import ast


def parseArgs():
    parser = argparse.ArgumentParser(description='Calculate mcc or auc values')
    parser.add_argument('-i', '--input', type=str, required=True, help='(input) Required input probabilities.')
    parser.add_argument('-t', '--truth', type=str, required=True, help='(truth) Required truth values in ')
    parser.add_argument('-o', '--output_prefix', type=str, required=True,help='(output) Output prefix.')
    parser.add_argument('-s', '--stat', type=str.lower, required=True,choices=['mcc','auc'],help='Choose either the mcc or auc stat')
    parser.add_argument('-c', '--cutoff', type=float, default=0.5, help='Numberic cutoff value (default: 0.5)')
    parser.add_argument('-z', '--zscore', action="store_true", help='Optional normalization with z score')
    args = parser.parse_args()
    return args

def determine_TP_FP_FN_TN(predictions, ground_truth, cutoff=0.5):
    assert len(predictions) == len(ground_truth), 'The ground truth list is not the same length as the predictions'

    TP = 0
    FP = 0
    TN = 0
    FN = 0

    for i in range(len(predictions)):
        if predictions[i] > cutoff:
            if ground_truth[i]:
                TP += 1
            else:
                FP += 1
        else:
            if ground_truth[i]:
                FN += 1
            else:
                TN += 1

    return TP, FP, FN, TN


def calculate_mcc(TP, FP, FN, TN):
    num = (TP * TN) - (FP * FN)
    denom = math.sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))

    if denom != 0:
        return num / denom
    else:
        # TODO: double check to see if this is the correct way it should be handled
        return 0

def calculate_auc(TP, FP, FN, TN):
    #TODO still need to figure out how we are calculating this
    return float('nan')


def main():
    args=parseArgs()
    output_file = f"{args.output_prefix}"
    if args.zscore:
        from scipy.stats import zscore
        output_file += "_zscore"

    with open(args.input) as inputF:
        allValues = json.loads(inputF.read())
        allValues = pd.DataFrame.from_dict(allValues).T

    with open(args.truth) as truthF:
        stat_values = pd.DataFrame()
        for line in truthF:
            if "=" in line:
                key, value = line.strip().split("=", 1)
                for pos in ["first", "middle", "last"]:
                    if args.zscore:
                        allValues.loc[key, pos] = zscore(allValues.loc[key, pos]).tolist()
                    TP, FP, FN, TN = determine_TP_FP_FN_TN(allValues.loc[key, pos], ast.literal_eval(value), args.cutoff)

                    stat_values.loc[key, pos] = calculate_mcc(TP, FP, FN, TN) if args.stat == "mcc" else calculate_auc(TP, FP, FN, TN)

    stat_values.to_csv(f"{output_file}_{args.stat}_values.tsv", sep='\t', index=True)


if __name__ == '__main__':
    main()


