#!/usr/bin/env python
"""Compile per-annotation fGWAS output for one trait into a single table.

fGWAS is run once per (trait, annotation) pair, producing a .params file with
the fitted enrichment parameter and its confidence interval, and a .llk file
with the model log likelihood. This collects them into one row per annotation.
"""

import os
import argparse

import pandas
import numpy


def getOpts():
    parser = argparse.ArgumentParser(
        description='Compile fGWAS single-annotation output for one trait')
    parser.add_argument('--pars', nargs='+', required=True, help="""params files""")
    parser.add_argument('--llk', nargs='+', required=True, help="""llk files""")
    parser.add_argument('--trait', required=True, help="""trait name""")
    parser.add_argument('--output', required=True, help="""outputfile """)

    args = parser.parse_args()
    return args


def annot(fname, suffix, replace):
    """Recover the annotation name from the '<trait>__annot__<annotation>' prefix."""
    annotation = os.path.basename(fname).replace(suffix, "").replace(replace, "")
    return annotation


def fix(filename, trait):
    """Fix .params output dataframe """

    annotation = annot(filename, ".params", f"{trait}__annot__")
    d = pandas.read_csv(filename, delim_whitespace=True)
    d['trait'] = trait
    d['annotation'] = annotation
    # The annotation's own parameter is the last row; earlier rows are the
    # intercept and any other terms fGWAS fitted.
    d = d.tail(1)
    return d


def fix_likelihood(filename, trait):
    """Fix .llk output dataframe """

    annotation = annot(filename, ".llk", f"{trait}__annot__")
    d = pandas.read_csv(filename, delim_whitespace=True, header=None, names=['type', 'llk'])
    d = d[d['type'] == "ln(lk):"]
    d['trait'] = trait
    d['annotation'] = annotation
    return d


def fix_string(x):
    """Convert fGWAS output confidence intervals to float.

    fGWAS writes an open bound as '>3.5' or '<-2.1' when the interval runs off
    the edge of the parameter grid; those become NA.
    """
    try:
        out = float(str(x).replace(">", "").replace("<", ""))
    except ValueError:
        out = numpy.nan
    return out


if __name__ == '__main__':
    args = getOpts()

    trait = args.trait

    # Compile results
    out = pandas.concat([fix(filename, trait) for filename in args.pars], ignore_index=True)
    llk = pandas.concat([fix_likelihood(filename, trait) for filename in args.llk], ignore_index=True)

    m = pandas.merge(out, llk, how="inner", on=['trait', 'annotation'])
    m['CI_lo'] = m['CI_lo'].map(fix_string)
    m['CI_hi'] = m['CI_hi'].map(fix_string)

    # Enrichment is called significant when the confidence interval excludes
    # zero on the side the point estimate falls. An open bound is NA, so the
    # comparison is False and the annotation is not called.
    m['sig'] = m.apply(
        lambda x: 1 if (x['estimate'] > 0 and x['CI_lo'] > 0) or (x['estimate'] < 0 and x['CI_hi'] < 0) else 0,
        axis=1)

    m.to_csv(args.output, index=False, sep='\t', na_rep="NA")
