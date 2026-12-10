"""Calculate depth-standardised spatial detection and participant deletion estimates."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


def spatial(data):
    beads = pd.read_csv(data / "spatial_beads.tsv.gz", sep="\t")
    strata, estimates = [], []
    for array, frame in beads.groupby("array", sort=True):
        frame = frame.assign(depth=pd.qcut(frame.UMI, 5, labels=False, duplicates="drop") + 1)
        assert frame.depth.nunique() == 5
        for marker in ("MYH11", "ACTA2"):
            for gene in ("LAMB2", "LAMC3"):
                for state in (False, True):
                    standardised = 0
                    for depth, band in frame.groupby("depth"):
                        subset = band.loc[band[marker].gt(0).eq(state)]
                        n, hits = len(subset), int(subset[gene].gt(0).sum())
                        assert n > 0
                        weight = len(band) / len(frame)
                        standardised += weight * hits / n
                        strata.append((array, marker, gene, state, depth, band.UMI.min(),
                                       band.UMI.max(), weight, n, hits))
                    subset = frame.loc[frame[marker].gt(0).eq(state)]
                    estimates.append((array, marker, gene, state, len(subset),
                                      int(subset[gene].gt(0).sum()), standardised))
    pd.DataFrame(strata,columns=["array","marker","gene","marker_detected","depth_quintile",
                 "minimum_umi","maximum_umi","weight","beads","detected"]).to_csv(
                     data / "spatial_depth_strata.tsv",sep="\t",index=False)
    pd.DataFrame(estimates,columns=["array","marker","gene","marker_detected","beads",
                 "detected","standardised_fraction"]).to_csv(data / "spatial_standardised.tsv",sep="\t",index=False)


def proteins(data):
    men = pd.read_csv(data / "tissue_proteins.tsv", sep="\t")
    men["signal"] = men.LAMB2_log2 - men.LAMC3_log2
    np.testing.assert_allclose(men.signal, men.relative_log2_signal, atol=1e-12)
    reference = pd.read_csv(data / "relative_signal.tsv", sep="\t").set_index("contrast")
    rows, full = [], []
    assert men.donor.is_unique and men.groupby("group").size().eq(9).all()
    for group in ("Hyp","SCO"):
        contrast = group + "-OA"
        pool = men[men.group.isin(["OA",group])]
        for omitted in [None, *pool.donor]:
            sub = pool if omitted is None else pool[pool.donor.ne(omitted)]
            a, b = sub.loc[sub.group.eq(group),"signal"], sub.loc[sub.group.eq("OA"),"signal"]
            estimate = a.mean() - b.mean()
            if omitted is None:
                test = ttest_ind(a,b,equal_var=False)
                low,high = test.confidence_interval()
                full.append((contrast,estimate,low,high,test.pvalue))
            else:
                rows.append((contrast,omitted,pool.loc[pool.donor.eq(omitted),"group"].item(),
                             len(a),len(b),estimate))
    summary = pd.DataFrame(full,columns=["contrast","difference","ci_low","ci_high","p"]).set_index("contrast")
    order = summary.p.sort_values().index
    summary.loc[order,"holm_p"] = np.minimum(1,np.maximum.accumulate(summary.loc[order,"p"]*[2,1]))
    for col in ["difference","ci_low","ci_high","holm_p"]:
        np.testing.assert_allclose(summary[col], reference.loc[summary.index,col],atol=1e-10)
    deletion = pd.DataFrame(rows,columns=["contrast","omitted_donor","omitted_group","n_disease","n_OA","difference"])
    summary = summary.join(deletion.groupby("contrast").difference.agg(omit_min="min",omit_max="max"))
    deletion.to_csv(data / "protein_leave_one_out.tsv",sep="\t",index=False)
    summary.to_csv(data / "protein_contrast_checks.tsv",sep="\t")


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    data=ap.parse_args().data
    spatial(data)
    proteins(data)
