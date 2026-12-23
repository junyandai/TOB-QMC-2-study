# CAMUS

We used 50 networks at each ingroup size (50, 100, 150 and 200 taxa) from [Willson and Warnow's CAMUS dataset, version 2](https://doi.org/10.13012/B2IDB-6892704_V2). Each network has one outgroup (`OUT`) and 1,000 FastTree gene trees estimated from 500-site alignments.

Pass the directory containing `n50` through `n200` as `--inputs`. Preserve two-digit replicate IDs and locus order.

~~~text
n50/00/g_500.nwk
n50/00/true_net.nwk.tob
...
n200/49/g_500.nwk
n200/49/true_net.nwk.tob
~~~

Inference uses `g_500.nwk`. Rescoring uses `true_net.nwk.tob` or `true_tob.nwk`.

The [tree archive](trees.tar.gz) groups guides and estimates by size and replicate (e.g., `trees/n50/00/`).

The summaries exclude the [four ECToBlob runs](timeouts.csv) that reached the 24-hour limit on replicate `00` at 150 ingroup taxa.
