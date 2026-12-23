# TOB-QMC level-2 simulations

The [Dryad dataset of Dai, Han and Molloy](https://doi.org/10.5061/dryad.cjsxksnnp) provides `simulation-estimated-gene-trees.tar.gz` for inference and `simulation-true-tobs.tar.gz` for rescoring. For each step, pass the directory containing `LEVEL_2` as `--inputs`.

~~~text
LEVEL_2/TAXA_50/network_1/network_1_ils_0.25.estimated_gene_trees
LEVEL_2/TAXA_50/network_1/network_1_ils_1.0.blob_tree
~~~

Use all estimated gene trees in file order, even when fewer than 1,000 are available. The reference tree labeled `ils_1.0` applies to all four branch length multipliers.

Each nominal size (50, 100 or 200) includes 50 networks at multipliers 0.25, 0.5, 1.0 and 2.0 (high, medium, low and very low ILS, respectively). [cases.csv](cases.csv) lists network IDs, nominal sizes (`size`) and actual tip counts (`taxa`).

For each network and ILS setting, the scripts reuse the TREE-QMC guide (`guide.nwk`) in [trees.tar.gz](trees.tar.gz).
