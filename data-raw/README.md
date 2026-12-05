# Drosophila fitting groups

The package dataset `fly_lr_pairs` contains 1,754 distinct directed gene pairs in their original FlyPhoneDB2 order. scLRcomm excludes 44 pairs whose ligand and receptor have the same gene symbol because each gene can have only one role within a fit. The `group` column gives the fitting group for every retained pair.

## How groups are assigned

1. In the filtered pair table, collect receptors with identical sets of candidate ligands into a single block. This produces 358 blocks, which are kept intact.
2. Assign a receptor-family label if **every** receptor in a block has the same documented family in [receptor_families.tsv](receptor_families.tsv). The map covers 153 receptor-side symbols in 36 families. It includes molecular families such as peptidases and glycosyltransferases.
3. Otherwise, use a FlyPhoneDB2 receptor-pathway label if every receptor has exactly one informative label and all agree. The rule considers all original records and ignores missing labels and `other`. Multiple named pathways for a receptor prevent assignment by this rule. Blocks without a consensus keep their original `set_NNN` identifier.
4. Combine blocks bearing the same label in baseline order. Put each block in the first group where all ligand symbols remain distinct from all receptor symbols. If multiple groups are needed, append `__part01`, `__part02`, and so on.

The result is 289 fitting groups. Of these, 38 carry a family label, 12 carry a pathway label, and 239 retain a ligand-neighborhood ID. The 25 groups that actually pool multiple blocks account for 94 original blocks. [group_audit.tsv](group_audit.tsv) gives one row per original block, including the assigned group, its basis, source, receptor symbols and pair count.

Labels describe the receptor side of a fitting group. FlyPhoneDB2 includes candidates with different evidence levels. For example, the Dh44-receptor group includes both the annotated Dh44 pairs and predicted Galphas pairs. Restrict the ligand column when studying the Dh44 peptide specifically. [FlyPhoneDB2 database description](https://www.flyrnai.org/tools/fly_phone_v2/web/database-info)

## Rebuild

From the package root, download the public archive and run the builder. Its MD5 must equal `be6b6ed522dcffc95a57ddb088d494df`. The builder uses base R and writes the three-column package dataset and the block-level audit.

```sh
curl -fL https://raw.githubusercontent.com/FullStackGoogler/FlyPhoneDB2/49649b64a8351ecdf4ec0aa3947eb078927619cc/data/V2A.rda -o V2A.rda
Rscript data-raw/build_fly_groups.R V2A.rda data-raw/receptor_families.tsv data/fly_lr_pairs.R data-raw/group_audit.tsv
```

The FlyPhoneDB2 snapshot is distributed under its [MIT license](../inst/LICENSE-FlyPhoneDB2.txt). Source URLs for the curated receptor memberships are recorded per symbol in the family table. [FlyBase attribution](../inst/FlyBase-attribution.txt)
